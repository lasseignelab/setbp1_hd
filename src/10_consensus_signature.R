# script used to find consensus human signature from cardo and shaw data sets
set.seed(42)

suppressPackageStartupMessages({
  library(argparse)
  library(ggplot2)
  library(UpSetR)
  library(ComplexHeatmap)
  library(statmod)
  library(gprofiler2)
  library(RobustRankAggreg)
  library(metafor)
  library(limma)
  library(circlize)
  library(tidyverse)
  library(readxl)
})
###### SET UP ######
# create parser object
parser <- ArgumentParser()

parser$add_argument("-i", "--indir",
  type = "character",
  help = "Path to the input data directory to access validation data"
)
parser$add_argument("-d", "--degs",
  type = "character",
  help = "Parent directory containing each dataset's DEG CSV files"
)
parser$add_argument("-n", "--numsig",
  type = "integer",
  help = "Number of top DEGs by method used to retain for signature"
)
parser$add_argument("-o", "--outdir",
  type = "character",
  help = "Path to the directory to write consensus signature results"
)
# get command line options, if help option encountered print help and exit
args <- parser$parse_args()
indir <- args$indir
degs <- args$degs
numsig <- args$numsig
outdir <- args$outdir

# create output dir if needed
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

# helper function to read in DEGs
read_deg <- function(dataset_name, type = "significant_degs.csv") {
  file <- file.path(degs, dataset_name, type)
  if (!file.exists(file)) stop("Missing file: ", file)
  read_csv(file) %>% mutate(dataset = dataset_name)
}

# helper function for safely plotting (warns instead of halting the script).
# NOTE: plot objects are not auto-printed inside `expr`, so every plot call
# within it must be wrapped in print() or draw() or the saved file is blank.
safely_plot <- function(expr, label) {
  tryCatch(expr, error = function(e) {
    message("PLOT FAILED (", label, "): ", conditionMessage(e))
    try(dev.off(), silent = TRUE)
    NULL
  })
}

# helper function to cluster a logFC matrix, NA = DEG not in contrast, and
# distances computed with NA treated as 0 but colored grey to distinguish
# from logFC = 0
cluster_na_matrix <- function(m) {
  m0 <- m
  m0[is.na(m0)] <- 0
  list(
    rows = if (nrow(m0) > 1 && ncol(m0) > 0) hclust(dist(m0)) else FALSE,
    cols = if (ncol(m0) > 1 && nrow(m0) > 0) hclust(dist(t(m0))) else FALSE
  )
}

# function to calculate performance metrics of signature by validation genes
calculate_sig_performance <- function(sig_genes, true_genes, universe_genes) {
  # Standardize inputs
  sig_genes <- unique(sig_genes)
  true_genes <- unique(true_genes)

  # Contingency Table Components
  tp <- length(intersect(sig_genes, true_genes)) # True Positives
  fp <- length(setdiff(sig_genes, true_genes)) # False Positives
  fn <- length(setdiff(true_genes, sig_genes)) # False Negatives
  tn <- length(universe_genes) - (tp + fp + fn) # True Negatives

  # Metrics
  precision <- ifelse((tp + fp) == 0, 0, tp / (tp + fp))
  recall <- ifelse((tp + fn) == 0, 0, tp / (tp + fn))
  f1 <- ifelse((precision + recall) == 0, 0,
    2 * (precision * recall) / (precision + recall)
  )

  # Statistical enrichment (Hypergeometric test)
  p_val <- phyper(tp - 1, length(true_genes),
    length(universe_genes) - length(true_genes),
    length(sig_genes),
    lower.tail = FALSE
  )

  data.frame(
    Precision = precision,
    Recall = recall,
    F1_Score = f1,
    P_Value = p_val,
    TP = tp,
    FP = fp
  )
}

# start timer
ptm <- proc.time()

###### READ IN DATA ######
cardo_degs <- read_deg("cardo")
shaw_degs <- read_deg("shaw")

# full universe of genes (all passing low-counts filtering)
cardo_unfilt <- read_deg("cardo", "unfiltered_degs.csv")
shaw_unfilt <- read_deg("shaw", "unfiltered_degs.csv")
combined_unfilt <- bind_rows(cardo_unfilt, shaw_unfilt)

# validation data
tanaka_degs <- bind_rows(read_deg("tanaka1"), read_deg("tanaka2"))
wong_fibro <- read_excel(paste0(
  indir, "wong/SourceData/SourceData6_forFIg5c_DEG.xlsx"
), sheet = 3, skip = 1) %>%
  select(gene = ensemblID, logFC = log2FoldChange, gene_name = symbol) %>%
  mutate(contrast = "fibro")


wong_neu <- read_excel(paste0(
  indir, "wong/SourceData/SourceData10_forFig7b_DEG.xlsx"
), sheet = 3, skip = 1) %>%
  select(gene = `...1`, logFC = log2FoldChange, gene_name = symbol) %>%
  mutate(contrast = "neu")

###### FIND CONSENSUS DEGS ######
unique(cardo_degs$contrast)
unique(shaw_degs$contrast)

# exclude redundant/biased contrasts
# KOvsWT_NPC / KOvsWT_all: Cardo composites of the per-day contrasts
# NPC_HD: Shaw composite of the per-line contrasts; PATH_vs_PATH: not HD vs WT
contrasts_skip <- c(
  "KOvsWT_NPC", "KOvsWT_all", "NPC_HD", "PATH_vs_PATH"
)

# combine human data sets and filter
combined_degs <- bind_rows(cardo_degs, shaw_degs)

# keep genes that are DEGs in more than one contrast, and record how many
# contrasts and datasets support each gene
consensus_degs <- combined_degs %>%
  filter(!contrast %in% contrasts_skip) %>%
  group_by(gene) %>%
  mutate(
    n_contrasts = n_distinct(contrast),
    n_datasets  = n_distinct(dataset)
  ) %>%
  ungroup() %>%
  filter(n_contrasts > 1)

# number of consensus genes supported by 1 vs 2 datasets
consensus_degs %>%
  distinct(gene, n_datasets) %>%
  count(n_datasets) %>%
  print()

# stricter sensitivity set: genes that are DEGs in both datasets
consensus_degs_strict <- consensus_degs %>%
  filter(n_datasets >= 2)

message(
  "Genes in >=2 contrasts: ", n_distinct(consensus_degs$gene),
  " | in >=2 datasets: ", n_distinct(consensus_degs_strict$gene)
)

# long format for plotting
consensus_long <- consensus_degs %>%
  select(gene, gene_name, contrast, dataset, logFC, adj.P.Val, se_logFC) %>%
  pivot_longer(
    cols = c(logFC, adj.P.Val, se_logFC),
    names_to = "metric",
    values_to = "value"
  )

# save consensus DEGs
write_csv(consensus_degs, paste0(outdir, "consensus_degs_unfiltered.csv"))
write_csv(consensus_long, paste0(outdir, "consensus_degs_unfiltered_long.csv"))

consensus_wide <- consensus_long %>%
  distinct() %>%
  unite("contrast_dataset_metric", contrast, dataset, metric) %>%
  pivot_wider(names_from = contrast_dataset_metric, values_from = value)
print(paste0("Consensus genes dataframe: "))
str(consensus_wide)
print(paste0("Number of consensus genes: "))
length(unique(consensus_long$gene))

###### PRIORTIZE DEGS TO MAKE SIGNATURE ######
### replication across datasets (reported test) ###
print(paste0("Testing replication of each gene across datasets..."))
# The two datasets are the independent units of replication, so each gets ONE
# estimate per gene at the NPC stage:
#   Cardo KOvsWT_NPC -- KO vs WT contrast averaged over the two NPC timepoints
#   Shaw NPC_HD -- limma's pooled contrast of the three HD lines vs the single
#     WT line. VUSvsWT, PATH2vsWT and PATH3vsWT all share that WT line, so
#     treating them as separate studies would count Shaw three times.
#
# p_rep = max(P_cardo, P_shaw) if the two logFC signs agree, else 1.
# This is the 2-of-2 partial conjunction test (Benjamini & Heller 2008): it is
# small only when the gene changes in the same direction in BOTH datasets.
# Using two-sided P values already accounts for testing either direction.
# q_rep = BH across genes. Effect size: fixed-effect (inverse-variance) pooled
# logFC. Cochran's Q p is descriptive only; k = 2 cannot support a tau^2.
rep_contrasts <- c(cardo = "KOvsWT_NPC", shaw = "NPC_HD")
# each Cardo progenitor day on its own: genes replicating with both are "core"
core_contrasts <- c("KOvsWT_15", "KOvsWT_21")
q_rep_th <- 0.1 # same FDR as the per-contrast DEG calls in 08_find_degs.R

# contrasts shown alongside the test (descriptive only, not pooled)
describe_contrasts <- c(
  "KOvsWT_15", "KOvsWT_21", "KOvsWT_NPC", "KOvsWT_34",
  "VUSvsWT", "PATH2vsWT", "PATH3vsWT", "NPC_HD", "IPSC_HD"
)

# limma's P.Value = 2 * pt(-|t|, df.total), and df.total is the same for every
# gene within a contrast. The CSVs round P to 6 decimals (P < 5e-7 is stored
# as 0), so recover df.total from mid-range P values and recompute P from t.
contrast_df <- combined_unfilt %>%
  filter(P.Value > 0.01, P.Value < 0.5) %>%
  group_by(dataset, contrast) %>%
  slice_head(n = 200) %>%
  mutate(df = map2_dbl(t, P.Value, function(tt, pp) {
    uniroot(function(d) 2 * pt(-abs(tt), d) - pp, c(1, 1e4), tol = 1e-8)$root
  })) %>%
  summarise(df_total = median(df), df_sd = sd(df), .groups = "drop")
print(contrast_df)
stopifnot(all(contrast_df$df_sd < 0.1))

# per-gene logFC, SE and exact P for one contrast
contrast_stats <- function(con) {
  combined_unfilt %>%
    filter(contrast == con) %>%
    left_join(contrast_df, by = c("dataset", "contrast")) %>%
    transmute(
      gene, gene_name, logFC,
      se = logFC / t,
      P = 2 * pt(-abs(t), df_total)
    ) %>%
    filter(is.finite(se), se > 0)
}

# replication test + fixed-effect pooled logFC for two contrasts
replicate_pair <- function(con_a, con_b) {
  inner_join(
    contrast_stats(con_a),
    select(contrast_stats(con_b), -gene_name),
    by = "gene", suffix = c("_a", "_b")
  ) %>%
    mutate(
      shared_direction = case_when(
        logFC_a > 0 & logFC_b > 0 ~ "Up",
        logFC_a < 0 & logFC_b < 0 ~ "Down",
        TRUE ~ NA_character_
      ),
      p_rep = if_else(is.na(shared_direction), 1, pmax(P_a, P_b)),
      q_rep = p.adjust(p_rep, method = "BH"),
      w_a = 1 / se_a^2,
      w_b = 1 / se_b^2,
      fe_logFC = (w_a * logFC_a + w_b * logFC_b) / (w_a + w_b),
      fe_se = sqrt(1 / (w_a + w_b)),
      z_fe = fe_logFC / fe_se,
      Q_p = pchisq(
        w_a * (logFC_a - fe_logFC)^2 + w_b * (logFC_b - fe_logFC)^2,
        df = 1, lower.tail = FALSE
      )
    ) %>%
    select(-w_a, -w_b)
}

rep_primary <- replicate_pair(rep_contrasts[["cardo"]], rep_contrasts[["shaw"]])
# core: replicated with every Cardo progenitor day on its own, in one direction
rep_core <- map_dfr(core_contrasts, function(con) {
  replicate_pair(con, rep_contrasts[["shaw"]]) %>%
    select(gene, shared_direction, q_rep)
}) %>%
  group_by(gene) %>%
  summarise(
    core_direction = if (n_distinct(shared_direction) == 1 &&
      n() == length(core_contrasts)) first(shared_direction) else NA_character_,
    core_q_rep = max(q_rep),
    .groups = "drop"
  )

# per-contrast logFC and adj.P for every contrast of interest
contrast_desc <- combined_unfilt %>%
  filter(contrast %in% describe_contrasts) %>%
  mutate(contrast = factor(contrast, levels = describe_contrasts)) %>%
  arrange(contrast) %>%
  select(gene, contrast, dataset, logFC, adj.P.Val) %>%
  pivot_wider(
    names_from = c(contrast, dataset),
    values_from = c(logFC, adj.P.Val),
    names_glue = "{contrast}_{dataset}_{.value}",
    names_vary = "slowest"
  )
desc_lfc_cols <- grep("_logFC$", names(contrast_desc), value = TRUE)

# DEG support (the old frequency count), for reference
deg_counts <- combined_degs %>%
  filter(!contrast %in% contrasts_skip) %>%
  group_by(gene) %>%
  summarise(
    n_deg_contrasts = n_distinct(contrast),
    n_deg_datasets  = n_distinct(dataset),
    .groups = "drop"
  )

# convert genes to ENTREZ -- required for signaturesearch downstream
# gconvert can return several Entrez IDs per Ensembl gene, and often lists
# newer LOC placeholder IDs (e.g. 1249xxxxx) before the established ID that
# LINCS uses. Keep ALL mapped IDs, joined with ";" in ascending numeric order,
# so each gene still occupies one row while 11_signature_reversion.R can match
# whichever ID is in LINCS.
entrez_raw <- gconvert(
  query = unique(c(rep_primary$gene, consensus_degs$gene)),
  target = "ENTREZGENE_ACC"
)
message(
  "Ensembl genes with >1 Entrez ID: ",
  sum(table(entrez_raw$input) > 1)
)
entrez_degs <- entrez_raw %>%
  distinct(gene = input, entrez = target) %>%
  filter(!is.na(entrez), entrez != "nan") %>%
  arrange(gene, as.numeric(entrez)) %>%
  group_by(gene) %>%
  summarise(entrez = paste(entrez, collapse = ";"), .groups = "drop")

rep_status_levels <- c("Up (core)", "Up", "Down", "Down (core)", "Not replicated")

replication <- rep_primary %>%
  rename(
    cardo_logFC = logFC_a, cardo_se = se_a, cardo_P = P_a,
    shaw_logFC = logFC_b, shaw_se = se_b, shaw_P = P_b
  ) %>%
  left_join(rep_core, by = "gene") %>%
  mutate(
    replicated = q_rep < q_rep_th,
    # also replicates with Cardo day 15 and day 21 each, in the same direction
    core = replicated & !is.na(core_direction) &
      core_q_rep < q_rep_th & core_direction == shared_direction,
    rep_status = factor(
      case_when(
        !replicated ~ "Not replicated",
        core ~ paste0(shared_direction, " (core)"),
        TRUE ~ shared_direction
      ),
      levels = rep_status_levels
    )
  ) %>%
  left_join(deg_counts, by = "gene") %>%
  mutate(across(c(n_deg_contrasts, n_deg_datasets), ~ replace_na(.x, 0L))) %>%
  left_join(entrez_degs, by = "gene") %>%
  left_join(contrast_desc, by = "gene") %>%
  arrange(p_rep, desc(abs(z_fe))) %>%
  mutate(rep_rank = row_number()) %>%
  relocate(gene, gene_name, rep_rank, shared_direction, rep_status, replicated,
           core, p_rep, q_rep, fe_logFC, fe_se, z_fe, Q_p)
stopifnot(!anyDuplicated(replication$gene))

rep_signature <- replication %>% filter(replicated)

message(
  "Genes tested in both datasets: ", nrow(replication),
  " | replicated (q_rep < ", q_rep_th, "): ", nrow(rep_signature),
  " (", sum(rep_signature$shared_direction == "Up"), " up / ",
  sum(rep_signature$shared_direction == "Down"), " down)",
  " | core (also with ", paste(core_contrasts, collapse = " and "), "): ",
  sum(rep_signature$core),
  " | q_rep < 0.05: ", sum(replication$q_rep < 0.05)
)
message(
  "Replicated genes with heterogeneous magnitude (Q p < 0.05): ",
  sum(rep_signature$Q_p < 0.05)
)
print(table(replication$rep_status))

write_csv(replication, paste0(outdir, "replication_all_genes.csv"))
write_csv(rep_signature, paste0(outdir, "replication_consensus_genes.csv"))

### per-line replication diagnostic ###
# The replication test above uses Shaw's pooled NPC_HD contrast. Each Shaw line
# is tested against Cardo here too, as a diagnostic only (three more tests per
# Cardo contrast, so not a route to a larger replicated set). The same test
# with one sign flipped counts genes that "replicate" in OPPOSITE directions:
# if that count is as large as the same-direction count, the same-direction
# genes are not evidence of a shared effect.
rep_line_pairs <- crossing(
  cardo = c("KOvsWT_NPC", "KOvsWT_15", "KOvsWT_21"),
  shaw = c("NPC_HD", "VUSvsWT", "PATH2vsWT", "PATH3vsWT")
)
replication_by_line <- pmap_dfr(rep_line_pairs, function(cardo, shaw) {
  replicate_pair(cardo, shaw) %>%
    mutate(
      opposite = sign(logFC_a) == -sign(logFC_b),
      q_opp = p.adjust(if_else(opposite, pmax(P_a, P_b), 1), method = "BH")
    ) %>%
    summarise(
      cardo = cardo, shaw = shaw, n_genes = n(),
      spearman_rho = cor(logFC_a, logFC_b, method = "spearman"),
      frac_same_sign = mean(!is.na(shared_direction)),
      n_same_q = sum(q_rep < q_rep_th),
      n_opposite_q = sum(q_opp < q_rep_th)
    )
})
print(replication_by_line)
write_csv(replication_by_line, paste0(outdir, "replication_by_line.csv"))

### meta-analysis: effect size and direction for the RRA signature ###
print(paste0("Multivariate random-effects meta-analysis per gene..."))
# One estimate per HD contrast: Cardo KO vs WT at d15, d21 and d34 (one KO
# line, three independent sample sets) and Shaw VUS2, PATH2 and PATH3 vs WT
# at NPC (three lines, one shared WT group). Every gene tested in all six is
# fitted with ALL six estimates, whether or not it is a DEG in them.
# This replaces the pre-831f25c meta-analysis (univariate rma on consensus_degs),
# which (1) pooled only the contrasts in which a gene was already a DEG, so
# each pooled logFC came from significant estimates only and was inflated
# (median |logFC| 0.61 vs 0.38 here for the RRA genes); (2) treated the three
# Shaw contrasts as independent although they share the WT group; and (3) used
# a z-test with k = 2-5, which is anti-conservative.
# Here: V holds each estimate's sampling variance and, within Shaw, the
# shared-WT covariance (r ~0.33-0.37, from 08's contrast_correlation.csv);
# random effects for line and for estimate within line (Cardo's days share
# one KO line); t-based test with k - 1 df. Fits that fail fall back to a
# single random effect per estimate (meta_model records which).
# The contrasts do not share one effect (Q p < 0.05 for most genes), so
# meta_p / meta_q are reported but are not used to select genes: the pooled
# logFC gives the direction and effect size for the RRA genes (as in the
# original RRA-meta design) and n_same_sign shows how consistent it is.
meta_design <- tibble(
  estimate = c(
    "KOvsWT_15", "KOvsWT_21", "KOvsWT_34", "VUSvsWT", "PATH2vsWT", "PATH3vsWT"
  ),
  line = c(
    "Cardo_KO", "Cardo_KO", "Cardo_KO", "Shaw_VUS2", "Shaw_PATH2", "Shaw_PATH3"
  )
)
k_meta <- nrow(meta_design)

# sampling correlation between estimates of the same dataset (08's design;
# limma's unweighted approximation). Cross-dataset pairs are independent.
read_contrast_cor <- function(dataset_name) {
  file <- file.path(degs, dataset_name, "contrast_correlation.csv")
  if (!file.exists(file)) {
    stop("Missing file: ", file, " -- rerun 08_find_degs.R")
  }
  read_csv(file, show_col_types = FALSE)
}
contrast_cor <- bind_rows(read_contrast_cor("cardo"), read_contrast_cor("shaw"))
r_meta <- diag(k_meta)
dimnames(r_meta) <- list(meta_design$estimate, meta_design$estimate)
for (a in meta_design$estimate) {
  for (b in setdiff(meta_design$estimate, a)) {
    r_ab <- contrast_cor$r[contrast_cor$contrast_a == a &
      contrast_cor$contrast_b == b]
    if (length(r_ab) == 1) r_meta[a, b] <- r_ab
  }
}
print(round(r_meta, 3))

meta_input <- map_dfr(
  set_names(meta_design$estimate), contrast_stats, .id = "estimate"
) %>%
  group_by(gene) %>%
  filter(n() == k_meta) %>%
  ungroup() %>%
  mutate(estimate = factor(estimate, levels = meta_design$estimate)) %>%
  arrange(gene, estimate)
meta_dat <- as.data.frame(meta_design)

fit_meta_gene <- function(d) {
  v <- outer(d$se, d$se) * r_meta
  fit_with <- function(random) {
    tryCatch(
      suppressWarnings(rma.mv(
        d$logFC, v, random = random, data = meta_dat, test = "t",
        method = "REML"
      )),
      error = function(e) NULL
    )
  }
  model <- "line/estimate"
  fit <- fit_with(~ 1 | line / estimate)
  if (is.null(fit)) {
    model <- "estimate"
    fit <- fit_with(~ 1 | estimate)
  }
  if (is.null(fit)) return(tibble(meta_model = "failed"))
  # I^2: share of total variance from between-estimate heterogeneity, using
  # the Higgins-Thompson typical sampling variance
  w <- 1 / diag(v)
  typical_v <- (k_meta - 1) * sum(w) / (sum(w)^2 - sum(w^2))
  tau2 <- sum(fit$sigma2)
  tibble(
    meta_model = model,
    meta_logFC = as.numeric(fit$b), meta_se = fit$se,
    meta_ci_lb = fit$ci.lb, meta_ci_ub = fit$ci.ub, meta_p = fit$pval,
    QE = fit$QE, QEp = fit$QEp,
    sigma2_line = fit$sigma2[1],
    sigma2_estimate = if (length(fit$sigma2) > 1) fit$sigma2[2] else NA_real_,
    I2 = 100 * tau2 / (tau2 + typical_v),
    n_same_sign = sum(sign(d$logFC) == sign(as.numeric(fit$b)))
  )
}

# parallel when the job has several cores (SLURM_CPUS_PER_TASK)
n_cores <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
meta_t0 <- proc.time()
meta_by_gene <- split(meta_input, meta_input$gene)
meta_fits <- parallel::mclapply(meta_by_gene, fit_meta_gene, mc.cores = n_cores)
meta_stats <- bind_rows(meta_fits, .id = "gene") %>%
  mutate(meta_q = p.adjust(meta_p, method = "BH")) %>%
  left_join(
    meta_input %>%
      select(gene, gene_name, estimate, logFC) %>%
      pivot_wider(
        names_from = estimate, values_from = logFC, names_glue = "{estimate}_logFC"
      ),
    by = "gene"
  ) %>%
  relocate(gene, gene_name, meta_model, meta_logFC, meta_se, meta_ci_lb,
           meta_ci_ub, meta_p, meta_q)
message(
  "Meta-analysis: ", nrow(meta_stats), " genes in ",
  round((proc.time() - meta_t0)[["elapsed"]] / 60, 1), " min (", n_cores,
  " core(s)) | fits: ", paste(names(table(meta_stats$meta_model)),
    table(meta_stats$meta_model), sep = " ", collapse = ", "),
  " | meta_q < 0.05: ", sum(meta_stats$meta_q < 0.05, na.rm = TRUE),
  " | Q p < 0.05 (heterogeneous): ",
  round(100 * mean(meta_stats$QEp < 0.05, na.rm = TRUE)), "% of genes",
  " | median I2: ", round(median(meta_stats$I2, na.rm = TRUE)), "%"
)
write_csv(meta_stats, paste0(outdir, "metaanalysis_all_genes.csv"))

### comparator 1) high frequency DEGs ###
print(paste0("Finding high-frequency ('majority vote') DEGs..."))
freq_degs <- consensus_long %>%
  select(!c(metric, value)) %>%
  distinct() %>%
  add_count(gene)

### comparator 2) robust rank aggregate -- create ranked lists per contrast ###
print(paste0("Finding robust rank aggregate (RRA) DEGs..."))
# Each list is that contrast's own DEG list (|logFC| > 0.5 and adj.P < 0.1,
# from 08_find_degs.R), with N = every gene tested. This is the partial
# (top-k) list setting RRA was designed for: a gene missing from a list is
# treated as ranked last. The lists are built BEFORE the n_contrasts > 1
# filter, so removing single-contrast DEGs does not shift anyone's rank; the
# consensus genes are kept afterwards.
# Ranking complete lists of all tested genes was tried and not kept: it
# ignores effect size (favouring highly expressed, small-effect genes) and
# gives full weight to near-empty contrasts (PATH3vsWT: 6 DEGs, IPSC_HD: 10).
# With partial lists the Score tracks how many lists a gene is in, so RRA and
# the frequency method are NOT independent lines of evidence. VUSvsWT and
# PATH2vsWT share a WT line, so RRA also double-counts Shaw; it is kept only as
# a comparator to the replication test.
# P.Value gives the same order as adj.P.Val but without BH ties; |t| breaks
# the remaining ties among rounded P = 0 genes. Ranking is direction-agnostic.
tested_unfilt <- combined_unfilt %>%
  filter(!contrast %in% contrasts_skip)
deg_lists_df <- combined_degs %>%
  filter(!contrast %in% contrasts_skip)

min_list_n <- 50
small <- deg_lists_df %>% count(contrast) %>% filter(n < min_list_n)
if (nrow(small)) {
  message("RRA: dropping short DEG lists -- ",
          paste(small$contrast, small$n, sep = ": ", collapse = ", "))
  deg_lists_df <- deg_lists_df %>% filter(!contrast %in% small$contrast)
}

universe_n <- n_distinct(tested_unfilt$gene)

rank_contrast_lists <- function(df) {
  lists <- df %>%
    distinct(contrast, gene, .keep_all = TRUE) %>%
    arrange(P.Value, desc(abs(t))) %>%
    split(.$contrast) %>%
    map(~ .x$gene)
  lists[lengths(lists) > 0]
}

ranked_lists <- rank_contrast_lists(deg_lists_df)
message(
  "RRA: ", length(ranked_lists), " contrast DEG lists (sizes ",
  paste(lengths(ranked_lists), collapse = ", "), "), N = ", universe_n
)

# aggregate, then keep the consensus genes
rra_all <- aggregateRanks(ranked_lists, N = universe_n, exact = TRUE)
rra <- rra_all %>%
  filter(Name %in% consensus_degs$gene)
write_csv(rra, paste0(outdir, "rankaggregate_degs.csv"))

###### FILTER AND SAVE SIGNATURES ######
gene_names <- distinct(consensus_degs, gene, gene_name)

# save majority/high freq signature
top_freq <- freq_degs %>%
  distinct(gene, gene_name, n) %>%
  left_join(entrez_degs, by = "gene") %>%
  left_join(select(replication, gene, p_rep), by = "gene") %>%
  mutate(method = "majority") %>%
  # n has heavy ties; break them on the replication p (genes not tested in
  # both datasets go last) so the signature is exactly numsig genes
  arrange(desc(n), p_rep) %>%
  slice_head(n = numsig)
print(
  paste0(
    length(
      unique(top_freq$gene)
    ), " DEGs with frequencies: ", paste(unique(top_freq$n), collapse = ", ")
  )
)

write_csv(top_freq, paste0(outdir, "majorityfreq_consensus_signature.csv"))

# save RRA signature
rra_results <- rra %>%
  rename(gene = Name) %>%
  left_join(gene_names, by = "gene") %>%
  left_join(entrez_degs, by = "gene") %>%
  slice_min(order_by = Score, n = numsig, with_ties = FALSE) %>%
  mutate(method = "RRA")

write_csv(rra_results, paste0(outdir, "rankaggregate_consensus_signature.csv"))

### RRA + meta-analysis signature: the LINCS query (11_signature_reversion.R) ###
# The original design: RRA picks the genes (consensus genes with RRA Score <
# 0.05) and the meta-analysis pooled logFC gives each one a direction and an
# effect size (|meta_logFC| > 0.1). Genes whose pooled logFC is near zero
# (contrasts cancel out) are left out of the query. n_same_sign (of 6
# estimates), I2 and meta_q are kept so the query can be checked against the
# genes with the most consistent direction.
lfc_th <- 0.1
rra_score_th <- 0.05
rra_meta <- rra %>%
  rename(gene = Name) %>%
  left_join(gene_names, by = "gene") %>%
  left_join(entrez_degs, by = "gene") %>%
  left_join(
    select(meta_stats, gene, meta_model, meta_logFC, meta_se, meta_ci_lb,
           meta_ci_ub, meta_p, meta_q, QEp, I2, n_same_sign),
    by = "gene"
  ) %>%
  mutate(
    Direction = case_when(
      Score < rra_score_th & meta_logFC > lfc_th ~ "Up",
      Score < rra_score_th & meta_logFC < -lfc_th ~ "Down",
      TRUE ~ "Non-significant/inconsistent"
    )
  ) %>%
  arrange(Score)
rra_meta_sig <- rra_meta %>%
  filter(Direction != "Non-significant/inconsistent") %>%
  mutate(method = "RRA_meta")
message(
  "RRA-meta: ", sum(rra_meta$Score < rra_score_th), " consensus genes with RRA ",
  "Score < ", rra_score_th, " | ", sum(rra_meta_sig$Direction == "Up"), " up / ",
  sum(rra_meta_sig$Direction == "Down"), " down at |meta_logFC| > ", lfc_th,
  " | of these, >= 5 of ", k_meta, " estimates agree in sign: ",
  sum(rra_meta_sig$n_same_sign >= 5, na.rm = TRUE)
)
print(table(rra_meta_sig$Direction, rra_meta_sig$n_same_sign))
write_csv(rra_meta, paste0(outdir, "RRA_meta_DEGs.csv"))
write_csv(rra_meta_sig, paste0(outdir, "RRA_meta_consensus_signature.csv"))

# signatures compared throughout (Ensembl IDs); RRA_meta at the same size as
# the other methods (its top numsig genes by RRA Score)
sig_list_ens <- list(
  Replication = rep_signature$gene,
  RRA = rra_results$gene,
  RRA_meta = head(rra_meta_sig$gene, numsig),
  Freq = top_freq$gene
)

###### VALIDATION ######
## compare overlap between options for finding signature ##
compare_sigs <- imap_dfr(sig_list_ens, ~ tibble(gene = .x, method = .y)) %>%
  distinct() %>%
  mutate(value = 1) %>%
  pivot_wider(names_from = method, values_from = value, values_fill = 0) %>%
  column_to_rownames(var = "gene")

# per-contrast DEG logFC (NA = not a DEG in that contrast) for the consensus
# genes and the replicated genes. Built from every DEG, not consensus_wide, so
# a replicated gene that is a DEG in only one contrast still shows it.
dataset_sig_degs <- combined_degs %>%
  filter(
    !contrast %in% contrasts_skip,
    gene %in% union(consensus_degs$gene, rep_signature$gene)
  ) %>%
  select(gene, gene_name, contrast, dataset, logFC) %>%
  unite("contrast_dataset", contrast, dataset) %>%
  mutate(contrast_dataset = paste0(contrast_dataset, "_logFC")) %>%
  distinct(gene, contrast_dataset, .keep_all = TRUE) %>%
  pivot_wider(names_from = contrast_dataset, values_from = logFC)

safely_plot({
png(
  paste0(
    outdir, "upset_plot_compare_sigs.png"
  ),
  width = 30, height = 20, units = "cm", res = 300
)
print(upset(compare_sigs, sets = colnames(compare_sigs), order.by = "freq"))
dev.off()
}, "upset_signatures")

# compare to Tanaka et al DEG
tanaka_genes <- gorth(
  query = tanaka_degs$gene,
  source_organism = "mmusculus",
  target_organism = "hsapiens"
)

valid_degs <- tanaka_degs %>%
  inner_join(tanaka_genes, by = c("gene" = "input_ensg")) %>%
  select(
    gene = ortholog_ensg,
    logFC,
    padj = adj.P.Val, contrast, dataset
  ) %>%
  bind_rows(wong_fibro, wong_neu) %>%
  mutate(
    contrast = coalesce(contrast, "unknown"),
    dataset = coalesce(dataset, "wong")
  ) %>%
  filter(!is.na(gene))
write_csv(valid_degs, paste0(outdir, "validation_datasets_DEGs.csv"))

# NA = not a DEG in that contrast/dataset (kept distinct from logFC = 0)
# Tanaka rows carry no gene_name (Wong rows do), so pivot on gene alone and
# attach one name per gene afterwards; pivoting on gene + gene_name split
# genes found in both validation studies across two rows.
valid_names <- bind_rows(
  distinct(dataset_sig_degs, gene, gene_name),
  valid_degs %>% filter(!is.na(gene_name)) %>% distinct(gene, gene_name),
  tanaka_genes %>% select(gene = ortholog_ensg, gene_name = ortholog_name)
) %>%
  # priority: consensus name, then Wong symbol, then Tanaka ortholog name
  filter(!is.na(gene), !is.na(gene_name)) %>%
  distinct(gene, .keep_all = TRUE)

valid_degs_wide <- valid_degs %>%
  unite("contrast_dataset", contrast, dataset) %>%
  distinct(gene, contrast_dataset, .keep_all = TRUE) %>%
  select(gene, contrast_dataset, logFC) %>%
  pivot_wider(names_from = contrast_dataset, values_from = logFC) %>%
  # keep genes from either the validation sets or the consensus set
  full_join(select(dataset_sig_degs, -gene_name), by = "gene") %>%
  left_join(valid_names, by = "gene") %>%
  relocate(gene_name, .after = gene)
stopifnot(!anyDuplicated(valid_degs_wide$gene))

write_csv(
  valid_degs_wide, paste0(outdir, "validation_datasets_consensus_DEGs.csv")
)

# --- create column annotations --- #
mat_cols <- colnames(valid_degs_wide)[3:ncol(valid_degs_wide)]

# define groups
col_groups <- case_when(
  grepl("_cardo_logFC$", mat_cols) ~ "cardo",
  grepl("_shaw_logFC$", mat_cols) ~ "shaw",
  mat_cols == "fe_logFC" ~ "pooled",
  TRUE ~ "validation"
)

# set colors by group
col_anno_colors <- c(
  "cardo"      = "#984EA3", # Purple
  "shaw"       = "#377EB8", # Blue
  "pooled"     = "#4DAF4A", # Green (fixed-effect pooled logFC)
  "validation" = "black" # Black
)

# create column annotation object
column_ha <- HeatmapAnnotation(
  Source = col_groups,
  col = list(Source = col_anno_colors),
  show_annotation_name = FALSE
)

# prepare Matrix
plot_mat <- as.matrix(valid_degs_wide[, 3:ncol(valid_degs_wide)])
rownames(plot_mat) <- valid_degs_wide$gene
plot_clust <- cluster_na_matrix(plot_mat)

# color scale for logFC: 99th percentile of |logFC| across the DEG matrix, so
# a few very large Cardo fold changes do not wash out everything else
# (colorRamp2 clamps values beyond the range)
max_lfc <- unname(quantile(abs(plot_mat), 0.99, na.rm = TRUE))
col_fun <- circlize::colorRamp2(
  c(-max_lfc, 0, max_lfc), c("blue", "white", "red")
)

# plot
safely_plot({
pdf(paste0(outdir, "heatmap_all_degs_validation.pdf"), width = 10, height = 20)
draw(Heatmap(
  plot_mat,
  name = "Log2FC",
  top_annotation = column_ha,
  row_labels = valid_degs_wide$gene_name,
  col = col_fun,
  na_col = "grey90",
  cluster_rows = plot_clust$rows,
  cluster_columns = plot_clust$cols,
  show_row_dend = FALSE,
  row_names_gp = gpar(fontsize = 6),
  border = TRUE
))
dev.off()
}, "all_degs_validation")

# --- create row (gene) annotations --- #
### gene functional pathway annotations ###
pathway_map <- list(
  "Forebrain_Dev" = "GO:0030900", # forebrain dev
  "PI3K_AKT" = "REAC:R-HSA-5653656", # Reactome: PI3K/AKT Signaling
  "NF-kappa_B" = "KEGG:04064", # NF-kappa B signaling
  "PPAR" = "KEGG:03320", # PPAR signaling
  "MAPK" = "KEGG:04010", # MAPK signaling
  "Wnt" = "KEGG:04310" # KEGG: Wnt signaling pathway
)

target_pathway_ids <- unlist(pathway_map)

pathway_df <- gconvert(
  query = target_pathway_ids,
  organism = "hsapiens",
  target = "HGNC",
  mthreshold = Inf,
  filter_na = TRUE
)

pathways <- pathway_df %>%
  dplyr::select(input, target) %>%
  rename("STANDARD_NAME" = input, "GeneSymbol" = target) %>%
  filter(!is.na(GeneSymbol))
str(pathways)

# filter for DEGs that are also in at least one validation set
valid_degs_min <- valid_degs_wide %>%
  select(!any_of(c(
    "PATH3vsWT_shaw_logFC", "IPSC_HD_shaw_logFC",
    "HDvsWT_tanaka1", "HDvsWT_tanaka2"
  ))) %>%
  filter(if_any(any_of(c("fibro_wong", "neu_wong")), ~ !is.na(.x))) %>%
  filter(gene_name %in% pathways$GeneSymbol)

message("valid_degs_min rows: ", nrow(valid_degs_min))

# define row annotation based on established pathways
pathways_pivoted <- pathways %>%
  distinct() %>%
  filter(STANDARD_NAME %in% target_pathway_ids) %>%
  mutate(value = 1) %>%
  pivot_wider(
    names_from = STANDARD_NAME, values_from = value, values_fill = 0
  )

# identify missing target columns and add them filled with 0
missing_cols <- setdiff(target_pathway_ids, names(pathways_pivoted))
if (length(missing_cols) > 0) {
  for (col in missing_cols) {
    pathways_pivoted[[col]] <- 0
  }
}

# join with DEGs and add pathway names
pathways_wide <- valid_degs_wide %>%
  rename("GeneSymbol" = gene_name) %>%
  left_join(pathways_pivoted, by = "GeneSymbol") %>%
  mutate(across(where(is.numeric), ~ replace_na(., 0))) %>%
  # assign a single, prioritized pathway using case_when
  mutate(
    Pathway = case_when(
      # Highest Priority
      `KEGG:04310` == 1 ~ "Wnt",
      `GO:0030900` == 1 ~ "Forebrain_Dev",
      `REAC:R-HSA-5653656` == 1 ~ "PI3K_AKT",
      `KEGG:04064` == 1 ~ "NF-kappa_B",
      `KEGG:04010` == 1 ~ "MAPK",
      `KEGG:03320` == 1 ~ "PPAR",
      TRUE ~ "Other"
    )
  ) %>%
  # prepare for ComplexHeatmap annotation
  column_to_rownames(var = "gene") %>%
  select(GeneSymbol, Pathway, all_of(target_pathway_ids))
str(pathways_wide)

# filter pathways for genes in plot matrix
plot_annotation <- pathways_wide %>%
  filter(row.names(.) %in% valid_degs_min$gene) %>%
  select(Pathway)

# Define a distinct color for each pathway
unique_pathways <- unique(plot_annotation$Pathway)
pathway_colors <- setNames(
  c(RColorBrewer::brewer.pal(
    min(length(unique_pathways), 8), "Set1"
  ), "#D3D3D3"),
  c(unique_pathways, "Other")
)

# create row annotation
gene_ha <- rowAnnotation(
  Pathway = plot_annotation$Pathway,
  col = list(Pathway = pathway_colors),
  show_annotation_name = TRUE
)

### plot heatmap ###
min_mat <- as.matrix(valid_degs_min[, 3:length(valid_degs_min)])
min_clust <- cluster_na_matrix(min_mat)
heatmap_obj <- Heatmap(
  min_mat,
  name = "Log2(Fold Change)",
  col = col_fun,
  na_col = "grey90",
  row_labels = valid_degs_min$gene_name,
  row_names_gp = gpar(fontsize = 6),
  cluster_rows = min_clust$rows,
  cluster_columns = min_clust$cols,
  right_annotation = gene_ha,
  border = TRUE,
  column_title = "Significant SETBP1-HD DEGs Across Studies"
)

# save
safely_plot({
pdf(paste0(outdir, "validation_degs_min.pdf"), width = 10, height = 22)
draw(heatmap_obj, column_title_gp = gpar(fontsize = 14, fontface = "bold"))
dev.off()
}, "validation_degs_min")

heatmap_by_method <- function(full_deg_df, genes, gene_data, title) {
  # filter and select sig degs
  plot_data <- full_deg_df %>%
    filter(gene %in% genes) %>%
    column_to_rownames("gene")
  print(head(plot_data))

  annotation_df <- gene_data %>%
    filter(row.names(.) %in% genes) %>%
    select(Pathway)

  gene_ha <- rowAnnotation(
    Pathway = annotation_df$Pathway,
    col = list(Pathway = pathway_colors)
  )

  # create plot
  mat <- as.matrix(plot_data[, 2:length(plot_data)])
  clust <- cluster_na_matrix(mat)
  hm <- Heatmap(
    mat,
    name = "Log2(Fold Change)",
    col = col_fun,
    na_col = "grey90",
    row_labels = plot_data$gene_name,
    row_names_gp = gpar(fontsize = 6),
    cluster_rows = clust$rows,
    cluster_columns = clust$cols,
    right_annotation = gene_ha,
    top_annotation = column_ha,
    border = TRUE,
    column_title = paste0(title, "-Based SETBP1-HD Consensus Signature")
  )
  hm
}

# plot heatmap for each method (a signature with no genes, e.g. no replicated
# genes, gets no heatmap)
hm_list <- lapply(seq_along(sig_list_ens), function(sig) {
  if (!any(valid_degs_wide$gene %in% sig_list_ens[[sig]])) {
    message(
      "No genes in the ", names(sig_list_ens)[[sig]],
      " signature -- skipping its heatmap"
    )
    return(NULL)
  }
  heatmap_by_method(
    full_deg_df = valid_degs_wide,
    genes = sig_list_ens[[sig]],
    gene_data = pathways_wide,
    title = names(sig_list_ens)[[sig]]
  )
})
hm_list <- Filter(Negate(is.null), hm_list)

# save all plots to one PDF
safely_plot({
pdf(
  paste0(outdir, "heatmap_validation_annotation_by_sig.pdf"),
  width = 10, height = 18
)
for (plot in hm_list) {
  draw(plot)
}
dev.off()
}, "validation_anno_by_sig")

# RRA signature genes left out of the RRA-meta signature because their pooled
# logFC is near zero (the contrasts disagree in direction)
rra_meta_excluded <- setdiff(rra_results$gene, rra_meta_sig$gene)
message(
  "RRA signature genes excluded by the meta logFC threshold: ",
  length(rra_meta_excluded), " of ", nrow(rra_results)
)
if (any(valid_degs_wide$gene %in% rra_meta_excluded)) {
  safely_plot({
    pdf(paste0(outdir, "heatmap_rra_meta_excluded.pdf"), width = 10, height = 18)
    draw(heatmap_by_method(
      valid_degs_wide, rra_meta_excluded, pathways_wide,
      title = "RRA Genes Excluded by Meta logFC Threshold"
    ))
    dev.off()
  }, "rra_meta_excluded")
}


### heatmaps annotated by replication status ###
status_colors <- c(
  "Up (core)"          = "#B2182B",
  "Up"                 = "#F4A582",
  "Down"               = "#92C5DE",
  "Down (core)"        = "#2166AC",
  "Not replicated"     = "#BDBDBD",
  "Not tested in both" = "white"
)
validation_cols <- setdiff(
  names(valid_degs_wide), c("gene", "gene_name", names(dataset_sig_degs))
)

# logFC heatmap for the given Ensembl IDs: every contrast's logFC (shown for
# all genes, as used by the replication test), validation-study logFC (NA =
# not a DEG there), and the pooled logFC, with a replication-status annotation
heatmap_by_replication <- function(genes, title, show_names = TRUE) {
  plot_data <- tibble(gene = unique(genes)) %>%
    left_join(
      replication %>%
        select(gene, gene_name, all_of(desc_lfc_cols), fe_logFC, rep_status),
      by = "gene"
    ) %>%
    left_join(
      valid_degs_wide %>%
        select(gene, valid_name = gene_name, all_of(validation_cols)),
      by = "gene"
    ) %>%
    mutate(
      gene_name = coalesce(gene_name, valid_name, gene),
      rep_status = factor(
        replace_na(as.character(rep_status), "Not tested in both"),
        levels = names(status_colors)
      )
    ) %>%
    select(-valid_name)

  mat <- plot_data %>%
    select(all_of(desc_lfc_cols), all_of(validation_cols), fe_logFC) %>%
    as.matrix()
  colnames(mat) <- sub("_logFC$", "", colnames(mat))
  rownames(mat) <- plot_data$gene
  clust <- cluster_na_matrix(mat)

  mat_groups <- case_when(
    colnames(mat) %in% sub("_logFC$", "", desc_lfc_cols) &
      grepl("_cardo$", colnames(mat)) ~ "cardo",
    colnames(mat) %in% sub("_logFC$", "", desc_lfc_cols) &
      grepl("_shaw$", colnames(mat)) ~ "shaw",
    colnames(mat) == "fe" ~ "pooled",
    TRUE ~ "validation"
  )

  Heatmap(
    mat,
    name = "Log2(Fold Change)",
    col = col_fun,
    na_col = "grey90",
    row_labels = plot_data$gene_name,
    show_row_names = show_names,
    row_names_gp = gpar(fontsize = 7),
    cluster_rows = clust$rows,
    cluster_columns = FALSE,
    show_row_dend = FALSE,
    left_annotation = rowAnnotation(
      Replication = plot_data$rep_status,
      col = list(
        Replication = status_colors[levels(droplevels(plot_data$rep_status))]
      )
    ),
    top_annotation = HeatmapAnnotation(
      Source = mat_groups,
      col = list(Source = col_anno_colors),
      show_annotation_name = FALSE
    ),
    border = TRUE,
    column_title = title
  )
}

# 1) replicated genes
rep_heatmap_file <- paste0(outdir, "heatmap_replicated_signature.pdf")
if (nrow(rep_signature) > 0) {
  safely_plot({
  pdf(rep_heatmap_file, width = 10, height = 20)
  draw(heatmap_by_replication(
    rep_signature$gene,
    title = paste0(
      "Genes replicated across Cardo and Shaw (q_rep < ", q_rep_th,
      ", n = ", nrow(rep_signature), ")"
    ),
    show_names = nrow(rep_signature) <= 150
  ))
  dev.off()
  }, "replicated_signature")
} else {
  # drop a previous run's heatmap so it is not mistaken for this run's
  if (file.exists(rep_heatmap_file)) file.remove(rep_heatmap_file)
  message("No replicated genes -- no replicated-signature heatmap")
}

# 2) genes of interest (any replication status)
goi <- c(
  "TRIM71", "HMGA2", "IGF2BP1", "IGF2BP2", "IGF2BP3", "MYCN",
  "CCND1", "ARID3B", "DNMT3A", "DNMT3B", "PAX6", "EMX2", "OTX1", "OTX2",
  "EML1", "SOX2", "FOXP2"
)
goi_names <- bind_rows(
  select(replication, gene, gene_name),
  select(valid_degs_wide, gene, gene_name)
) %>%
  filter(gene_name %in% goi | str_starts(gene_name, "CACN")) %>%
  distinct(gene, .keep_all = TRUE)

# genes absent here were neither tested in both datasets nor a validation DEG
message(
  "Genes of interest not found: ",
  paste(setdiff(goi, goi_names$gene_name), collapse = ", ")
)

safely_plot({
pdf(paste0(outdir, "heatmap_genes_of_interest_replication.pdf"),
    width = 10, height = 9)
draw(heatmap_by_replication(
  goi_names$gene,
  title = "Genes of Interest (incl. CACN*) by Replication Status"
))
dev.off()
}, "goi_replication")


###### ORA OF CONSENSUS SIGNATURES ######
# run ORA for each signature against the genes tested in both datasets (the
# replication universe); RRA/Freq genes outside it are dropped so all three
# signatures share one background
rep_universe <- replication$gene
# empty signatures (e.g. no replicated genes) are left out of the query
ora_queries <- map(sig_list_ens, ~ intersect(.x, rep_universe)) %>%
  keep(~ length(.x) > 0)
ora_all <- if (length(ora_queries) > 0) {
  gost(
    ora_queries,
    sources = c("GO", "KEGG", "WP"),
    evcodes = TRUE,
    custom_bg = rep_universe,
    domain_scope = "custom_annotated"
  )
}
# gost returns NULL when nothing is enriched
results_df <- if (is.null(ora_all)) tibble() else ora_all$result

write_csv(results_df, paste0(outdir, "ORA_signatures_results.csv"))

##### SIGNATURE PERFORMANCE VS VALIDATION SET #####
# background = genes tested in both datasets (the replication universe)
background_g <- unique(na.omit(replication$gene_name))
print(paste0("Number of background genes: ", length(background_g)))

# two reference sets, both restricted to the background:
#  - deg_only: DEGs from the independent Tanaka (mouse) and Wong studies
#  - pathway_plus_deg: deg_only plus every gene in the six broad pathways
#    used for heatmap annotation (much larger; pathway membership is not
#    independent validation, so only deg_only is used in figures)
# Tanaka (hematopoietic progenitors) and Wong fibroblasts are not neural, and
# Wong induced neurons contribute only ~190 DEGs, so expect few overlaps.
validation_sets <- list(
  deg_only = intersect(unique(c(
    tanaka_genes$ortholog_name,
    wong_neu$gene_name, wong_fibro$gene_name
  )), background_g),
  pathway_plus_deg = intersect(unique(c(
    pathways$GeneSymbol,
    tanaka_genes$ortholog_name,
    wong_neu$gene_name, wong_fibro$gene_name
  )), background_g)
)
print(lengths(validation_sets))
base_rates <- lengths(validation_sets) / length(background_g)

# precision with a binomial CI
precision_ci <- function(sig_genes, true_genes) {
  sig_genes <- unique(sig_genes)
  tp <- length(intersect(sig_genes, true_genes))
  bt <- binom.test(tp, length(sig_genes))
  tibble(
    n_genes = length(sig_genes), tp = tp,
    precision = unname(bt$estimate),
    ci_lb = bt$conf.int[1], ci_ub = bt$conf.int[2]
  )
}

# recall and F1 scale with signature size, so compare signatures at matched N
# (the number of replicated genes): RRA, RRA_meta and Freq are cut to their top
# N. With no replicated genes there is nothing to match, so they are compared
# at their full size (numsig) and the empty Replication signature is left out.
n_match <- nrow(rep_signature)
if (n_match == 0) {
  n_match <- numsig
  message(
    "No replicated genes: comparing RRA, RRA_meta and Freq at full size (",
    numsig, " genes)"
  )
}
sig_list_sym <- list(
  Replication = rep_signature$gene_name,
  RRA = head(rra_results$gene_name, n_match),
  RRA_meta = head(rra_meta_sig$gene_name, n_match),
  Freq = head(top_freq$gene_name, n_match)
) %>%
  map(~ intersect(unique(na.omit(.x)), background_g)) %>%
  keep(~ length(.x) > 0)
print(lengths(sig_list_sym))

performance_by_set <- map_df(names(validation_sets), function(vs) {
  map_df(names(sig_list_sym), function(name) {
    bind_cols(
      calculate_sig_performance(
        sig_list_sym[[name]], validation_sets[[vs]], background_g
      ),
      precision_ci(sig_list_sym[[name]], validation_sets[[vs]]) %>%
        select(N_genes = n_genes, Precision_ci_lb = ci_lb,
               Precision_ci_ub = ci_ub)
    ) %>%
      mutate(
        Signature = name, Validation_set = vs,
        Enrichment_over_base = Precision / base_rates[[vs]]
      )
  })
}) %>%
  select(Validation_set, Signature, N_genes, everything()) %>%
  arrange(Validation_set, desc(Precision))

print(paste0("Performance metrics for signatures vs validation genes: "))
print(performance_by_set)

write_csv(
  performance_by_set,
  paste0(outdir, "signature_performance_by_validation_set.csv")
)
# deg_only set only, in the format figure_3.R reads
performance_results <- performance_by_set %>%
  filter(Validation_set == "deg_only") %>%
  select(-Validation_set)
write_csv(
  performance_results, paste0(outdir, "signature_performance_metrics.csv")
)

# direction check against the one neural validation set (Wong induced neurons)
wong_neu_dir <- rep_signature %>%
  inner_join(select(wong_neu, gene, wong_logFC = logFC), by = "gene")
message(
  "Replicated genes that are Wong iN DEGs: ", nrow(wong_neu_dir),
  " | same direction: ",
  sum(sign(wong_neu_dir$fe_logFC) == sign(wong_neu_dir$wong_logFC))
)

###### SIGNATURE DIAGNOSTICS ######
### forest plots of per-contrast logFC for key genes ###
# every contrast's logFC +/- 95% CI, marked by role (the replication test pair,
# the meta-analysis inputs, other contrasts), with two pooled estimates as
# diamonds: the fixed-effect replication pair and the meta-analysis
forest_genes <- unique(c(
  head(rep_signature$gene_name, 8),
  head(rra_meta_sig$gene_name, 8),
  "CACNA1D", "ELAVL4", "GRM3", "STMN3", "PCBP4", "EML1", "SOX2", "MYCN",
  "SPON1" # sign-discordant example: down in Cardo d15, up in Shaw NPC_HD
))

pooled_role <- paste0(
  "Fixed effect (", rep_contrasts[["cardo"]], " + ", rep_contrasts[["shaw"]], ")"
)
meta_role <- paste0("Meta-analysis (", k_meta, " estimates, random effects)")
forest_roles <- c(
  "Replication test", "Meta-analysis input", "Other contrast", pooled_role,
  meta_role
)
forest_row_levels <- combined_unfilt %>%
  distinct(dataset, contrast) %>%
  filter(contrast %in% describe_contrasts) %>%
  arrange(match(contrast, describe_contrasts)) %>%
  transmute(row = paste(dataset, contrast, sep = ": ")) %>%
  pull(row)
forest_rows <- combined_unfilt %>%
  filter(contrast %in% describe_contrasts, gene_name %in% forest_genes) %>%
  left_join(contrast_df, by = c("dataset", "contrast")) %>%
  transmute(
    gene, gene_name, dataset, contrast, logFC,
    half_ci = qt(0.975, df_total) * logFC / t,
    role = case_when(
      contrast %in% rep_contrasts ~ "Replication test",
      contrast %in% meta_design$estimate ~ "Meta-analysis input",
      TRUE ~ "Other contrast"
    )
  ) %>%
  bind_rows(
    replication %>%
      filter(gene_name %in% forest_genes) %>%
      transmute(
        gene, gene_name, dataset = "pooled", contrast = "Fixed effect",
        logFC = fe_logFC, half_ci = qnorm(0.975) * fe_se,
        role = pooled_role
      ),
    meta_stats %>%
      filter(gene_name %in% forest_genes, meta_model != "failed") %>%
      transmute(
        gene, gene_name, dataset = "pooled", contrast = "Meta-analysis",
        logFC = meta_logFC, half_ci = (meta_ci_ub - meta_ci_lb) / 2,
        role = meta_role
      )
  ) %>%
  left_join(select(replication, gene, q_rep), by = "gene") %>%
  left_join(select(meta_stats, gene, I2), by = "gene") %>%
  mutate(
    panel = paste0(
      gene_name, "  (q_rep = ", signif(q_rep, 2), ", I2 = ", round(I2), "%)"
    ),
    role = factor(role, levels = forest_roles),
    row = factor(
      paste(dataset, contrast, sep = ": "),
      levels = rev(c(
        forest_row_levels, "pooled: Fixed effect", "pooled: Meta-analysis"
      ))
    )
  )

p_forest <- ggplot(forest_rows, aes(x = logFC, y = row, colour = role)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = logFC - half_ci, xmax = logFC + half_ci),
                width = 0.25) +
  geom_point(aes(shape = role), size = 2.4) +
  scale_shape_manual(values = setNames(c(16, 16, 16, 18, 18), forest_roles)) +
  scale_colour_manual(values = setNames(
    c("black", "#984EA3", "grey60", "#4DAF4A", "#FF7F00"), forest_roles
  )) +
  facet_wrap(~panel, scales = "free_x", ncol = 4) +
  labs(x = "log2 fold change (95% CI)", y = NULL, colour = NULL, shape = NULL) +
  theme_bw() +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"))

safely_plot({
ggsave(paste0(outdir, "forest_headline_genes.pdf"), p_forest,
       width = 16, height = 3 + 2.2 * ceiling(length(forest_genes) / 4))
}, "forest_headline_genes")

### module-level tests ###
# For curated gene modules, how consistently does each contrast move the whole
# module in the expected direction? limma::cameraPR tests the module's mean t
# against the other genes' t, allowing for correlation between genes in the
# module (default inter.gene.cor = 0.01); the earlier Wilcoxon test ignored it.
# The fate modules test the shared phenotype seen at the program level: loss of
# forebrain identity, gain of neural crest / sensory-neuron genes. The crest
# list overlaps the genes that separate Shaw's two NPC culture states
# (time_course_heterogeneity.R), so for Shaw it is exploratory; for Cardo it is
# an independent test.
modules <- list(
  Forebrain = c(
    "FOXG1", "EMX1", "EMX2", "LHX2", "EOMES", "SIX3", "OTX1", "NR2F1"
  ),
  Neural_crest_sensory = c(
    "SOX10", "FOXD3", "PRPH", "POU4F1", "ISL1", "NTRK1", "P2RX3", "PRDM12"
  ),
  G2M_proliferation = c(
    "MKI67", "FOXM1", "CCNB1", "PLK1", "BIRC5", "AURKB", "FAM83D", "TOP2A",
    "CDK1", "CCNA2", "BUB1", "CENPF", "KIF11", "NUSAP1", "UBE2C", "CDC20",
    "PRC1", "TPX2", "AURKA", "CENPE", "CCNB2", "KIF20A", "HMMR", "DLGAP5",
    "CDKN3"
  ),
  let7_targets = c(
    "LIN28A", "LIN28B", "TRIM71", "HMGA2", "IGF2BP1", "IGF2BP2", "IGF2BP3",
    "MYCN", "ARID3B", "CCND1", "NRAS", "KRAS", "DICER1", "E2F5"
  ),
  Ltype_Ca_channel = c(
    "CACNA1C", "CACNA1D", "CACNA1F", "CACNA1S", "CACNB1", "CACNB2", "CACNB3",
    "CACNB4", "CACNA2D1", "CACNA2D2", "CACNA2D3"
  )
)
# direction each module is expected to move under the hypotheses discussed:
# cell-cycle exit (down), let-7 derepression (targets down), calcium (up)
module_expected <- c(
  Forebrain = -1, Neural_crest_sensory = 1,
  G2M_proliferation = -1, let7_targets = -1, Ltype_Ca_channel = 1
)

module_tests <- combined_unfilt %>%
  filter(contrast %in% describe_contrasts) %>%
  group_by(dataset, contrast) %>%
  group_modify(function(d, key) {
    st <- setNames(d$t, d$gene_name)
    idx <- map(modules, ~ which(names(st) %in% .x))
    cam <- cameraPR(st, idx, sort = FALSE)
    tibble(
      module = names(modules),
      n_genes = lengths(idx),
      mean_t = map_dbl(idx, ~ mean(st[.x])),
      frac_expected_dir = map2_dbl(
        idx, module_expected[names(modules)], ~ mean(sign(st[.x]) == .y)
      ),
      camera_direction = cam[names(modules), "Direction"],
      camera_p = cam[names(modules), "PValue"]
    )
  }) %>%
  ungroup() %>%
  mutate(
    expected_direction = if_else(module_expected[module] > 0, "Up", "Down"),
    contrast = factor(contrast, levels = describe_contrasts)
  ) %>%
  arrange(module, contrast)

print(module_tests, n = Inf)
write_csv(module_tests, paste0(outdir, "module_tests.csv"))

### DEG presence (1) / absence (0) per contrast for consensus genes ###
presence_mat <- consensus_degs %>%
  mutate(present = 1L) %>%
  select(gene, contrast, dataset, present) %>%
  unite("contrast_dataset", contrast, dataset) %>%
  distinct() %>%
  pivot_wider(names_from = contrast_dataset, values_from = present,
              values_fill = 0L)

write_csv(presence_mat, paste0(outdir, "deg_presence_matrix.csv"))

#### END ####

# end timer
fptm <- proc.time()
(fptm[3] / 60)

#  session info
print(sessionInfo())
