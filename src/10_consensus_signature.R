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
### primary) replication across datasets ###
print(paste0("Testing replication of each gene across datasets..."))
# The two datasets are the independent units of replication, so each gets ONE
# estimate per gene at the neural progenitor stage (Shaw has only iPSC and NPC
# RNA-seq; Cardo day 34 cultures are neurons):
#   Cardo KOvsWT_NPC -- 08's KO vs WT contrast averaged over the two
#     progenitor days, 15 and 21. Day 34 is shown descriptively only.
#   Shaw NPC_HD -- limma's pooled contrast of the three HD lines vs the single
#     WT line. VUSvsWT, PATH2vsWT and PATH3vsWT all share that WT line, so
#     treating them as separate studies would count Shaw three times.
# "Core" genes also replicate with each Cardo progenitor day on its own.
# A random-effects meta-analysis of the six per-day/per-line contrasts was
# used before this and dropped: the contrasts do not estimate one common
# effect (median I^2 ~93%), so the pooled estimate mostly reflected
# between-contrast variance, and it counted Shaw's WT line three times.
#
# Test, on every gene tested in both datasets (so it does not depend on DEG
# calls): p_rep = max(P_cardo, P_shaw) if the two logFC signs agree, else 1.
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

# signatures compared throughout (Ensembl IDs)
sig_list_ens <- list(
  Replication = rep_signature$gene,
  RRA = rra_results$gene,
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
# (the number of replicated genes): RRA and Freq are cut to their top N. With
# no replicated genes there is nothing to match, so RRA and Freq are compared
# at their full size and the empty Replication signature is left out.
n_match <- nrow(rep_signature)
if (n_match == 0) {
  n_match <- numsig
  message(
    "No replicated genes: comparing RRA and Freq at their full size (",
    numsig, " genes)"
  )
}
sig_list_sym <- list(
  Replication = rep_signature$gene_name,
  RRA = head(rra_results$gene_name, n_match),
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
# every contrast's logFC +/- 95% CI; the two contrasts used in the replication
# test are highlighted and the fixed-effect pooled estimate is the diamond
forest_genes <- unique(c(
  head(rep_signature$gene_name, 8),
  "CACNA1D", "ELAVL4", "GRM3", "STMN3", "PCBP4", "EML1", "SOX2", "MYCN",
  "SPON1" # sign-discordant example: down in Cardo d15, up in Shaw NPC_HD
))

pooled_role <- paste0(
  "Pooled (", rep_contrasts[["cardo"]], " + ", rep_contrasts[["shaw"]], ")"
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
    role = if_else(contrast %in% rep_contrasts, "Replication test", "Other contrast")
  ) %>%
  bind_rows(
    replication %>%
      filter(gene_name %in% forest_genes) %>%
      transmute(
        gene, gene_name, dataset = "pooled", contrast = "Fixed effect",
        logFC = fe_logFC, half_ci = qnorm(0.975) * fe_se,
        role = pooled_role
      )
  ) %>%
  left_join(select(replication, gene, q_rep), by = "gene") %>%
  mutate(
    panel = paste0(gene_name, "  (q_rep = ", signif(q_rep, 2), ")"),
    row = factor(
      paste(dataset, contrast, sep = ": "),
      levels = rev(c(forest_row_levels, "pooled: Fixed effect"))
    )
  )

p_forest <- ggplot(forest_rows, aes(x = logFC, y = row, colour = role)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = logFC - half_ci, xmax = logFC + half_ci),
                width = 0.25) +
  geom_point(aes(shape = role), size = 2.4) +
  scale_shape_manual(values = setNames(
    c(16, 16, 18), c("Replication test", "Other contrast", pooled_role)
  )) +
  scale_colour_manual(values = setNames(
    c("black", "grey60", "#4DAF4A"),
    c("Replication test", "Other contrast", pooled_role)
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
# module in the expected direction? The Wilcoxon test (module t vs all other
# genes' t) ignores inter-gene correlation, so its p-value is optimistic;
# read it as descriptive.
modules <- list(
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
  G2M_proliferation = -1, let7_targets = -1, Ltype_Ca_channel = 1
)

module_tests <- map_df(names(modules), function(m) {
  combined_unfilt %>%
    filter(contrast %in% describe_contrasts) %>%
    group_by(dataset, contrast) %>%
    summarise(
      module = m,
      n_genes = sum(gene_name %in% modules[[m]]),
      mean_t = mean(t[gene_name %in% modules[[m]]]),
      frac_expected_dir = mean(
        sign(t[gene_name %in% modules[[m]]]) == module_expected[[m]]
      ),
      wilcox_p = wilcox.test(
        t[gene_name %in% modules[[m]]], t[!gene_name %in% modules[[m]]]
      )$p.value,
      .groups = "drop"
    )
}) %>%
  mutate(contrast = factor(contrast, levels = describe_contrasts)) %>%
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
