suppressPackageStartupMessages({
  library(argparse)
  library(tidyverse)
  library(signatureSearch)
  library(ExperimentHub)
  library(rhdf5)
})

# create parser object
parser <- ArgumentParser()

parser$add_argument("-i", "--input_dir",
  type = "character",
  metavar = "PATH",
  help = "Path to data directory"
)
parser$add_argument("-o", "--output_dir",
  type = "character",
  metavar = "PATH",
  help = "Path to the results directory to read consensus signature and write signatureSearch results" # nolint
)
parser$add_argument("--skip_sensitivity",
  action = "store_true", default = FALSE,
  help = "Skip the second LINCS query built from every RRA-meta gene (no direction-consistency filter)" # nolint
)

# get command line options, if help option encountered print help and exit
args <- parser$parse_args()

# source functions file if supplied
if (!is.null(args$functions)) source(args$functions)

# start timer
ptm <- proc.time()

#### Set variables for dataset ####

datapath <- args$input_dir
resdir <- args$output_dir
filepath <- paste0(resdir, "signature_reversion/")
querypath <- paste0(resdir, "consensus_signature/")
cachedir <- paste0(datapath, "ExperimentHubCache")
message("Location of cache directory: ", cachedir)

# create dirs if needed
if (!dir.exists(filepath)) dir.create(filepath, recursive = TRUE)
if (!dir.exists(cachedir)) dir.create(cachedir, recursive = TRUE)

###### EXPERIMENT HUB SET UP ######

setExperimentHubOption("ASK", FALSE)
setExperimentHubOption("CACHE", cachedir)

# Force a clean load of the hub
Sys.setenv(EXPERIMENT_HUB_CACHE = cachedir)
eh <- ExperimentHub(localHub = FALSE)

# lincs 2020 filepath and db exploration
message("Loading in lincs2 EH db...")
lincs2 <- eh[["EH7297"]]

# load LINCS perturbation annotations
data(lincs_pert_info2)
message("Loading in lincs2 annotation EH db...")

###### READ IN DATA ######

# RRA-meta signature (from 10_consensus_signature.R): consensus genes with RRA
# Score < 0.05, signed by the meta-analysis pooled logFC (|meta_logFC| > 0.1);
# entrez holds every mapped Entrez ID, ";"-separated
sig_genes <- read_csv(
  paste0(querypath, "RRA_meta_consensus_signature.csv"),
  col_types = cols(entrez = col_character())
)
# per-estimate logFCs behind each gene's pooled meta_logFC, used below to
# count how many estimates agree with the direction the query assigns
meta_stats <- read_csv(
  paste0(querypath, "metaanalysis_all_genes.csv"),
  show_col_types = FALSE
)
# SETBP1 regulatory targets
# Curated targets by Sasha Taluri
setbp1_targets_all <- read_csv(paste0(
  datapath, "260403_setbp1_targets.csv"
))
# Prioritized targets from coexpression & pathway analysis
setbp1_targets_top <- read_csv(paste0(
  resdir, "permutation_analysis/prioritized_setbp1_targets.csv"
))

###### PREPARE QUERY SIGNATURE ######

# genes available in LINCS DB
db_genes <- h5read(lincs2, "rownames", drop = TRUE)

# one LINCS-mapped Entrez ID per signature gene
sig_lincs <- sig_genes %>%
  separate_longer_delim(entrez, delim = ";") %>%
  filter(entrez %in% db_genes) %>%
  distinct(gene, .keep_all = TRUE)
message(
  "RRA-meta signature genes with an Entrez ID in LINCS: ",
  n_distinct(sig_lincs$gene), " of ", nrow(sig_genes)
)

# SIZE: Yang et al. 2022 (eLife 11:e71880) benchmarked LINCS query signature
# size and recommend 100 genes in total, up and down arms combined
n_query <- 50
meta_estimates <- c(
  "KOvsWT_15", "KOvsWT_21", "KOvsWT_34", "VUSvsWT", "PATH2vsWT", "PATH3vsWT"
)
count_estimates <- setdiff(meta_estimates, "PATH3vsWT")
max_dissent <- 1
min_agree <- length(count_estimates) - max_dissent

agreement <- meta_stats %>%
  dplyr::select(gene, meta_logFC, all_of(paste0(count_estimates, "_logFC"))) %>%
  pivot_longer(
    -c(gene, meta_logFC),
    names_to = "estimate", values_to = "logFC"
  ) %>%
  group_by(gene) %>%
  summarise(n_agree = sum(sign(logFC) == sign(meta_logFC)), .groups = "drop")
sig_lincs <- sig_lincs %>% left_join(agreement, by = "gene")
message(
  "Direction agreement counted over ", length(count_estimates), " estimates (",
  paste(count_estimates, collapse = ", "), "); keeping genes with >= ",
  min_agree, " agreeing"
)

# Both queries take up to n_query genes per direction (direction from the
# meta-analysis pooled logFC), ranked by RRA Score.
top_by_rra <- function(direction, consistent_only = TRUE) {
  sig_lincs %>%
    filter(
      Direction == direction,
      !consistent_only | (!is.na(n_agree) & n_agree >= min_agree)
    ) %>%
    arrange(Score) %>%
    slice_head(n = n_query)
}
degs_up <- top_by_rra("Up")
degs_down <- top_by_rra("Down")
all_up <- top_by_rra("Up", consistent_only = FALSE)
all_down <- top_by_rra("Down", consistent_only = FALSE)

iwalk(
  list(
    "Primary (consistent) up" = degs_up,
    "Primary (consistent) down" = degs_down,
    "Sensitivity (all genes) up" = all_up,
    "Sensitivity (all genes) down" = all_down
  ),
  function(q, nm) {
    message(
      nm, " query: ", nrow(q), " genes | max RRA Score = ",
      signif(max(q$Score), 3), " | meta_logFC range ",
      paste(round(range(q$meta_logFC), 2), collapse = " to "),
      " | min meta_q = ", signif(min(q$meta_q), 3),
      " | >= ", min_agree, " of ", length(count_estimates),
      " estimates agree: ", sum(q$n_agree >= min_agree, na.rm = TRUE)
    )
  }
)

###### SIGNATURE REVERSION ######

# query LINCS signatures and score every signature in the DB
run_lincs <- function(up, down) {
  qsig_lincs <- qSig(
    query = list(upset = up$entrez, downset = down$entrez),
    gess_method = "LINCS",
    refdb = lincs2
  )
  gess_lincs(qsig_lincs, sortby = "WTCS", tau = FALSE, workers = 1)
}
lincs <- run_lincs(degs_up, degs_down)
str(lincs)
write_rds(lincs, paste0(filepath, "lincs_results.rds"))

# reversal hits: significant negative connectivity (WTCS_FDR < 0.05) in
# brain/CNS-derived/relevant cells (HEK cells often used in neuro). Every
# downstream table (scripts 12, 13 and figure 5) starts from this set.
brain_cells <- c("NEU", "SHSY5Y", "NPC", "HEK293", "HEK293T")
fdr_th <- 0.05
lincs_brain_neg <- lincs@result %>%
  filter(cell %in% brain_cells, WTCS < 0)
lincs_brain <- lincs_brain_neg %>%
  filter(WTCS_FDR < fdr_th) %>%
  arrange(WTCS)
message(
  "Brain-cell signatures with WTCS < 0: ", nrow(lincs_brain_neg),
  " (", n_distinct(lincs_brain_neg$pert), " perturbagens) | WTCS_FDR < ",
  fdr_th, ": ", nrow(lincs_brain), " (", n_distinct(lincs_brain$pert),
  " perturbagens)"
)
head(lincs_brain)
write_csv(lincs_brain, paste0(filepath, "lincs_braincells_results.csv"))

###### CELL-TYPE ENRICHMENT OF REVERSAL HITS ######

# Do NOT judge a query design by how many brain-cell hits it returns.
# WTCS_FDR is calibrated per query, so 6-15% of the whole database clears
# FDR < 0.05 whatever the query is, and the raw count mostly tracks the
# spread of that query's score distribution rather than anything
# biological: a tighter query widens the WTCS spread and so returns MORE
# hits, not better ones.
#
# The honest within-run contrast is the hit RATE in neural lines against
# the database-wide rate, which holds the database composition fixed. A
# ratio above 1 means reversal hits concentrate in neural cells; below 1
# means they are depleted there. Compare THIS number across query designs.
# Measured so far: unfiltered 50/50 1.32x, 4 of 5 50/50 0.91x, 5 of 5
# 50/42 0.83x, 5 of 6 100/56 0.63x -- no filtered query has yet beaten no
# filter at all, which is the open question hanging over max_dissent.
#
# p_vs_database is a binomial test of that set's hit count against the
# database-wide rate. It is descriptive: signatures are not independent
# and cell lines differ in which perturbagens were assayed in them.
neural_cells <- c("NEU", "NPC", "SHSY5Y")
cell_sets <- list(
  database = unique(lincs@result$cell),
  brain = brain_cells,
  neural = neural_cells,
  HEK = c("HEK293", "HEK293T")
)
enrichment <- bind_rows(lapply(names(cell_sets), function(nm) {
  res <- lincs@result %>% filter(cell %in% cell_sets[[nm]])
  tibble(
    set = nm,
    n_signatures = nrow(res),
    n_hits = sum(res$WTCS < 0 & res$WTCS_FDR < fdr_th),
    hit_rate = n_hits / n_signatures
  )
}))
db_rate <- enrichment$hit_rate[enrichment$set == "database"]
enrichment <- enrichment %>%
  mutate(
    enrichment = hit_rate / db_rate,
    p_vs_database = mapply(
      function(x, n) binom.test(x, n, db_rate)$p.value, n_hits, n_signatures
    ),
    N_upset = unique(lincs@result$N_upset)[1],
    N_downset = unique(lincs@result$N_downset)[1],
    WTCS_sd = sd(lincs@result$WTCS)
  )

message(
  "Reversal-hit enrichment by cell type (query ",
  enrichment$N_upset[1], " up / ", enrichment$N_downset[1],
  " down, WTCS sd ", signif(enrichment$WTCS_sd[1], 3), "):"
)
for (i in seq_len(nrow(enrichment))) {
  message(
    "  ", formatC(enrichment$set[i], width = -9), " ",
    enrichment$n_hits[i], " / ", enrichment$n_signatures[i],
    " = ", signif(100 * enrichment$hit_rate[i], 3), "% | enrichment ",
    signif(enrichment$enrichment[i], 3), "x | p ",
    signif(enrichment$p_vs_database[i], 3)
  )
}
if (!is.na(enrichment$enrichment[enrichment$set == "neural"]) &&
      enrichment$enrichment[enrichment$set == "neural"] < 1) {
  message(
    "  NOTE: reversal hits are DEPLETED in neural lines for this query ",
    "(enrichment < 1). The hit count is not evidence the query improved."
  )
}
write_csv(enrichment, paste0(filepath, "reversal_hit_enrichment.csv"))

###### DRUG CLASS (MOA) ENRICHMENT ######

# Per MOA: hypergeometric test of drugs with >= 1 significant reversal drugs
# NOTE: p is descriptive only (biased towards drugs tested in more brain cells)
pert_moa <- lincs_pert_info2 %>%
  distinct(pert_id, .keep_all = TRUE) %>%
  transmute(
    pert = pert_id, drug = coalesce(pert_iname, pert_id),
    pref_name, max_phase, MOA
  )
# one row per drug x MOA class (union of classes over the drug's BRD IDs)
drug_moa <- pert_moa %>%
  filter(!is.na(MOA)) %>%
  separate_longer_delim(MOA, delim = "; ") %>%
  distinct(drug, MOA)

moa_enrichment <- function(res, min_class = 3) {
  # drug-level status over all of its brain-cell signatures
  drugs <- res %>%
    filter(cell %in% brain_cells) %>%
    inner_join(pert_moa, by = "pert") %>%
    group_by(drug) %>%
    summarise(
      approved = any(max_phase == 4, na.rm = TRUE),
      reverser = any(WTCS < 0 & WTCS_FDR < fdr_th),
      .groups = "drop"
    ) %>%
    inner_join(drug_moa, by = "drug", relationship = "one-to-many")
  # background: drugs with >= 1 brain-cell signature and >= 1 MOA class
  n_drugs_total <- n_distinct(drugs$drug)
  n_rev_total <- n_distinct(drugs$drug[drugs$reverser])
  drugs %>%
    group_by(MOA) %>%
    summarise(
      n_drugs = n(),
      n_reversers = sum(reverser),
      n_approved_reversers = sum(reverser & approved),
      reversers = paste(sort(drug[reverser]), collapse = "; "),
      .groups = "drop"
    ) %>%
    filter(n_drugs >= min_class) %>%
    mutate(
      p = phyper(n_reversers - 1, n_drugs, n_drugs_total - n_drugs,
        n_rev_total, lower.tail = FALSE
      ),
      padj = p.adjust(p, method = "BH")
    ) %>%
    arrange(p)
}
moa_primary <- moa_enrichment(lincs@result)
message(
  "MOA classes enriched for brain-cell reversers (BH < 0.1): ",
  paste(moa_primary$MOA[moa_primary$padj < 0.1], collapse = ", ")
)

###### SENSITIVITY: UNFILTERED RRA-META QUERY ######

if (!args$skip_sensitivity) {
  lincs_all <- run_lincs(all_up, all_down)
  write_rds(lincs_all, paste0(filepath, "lincs_results_all_genes_query.rds"))

  both <- inner_join(
    lincs@result %>% dplyr::select(pert, cell, type, WTCS, WTCS_FDR),
    lincs_all@result %>%
      dplyr::select(pert, cell, type,
        WTCS_all_query = WTCS, WTCS_FDR_all_query = WTCS_FDR
      ),
    by = c("pert", "cell", "type")
  )
  message(
    "Spearman WTCS, primary vs unfiltered query (all ", nrow(both),
    " signatures): ",
    round(cor(both$WTCS, both$WTCS_all_query, method = "spearman"), 3)
  )

  # brain-cell signatures that reverse with either query
  sens_brain <- both %>%
    filter(cell %in% brain_cells) %>%
    mutate(
      reverser = WTCS < 0 & WTCS_FDR < fdr_th,
      reverser_all_query = WTCS_all_query < 0 & WTCS_FDR_all_query < fdr_th
    ) %>%
    filter(reverser | reverser_all_query) %>%
    left_join(pert_moa, by = "pert") %>%
    arrange(WTCS)
  message(
    "Brain-cell reversal signatures (primary): ", sum(sens_brain$reverser),
    " | also significant with unfiltered query: ",
    sum(sens_brain$reverser & sens_brain$reverser_all_query),
    " | same sign (WTCS < 0): ",
    sum(sens_brain$reverser & sens_brain$WTCS_all_query < 0),
    " | significant only with unfiltered query: ",
    sum(!sens_brain$reverser & sens_brain$reverser_all_query)
  )
  write_csv(sens_brain, paste0(filepath, "lincs_braincells_sensitivity.csv"))

  moa_primary <- moa_primary %>%
    left_join(
      moa_enrichment(lincs_all@result) %>%
        dplyr::select(MOA,
          n_reversers_all_query = n_reversers, reversers_all_query = reversers,
          p_all_query = p, padj_all_query = padj
        ),
      by = "MOA"
    )
}
write_csv(moa_primary, paste0(filepath, "moa_class_enrichment.csv"))

###### ANNOTATE REVERSAL DRUGS ######

# annotate drugs
brain_drugs_anno <- lincs_brain %>%
  left_join(lincs_pert_info2, by = c("pert" = "pert_id"))
cat(
  "Number of unique reversion drugs in brain-relevant cells: ",
  length(unique(brain_drugs_anno$pert)), "\n",
  sep = " "
)

write_rds(
  brain_drugs_anno, paste0(filepath, "lincs_anno_braincell_results.rds")
)

###### TARGET ANALYSIS ######
# separate targets by rows to compare drug targets
brain_drug_targets <- brain_drugs_anno %>%
  dplyr::select(
    pert, pref_name, max_phase, cell, WTCS,
    WTCS_Pval, mergeTargets, Target_pathway
  ) %>%
  separate_longer_delim(mergeTargets, delim = "; ") %>%
  filter(!is.na(mergeTargets)) %>%
  add_count(mergeTargets) %>%
  # annotate targets that are prioritized SETBP1 regulatory targets
  mutate(
    SETBP1_target = ifelse(
      mergeTargets %in% setbp1_targets_all$Target, TRUE, FALSE
    ),
    SETBP1_top_target = ifelse(
      mergeTargets %in% setbp1_targets_top$Target_Gene, TRUE, FALSE
    )
  )

# filter for drugs that target any SETBP1 regulatory targets
drug_targets_setbp1 <- brain_drug_targets %>%
  filter(SETBP1_target == TRUE) %>%
  distinct()
str(drug_targets_setbp1)
print(n = 21, arrange(drug_targets_setbp1, pref_name))

cat(
  "Drugs that target SETBP1 targets: ",
  unique(drug_targets_setbp1$pref_name),
  "\n",
  sep = " "
)
cat(
  "Drug target SETBP1 targets: ",
  unique(drug_targets_setbp1$mergeTargets),
  "\n",
  sep = " "
)
write_csv(
  drug_targets_setbp1, paste0(filepath, "setbp1_drug_targets.csv")
)

# full drug annotations for setbp1-target-targeting drugs

setbp1_drugs <- brain_drugs_anno %>%
  filter(pert %in% drug_targets_setbp1$pert)


#### LATE-STAGE DRUGS ####
# Lowest ChEMBL max_phase kept as a repurposing candidate. 4 is approved; 3
# is in phase III, which keeps compounds with human safety data that are not
# marketed -- trehalose, canertinib, curcumin, alvocidib and icosapent among
# the SETBP1-target hits.
#
# The MOA enrichment still counts max_phase == 4 for its n_approved_reversers 
# column, which means approved and nothing else.
min_phase <- 3
approved_drugs <- brain_drugs_anno %>%
  # max WTCS to help with plot ordering
  group_by(pref_name) %>%
  mutate(drug_top_WTCS = min(WTCS)) %>%
  ungroup() %>%
  add_count(pert) %>%
  filter(max_phase >= min_phase)

message(
  "Late-stage drugs (max_phase >= ", min_phase, "): ",
  n_distinct(approved_drugs$pref_name), " named drugs, ",
  nrow(approved_drugs), " rows | by phase: ",
  paste(
    names(table(approved_drugs$max_phase)), table(approved_drugs$max_phase),
    sep = ":", collapse = " "
  )
)
write_csv(approved_drugs, paste0(filepath, "approved_drugs_res.csv"))


# end timer
fptm <- proc.time()
(fptm[3] / 60)

#  session info
print(sessionInfo())
