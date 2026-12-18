# Time course, heterogeneity, BrainSpan staging and composition sensitivity
# for the two in vitro SETBP1-HD datasets (Cardo: SETBP1-KO vs WT H7 at
# differentiation days 15/21/34; Shaw: patient-variant iPSC lines vs WT at the
# iPSC and NPC stages).
#
# A. Marker modules per library across stages (neuronal check, Cardo vs Shaw)
# B. Cardo label audit: the labels in use (corrected in 05) vs all 36
#    block-to-day labellings and the GEO-deposited labels (block LOO, genotype
#    pairing, exact maturation-order test)
# C. BrainSpan staging (which developmental window each library resembles)
# D. Heterogeneity between HD contrasts
# E. Composition sensitivity: how much of each HD effect is a shift along the
#    differentiation axis, and which replicated genes survive removing it
# F. Shaw NPC culture state: crest/sensory-like vs forebrain cultures, how it
#    relates to genotype, and a sensitivity refit of the per-line contrasts
#
# Run after 05 (Cardo technical replicates collapsed, labels corrected), 08
# and 10. Not yet numbered:
# it will be renumbered into run order with the rest of the pipeline.

suppressPackageStartupMessages({
  library(argparse)
  # Bioconductor packages first so dplyr/purrr/tidyr functions mask theirs
  # (S4Vectors::first/rename, IRanges::desc/slice, matrixStats::count)
  library(SummarizedExperiment)
  library(limma)
  library(edgeR)
  library(ComplexHeatmap)
  library(circlize)
  library(tidyverse)
})

parser <- ArgumentParser()
parser$add_argument("-i", "--data_dir",
  type = "character", metavar = "PATH",
  help = "Data directory with processed/, brainspan/ and the SETBP1 targets CSV"
)
parser$add_argument("-r", "--results_dir",
  type = "character", metavar = "PATH",
  help = "Results directory with dea/, consensus_signature/ and permutation_analysis/" # nolint
)
parser$add_argument("-o", "--output_dir",
  type = "character", metavar = "PATH",
  help = "Directory to write time course results"
)
parser$add_argument("-t", "--shaw_titles",
  type = "character", metavar = "PATH", default = NULL,
  help = "Shaw GEO sample titles (doc/shaw_geo_sample_titles.csv): day and biological replicate per GSM" # nolint
)
parser$add_argument("--skip_dea_check",
  action = "store_true", default = FALSE,
  help = "Warn instead of stopping if the refit disagrees with 08 (testing only)"
)
args <- parser$parse_args()

ptm <- proc.time()
set.seed(42)
datadir <- args$data_dir
resdir <- args$results_dir
outdir <- args$output_dir
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

# Shaw: iPSC = Day 0, NPC = Day 24 (GEO titles)
stage_levels <- c("d15", "d21", "d34", "iPSC (d0)", "NPC (d24)")
group_colors <- c(WT = "#4D4D4D", KO = "#D6604D", HD = "#2166AC")
window_levels <- c(
  "Early_Prenatal", "Mid_Prenatal", "Late_Prenatal", "Infancy",
  "Early_Childhood", "Childhood", "Adult"
)

###### MARKER MODULES ######

modules <- list(
  Pluripotent = c("POU5F1", "NANOG", "LIN28A", "DPPA4"),
  Neural_progenitor = c("SOX2", "PAX6", "NES", "HES5", "FABP7", "VIM"),
  Dorsal_forebrain = c("FOXG1", "EMX2", "LHX2", "OTX2"),
  # same G2M list as the module tests in 10_consensus_signature.R
  Proliferation_G2M = c(
    "MKI67", "FOXM1", "CCNB1", "PLK1", "BIRC5", "AURKB", "FAM83D", "TOP2A",
    "CDK1", "CCNA2", "BUB1", "CENPF", "KIF11", "NUSAP1", "UBE2C", "CDC20",
    "PRC1", "TPX2", "AURKA", "CENPE", "CCNB2", "KIF20A", "HMMR", "DLGAP5",
    "CDKN3"
  ),
  Pan_neuronal = c(
    "DCX", "STMN2", "TUBB3", "MAP2", "ELAVL4", "INA", "NEFM", "SYP"
  ),
  Glutamatergic = c("SLC17A6", "SLC17A7", "TBR1", "NEUROD6"),
  Glial = c("GFAP", "S100B", "OLIG2", "AQP4"),
  Mesenchymal_ECM = c("TAGLN", "CNN1", "COL1A1", "ACTA2"),
  # neural crest / sensory-neuron genes: high in one of Shaw's two NPC culture
  # states (section A2); same list as the module tests in 10
  Neural_crest_sensory = c(
    "SOX10", "FOXD3", "PRPH", "POU4F1", "ISL1", "NTRK1", "P2RX3", "PRDM12"
  )
)
panel_modules <- c(
  "Pan_neuronal", "Neural_progenitor", "Pluripotent", "Mesenchymal_ECM"
)

###### READ DATA AND REFIT THE 08 MODEL ######

# 08 contrasts used here, plus a within-dataset differentiation axis
contrast_defs <- list(
  cardo = c(
    KOvsWT_15 = "SETBP1_KO_15 - WT_15",
    KOvsWT_21 = "SETBP1_KO_21 - WT_21",
    KOvsWT_34 = "SETBP1_KO_34 - WT_34",
    KOvsWT_NPC = "(SETBP1_KO_15 + SETBP1_KO_21) / 2 - (WT_15 + WT_21) / 2",
    WT_d34vsd15 = "WT_34 - WT_15"
  ),
  shaw = c(
    VUSvsWT = "NPC_VUS2 - NPC_WT",
    PATH2vsWT = "NPC_PATH2 - NPC_WT",
    PATH3vsWT = "NPC_PATH3 - NPC_WT",
    NPC_HD = "(NPC_PATH2 + NPC_PATH3 + NPC_VUS2) / 3 - NPC_WT",
    IPSC_HD = "(IPSC_PATH2 + IPSC_PATH3 + IPSC_VUS2) / 3 - IPSC_WT",
    WT_NPCvsIPSC = "NPC_WT - IPSC_WT"
  )
)
axis_contrast <- c(cardo = "WT_d34vsd15", shaw = "WT_NPCvsIPSC")
# the replication test's contrasts in 10 (progenitor stage in both datasets)
hd_contrast <- c(cardo = "KOvsWT_NPC", shaw = "NPC_HD")

read_dataset <- function(name) {
  rse <- readRDS(file.path(datadir, "processed", paste0(name, "_prepped_rse.rds")))
  counts <- as.matrix(assay(rse, "salmon.merged.gene_counts"))
  gene_names <- setNames(as.character(rowData(rse)$gene_name), rownames(rse))
  meta <- as.data.frame(rse@metadata)[colnames(rse), ] %>%
    rownames_to_column("run") %>%
    mutate(
      dataset = name,
      sample = gsub("-", "_", sample),
      # group as deposited on GEO (05 keeps it when it corrects labels)
      geo_sample = if ("geo_sample" %in% names(.)) gsub("-", "_", geo_sample) else sample, # nolint
      library = if ("library" %in% names(.)) library else run,
      variant = as.character(genotype),
      group = case_when(
        variant == "WT" ~ "WT",
        name == "cardo" ~ "KO",
        TRUE ~ "HD"
      ),
      day = if (name == "cardo") {
        as.integer(differentiation_days)
      } else {
        if_else(as.character(cells) == "IPSC", 0L, 24L)
      },
      stage = if (name == "cardo") {
        paste0("d", day)
      } else {
        paste0(if_else(as.character(cells) == "IPSC", "iPSC", "NPC"), " (d", day, ")")
      }
    )
  if (name == "shaw" && !is.null(args$shaw_titles)) {
    titles <- read_csv(args$shaw_titles, show_col_types = FALSE) %>%
      select(Sample.Name = GSM, geo_title = title, title_day = day, biol_rep)
    meta <- meta %>% left_join(titles, by = "Sample.Name")
    if (anyNA(meta$title_day) || any(meta$title_day != meta$day)) {
      stop("--shaw_titles days do not match the Shaw run table")
    }
    meta <- select(meta, -title_day)
  }
  if (name == "cardo" && nrow(meta) != 18) {
    warning(
      "Cardo has ", nrow(meta), " samples; expected 18 libraries after 05 ",
      "collapses technical replicates (-t doc/cardo_geo_sample_titles.csv)"
    )
  }
  colnames(counts) <- meta$library
  list(name = name, counts = counts, gene_names = gene_names, meta = meta)
}

# limma-voom exactly as in 08: design ~0 + sample, filterByExpr, TMM, voom,
# eBayes(robust = FALSE). Extra contrasts do not change the HD contrasts
# (moderation uses the residual variances, not the contrasts).
fit_dataset <- function(d, contrasts, sample_labels = d$meta$sample,
                        covariates = NULL) {
  sample <- factor(sample_labels)
  des <- model.matrix(~ 0 + sample)
  colnames(des) <- levels(sample)
  # extra columns (e.g. a culture-state score) for sensitivity refits
  if (!is.null(covariates)) des <- cbind(des, as.matrix(covariates))
  dge <- DGEList(counts = d$counts, group = sample)
  keep <- filterByExpr(dge, design = des)
  dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
  v <- voom(dge, des)
  contr <- makeContrasts(contrasts = unname(contrasts), levels = des)
  colnames(contr) <- names(contrasts)
  fit <- eBayes(contrasts.fit(lmFit(v, des), contr), robust = FALSE)
  list(v = v, fit = fit)
}

contrast_table <- function(fit, gene_names) {
  se <- fit$stdev.unscaled * sqrt(fit$s2.post)
  map_dfr(colnames(fit$coefficients), function(con) {
    tibble(
      gene = rownames(fit$coefficients),
      gene_name = unname(gene_names[rownames(fit$coefficients)]),
      contrast = con,
      logFC = fit$coefficients[, con],
      se = se[, con],
      t = fit$t[, con],
      P = fit$p.value[, con],
      df = fit$df.total
    )
  })
}

datasets <- map(set_names(c("cardo", "shaw")), read_dataset)
fits <- imap(datasets, ~ fit_dataset(.x, contrast_defs[[.y]]))
stats <- imap_dfr(fits, ~ contrast_table(.x$fit, datasets[[.y]]$gene_names) %>%
  mutate(dataset = .y))

# the refit must reproduce 08's HD contrasts
dea_check <- imap_dfr(datasets, function(d, name) {
  cons <- setdiff(names(contrast_defs[[name]]), axis_contrast[[name]])
  read_csv(file.path(resdir, "dea", name, "unfiltered_degs.csv"),
    show_col_types = FALSE
  ) %>%
    filter(contrast %in% cons) %>%
    select(gene, contrast, logFC_08 = logFC) %>%
    inner_join(stats %>% filter(dataset == name), by = c("gene", "contrast")) %>%
    group_by(contrast) %>%
    summarise(
      dataset = name, n = n(), r = cor(logFC, logFC_08), .groups = "drop"
    )
})
print(dea_check)
if (any(dea_check$r < 0.999)) {
  msg <- paste(
    "Refit disagrees with 08 for:",
    paste(dea_check$contrast[dea_check$r < 0.999], collapse = ", "),
    "- rerun 08 on the current processed RSEs"
  )
  if (args$skip_dea_check) warning(msg) else stop(msg)
}
write_csv(dea_check, paste0(outdir, "refit_vs_08_check.csv"))

# library-level log-CPM on all genes (TMM on the full library) for scoring
logcpm <- map(datasets, function(d) {
  cpm(calcNormFactors(DGEList(d$counts)), log = TRUE, prior.count = 2)
})
meta_all <- map_dfr(datasets, "meta") %>%
  mutate(
    stage = factor(stage, levels = stage_levels),
    group = factor(group, levels = names(group_colors)),
    dataset_label = if_else(dataset == "cardo", "Cardo (KO vs WT)",
      "Shaw (patient variants vs WT)"
    )
  )

ids_for <- function(dataset, symbols) {
  gn <- datasets[[dataset]]$gene_names
  intersect(names(gn)[gn %in% symbols], rownames(logcpm[[dataset]]))
}

###### A. MARKER MODULES ACROSS STAGES ######
message("A. Marker modules...")

# replicated consensus genes (10), scored as mean within-dataset z
replication <- read_csv(
  file.path(resdir, "consensus_signature", "replication_all_genes.csv"),
  show_col_types = FALSE
)
rep_sets <- list(
  Replicated_up = replication$gene[replication$replicated &
    replication$shared_direction == "Up"],
  Replicated_down = replication$gene[replication$replicated &
    replication$shared_direction == "Down"]
)
# RRA-meta signature (10; the LINCS query genes), split by meta direction
rra_meta_file <- file.path(
  resdir, "consensus_signature", "RRA_meta_consensus_signature.csv"
)
if (file.exists(rra_meta_file)) {
  rra_meta <- read_csv(rra_meta_file, show_col_types = FALSE)
  rep_sets$RRA_meta_up <- rra_meta$gene[rra_meta$Direction == "Up"]
  rep_sets$RRA_meta_down <- rra_meta$gene[rra_meta$Direction == "Down"]
} else {
  message("No RRA_meta_consensus_signature.csv (rerun 10): no RRA-meta panels")
}
# panels only for non-empty sets (0 genes replicate at present)
sig_panels <- intersect(
  c("Replicated_up", "Replicated_down", "RRA_meta_up", "RRA_meta_down"),
  names(rep_sets)[lengths(rep_sets) > 0]
)
setbp1_targets <- unique(read_csv(
  file.path(datadir, "260403_setbp1_targets.csv"),
  show_col_types = FALSE
)$Target)

zscore_rows <- function(m) {
  z <- t(scale(t(m)))
  z[is.finite(rowSums(z)), , drop = FALSE]
}

module_scores <- imap_dfr(logcpm, function(lc, name) {
  marker <- imap_dfr(modules, function(genes, mod) {
    ids <- ids_for(name, genes)
    tibble(
      library = colnames(lc), module = mod, n_genes = length(ids),
      score = colMeans(lc[ids, , drop = FALSE]), scale = "mean log2 CPM"
    )
  })
  zsets <- c(rep_sets, list(
    SETBP1_targets = ids_for(name, setbp1_targets),
    SETBP1 = ids_for(name, "SETBP1")
  ))
  z <- imap_dfr(zsets, function(ids, mod) {
    ids <- intersect(ids, rownames(lc))
    zm <- zscore_rows(lc[ids, , drop = FALSE])
    tibble(
      library = colnames(lc), module = mod, n_genes = nrow(zm),
      score = colMeans(zm), scale = "mean z within dataset"
    )
  })
  bind_rows(marker, z) %>% mutate(dataset = name)
}) %>%
  left_join(meta_all, by = c("dataset", "library"))
write_csv(
  module_scores %>% select(
    dataset, library, run, stage, group, variant, module, n_genes, scale, score
  ),
  paste0(outdir, "marker_module_scores.csv")
)

group_means <- module_scores %>%
  group_by(dataset_label, stage, group, module, scale) %>%
  summarise(score = mean(score), .groups = "drop")

plot_modules <- function(mods, file, width, height) {
  dat <- module_scores %>% filter(module %in% mods) %>%
    mutate(module = factor(module, levels = mods))
  gm <- group_means %>% filter(module %in% mods) %>%
    mutate(module = factor(module, levels = mods))
  p <- ggplot(dat, aes(stage, score, colour = group)) +
    geom_line(data = gm, aes(group = group), linewidth = 0.7) +
    geom_point(aes(shape = variant),
      position = position_jitter(width = 0.12, height = 0, seed = 1),
      size = 1.8, alpha = 0.85
    ) +
    facet_grid(module ~ dataset_label,
      scales = "free", space = "free_x", switch = "y"
    ) +
    scale_colour_manual(values = group_colors) +
    scale_shape_manual(values = c(
      WT = 16, `SETBP1-KO` = 17, PATH2 = 15, PATH3 = 18, VUS2 = 8
    )) +
    labs(x = NULL, y = NULL, colour = "Genotype", shape = "Line") +
    theme_bw(base_size = 11) +
    theme(
      strip.placement = "outside", strip.background = element_blank(),
      strip.text.y.left = element_text(angle = 0, hjust = 1),
      panel.grid.minor = element_blank()
    )
  ggsave(paste0(outdir, file, ".png"), p, width = width, height = height, dpi = 300) # nolint
  ggsave(paste0(outdir, file, ".pdf"), p, width = width, height = height)
  invisible(p)
}
plot_modules(
  c(names(modules), sig_panels),
  "marker_time_course", width = 8, height = 2 + 1.3 * (length(modules) + length(sig_panels)) # nolint
)
plot_modules(
  c(panel_modules, sig_panels),
  "neuronal_score_cardo_vs_shaw", width = 7.5, height = 2 + 1.3 * (length(panel_modules) + length(sig_panels)) # nolint
)
plot_modules(
  c("SETBP1", "SETBP1_targets"), "setbp1_targets_time_course",
  width = 7.5, height = 4
)

# per-gene marker heatmap, z within dataset
marker_z <- imap(logcpm, function(lc, name) {
  ids <- ids_for(name, unlist(modules))
  z <- zscore_rows(lc[ids, , drop = FALSE])
  rownames(z) <- datasets[[name]]$gene_names[rownames(z)]
  z[!duplicated(rownames(z)), , drop = FALSE]
})
marker_genes <- unlist(modules)
marker_mat <- do.call(cbind, map(marker_z, function(z) {
  out <- matrix(NA_real_, length(marker_genes), ncol(z),
    dimnames = list(marker_genes, colnames(z))
  )
  hit <- intersect(marker_genes, rownames(z))
  out[hit, ] <- z[hit, ]
  out
}))
col_meta <- meta_all[match(colnames(marker_mat), meta_all$library), ]
col_order <- order(col_meta$dataset, col_meta$stage, col_meta$group)
ht_markers <- Heatmap(
  marker_mat[, col_order],
  name = "z (within dataset)",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  na_col = "grey85",
  cluster_rows = FALSE, cluster_columns = FALSE,
  row_split = factor(
    rep(names(modules), lengths(modules)),
    levels = names(modules)
  ),
  row_title_rot = 0, row_names_gp = gpar(fontsize = 6),
  column_split = paste(col_meta$dataset, col_meta$stage)[col_order],
  column_title_gp = gpar(fontsize = 8), show_column_names = FALSE,
  top_annotation = HeatmapAnnotation(
    Genotype = as.character(col_meta$group[col_order]),
    col = list(Genotype = group_colors)
  )
)
pdf(paste0(outdir, "marker_genes_heatmap.pdf"), width = 11, height = 10)
draw(ht_markers)
dev.off()

###### B. CARDO LABEL AUDIT ######
message("B. Cardo label audit...")
# GSE180185 is deposited day-major but the data are genotype-major, so 05
# corrects genotype and day from doc/cardo_label_correction.csv. The
# correction moves whole groups of 3 replicates (A/B/C): the 6 GEO groups are
# the same 6 triplets as the corrected groups, renamed. The audit therefore
# works on those 6 blocks and splits the evidence into four parts:
#  1. blocks: each library's nearest block centroid with the library left out
#     (LOO). This checks that the triplets are coherent units; it cannot rank
#     labellings, because every labelling here keeps the same triplets.
#  2. genotype: 5-bp deletion reads at the SETBP1 exon 4 KO edit site
#     (setbp1_locus_genotype.sh) put the KO edit in s10-s18 only. Genotype is
#     fixed from those reads here.
#  3. pairing: which KO block shares a day with which WT block. Leave-one-day-
#     out genotype fingerprint: KO-vs-WT genes from two days, sign agreement on
#     the third. Reordering both genotypes' days the same way keeps the
#     pairing, so it scores the same: this criterion cannot see time's
#     direction.
#  4. direction of time: prior marker sets (not derived from Cardo) must rise
#     (Pan_neuronal) or fall (Pluripotent) with day within each genotype.
#     Exact Jonckheere-Terpstra test over all 1,680 ways to split a genotype's
#     9 libraries into three days of 3.
# All 36 block-to-day labellings (3! orders per genotype) are refit and
# scored, with the GEO-deposited labels as a reference. 05 set the days from
# maturation order, so read part 4 as confirming the deposit-order
# prediction: the edit-site reads show the files are genotype-major
# (s1-s9 WT, s10-s18 KO), and file position within each block then predicts
# d15 < d21 < d34 before any marker is looked at.

cardo <- datasets$cardo
cardo_meta <- cardo$meta
days <- c(15, 21, 34)
geo_labels <- cardo_meta$geo_sample
cardo_stats <- stats %>% filter(dataset == "cardo")
v_cardo <- fits$cardo$v$E
lc_cardo <- logcpm$cardo[, cardo_meta$library]

kowt <- function(fit_stats, day) {
  fit_stats %>% filter(contrast == paste0("KOvsWT_", day)) %>%
    select(gene, logFC)
}
fingerprint <- function(fit_stats, train_days, thr = 2) {
  a <- kowt(fit_stats, train_days[1])
  b <- kowt(fit_stats, train_days[2])
  inner_join(a, b, by = "gene", suffix = c("_a", "_b")) %>%
    filter(
      abs(logFC_a) > thr, abs(logFC_b) > thr, sign(logFC_a) == sign(logFC_b)
    ) %>%
    transmute(gene, direction = sign(logFC_a))
}

# 1. blocks: GEO groups must be the same triplets as the groups in use
block_map <- table(in_use = cardo_meta$sample, geo = geo_labels)
if (any(rowSums(block_map > 0) != 1) || any(colSums(block_map > 0) != 1)) {
  warning("GEO groups are not a renaming of the groups in use: the block-level audit assumes they are") # nolint
}
top_var_lib <- names(sort(apply(lc_cardo, 1, var), decreasing = TRUE))[1:2000]
x_blk <- lc_cardo[top_var_lib, ]
block_loo <- map_dfr(seq_len(ncol(x_blk)), function(i) {
  others <- seq_len(ncol(x_blk))[-i]
  cent <- sapply(
    split(others, cardo_meta$sample[others]),
    function(j) rowMeans(x_blk[, j, drop = FALSE])
  )
  r <- sort(cor(x_blk[, i], cent)[1, ], decreasing = TRUE)
  tibble(
    library = cardo_meta$library[i], block = cardo_meta$sample[i],
    geo_label = geo_labels[i], nearest_block = names(r)[1],
    r_own_block = unname(r[cardo_meta$sample[i]]),
    r_best_other = unname(max(r[names(r) != cardo_meta$sample[i]]))
  )
}) %>%
  mutate(correct = nearest_block == block)
write_csv(block_loo, paste0(outdir, "label_audit_blocks.csv"))
message(
  "Label audit, blocks: ", sum(block_loo$correct), "/", nrow(block_loo),
  " libraries nearest their own triplet with themselves left out (top 2,000 ",
  "variable genes; median r own ", round(median(block_loo$r_own_block), 3),
  " vs best other ", round(median(block_loo$r_best_other), 3), ")"
)

# 4. exact Jonckheere-Terpstra: all 1,680 splits of 9 libraries into 3 x 3
splits_9 <- local({
  out <- list()
  a_sets <- combn(9, 3)
  for (i in seq_len(ncol(a_sets))) {
    rest <- setdiff(1:9, a_sets[, i])
    b_sets <- combn(rest, 3)
    for (k in seq_len(ncol(b_sets))) {
      g <- rep(3L, 9)
      g[a_sets[, i]] <- 1L
      g[b_sets[, k]] <- 2L
      out[[length(out) + 1]] <- g
    }
  }
  do.call(rbind, out)
})
jt_stat <- function(x, g) {
  sum(outer(x[g == 1], x[g == 2], "<")) +
    sum(outer(x[g == 1], x[g == 3], "<")) +
    sum(outer(x[g == 2], x[g == 3], "<"))
}
# statistic (0-27 pairs in day order) and exact one-sided p for increasing x
jt_exact <- function(x, day) {
  g <- match(day, days)
  if (length(x) != 9 || any(tabulate(g, 3) != 3)) {
    return(c(jt = NA_real_, p = NA_real_))
  }
  obs <- jt_stat(x, g)
  null <- apply(splits_9, 1, function(gg) jt_stat(x, gg))
  c(jt = obs, p = mean(null >= obs))
}
maturation <- module_scores %>%
  filter(
    dataset == "cardo", module %in% c("Pan_neuronal", "Pluripotent"),
    scale == "mean log2 CPM"
  ) %>%
  select(library, module, score) %>%
  pivot_wider(names_from = module, values_from = score)
maturation <- maturation[match(cardo_meta$library, maturation$library), ]

# every labelling refit and scored on pairing, cross-day agreement and order
score_labelling <- function(labels) {
  genotype <- if_else(str_detect(labels, "KO"), "KO", "WT")
  day <- as.integer(str_extract(labels, "\\d+$"))
  fit <- fit_dataset(cardo, contrast_defs$cardo, sample_labels = labels)
  st <- contrast_table(fit$fit, cardo$gene_names)
  lodo <- map_dfr(days, function(h) {
    fp <- fingerprint(st, setdiff(days, h))
    held <- kowt(st, h) %>% inner_join(fp, by = "gene")
    tibble(day = h, n = nrow(fp), agree = mean(sign(held$logFC) == held$direction))
  })
  wide <- st %>%
    filter(contrast %in% paste0("KOvsWT_", days)) %>%
    select(gene, contrast, logFC) %>%
    pivot_wider(names_from = contrast, values_from = logFC)
  sp <- function(a, b) cor(wide[[a]], wide[[b]], method = "spearman")
  order_tests <- map_dfr(c("WT", "KO"), function(gt) {
    in_gt <- genotype == gt
    neu <- jt_exact(maturation$Pan_neuronal[in_gt], day[in_gt])
    plu <- jt_exact(-maturation$Pluripotent[in_gt], day[in_gt])
    tibble(
      genotype = gt, jt_neuronal = neu[["jt"]], p_neuronal = neu[["p"]],
      jt_pluripotent = plu[["jt"]], p_pluripotent = plu[["p"]]
    )
  })
  ot <- function(gt, col) order_tests[[col]][order_tests$genotype == gt]
  tibble(
    lodo_agreement_mean = mean(lodo$agree),
    lodo_agreement_min = min(lodo$agree),
    lodo_agreement_d15 = lodo$agree[lodo$day == 15],
    lodo_agreement_d21 = lodo$agree[lodo$day == 21],
    lodo_agreement_d34 = lodo$agree[lodo$day == 34],
    rho_d15_d21 = sp("KOvsWT_15", "KOvsWT_21"),
    rho_d21_d34 = sp("KOvsWT_21", "KOvsWT_34"),
    rho_d15_d34 = sp("KOvsWT_15", "KOvsWT_34"),
    jt_neuronal_WT = ot("WT", "jt_neuronal"), p_neuronal_WT = ot("WT", "p_neuronal"), # nolint
    jt_neuronal_KO = ot("KO", "jt_neuronal"), p_neuronal_KO = ot("KO", "p_neuronal"), # nolint
    jt_pluripotent_WT = ot("WT", "jt_pluripotent"), p_pluripotent_WT = ot("WT", "p_pluripotent"), # nolint
    jt_pluripotent_KO = ot("KO", "jt_pluripotent"), p_pluripotent_KO = ot("KO", "p_pluripotent"), # nolint
    # share of the 4 x 27 within-genotype library pairs in day order
    maturation_order = (jt_neuronal_WT + jt_neuronal_KO + jt_pluripotent_WT +
      jt_pluripotent_KO) / 108
  )
}
day_orders <- list(
  c(15, 21, 34), c(15, 34, 21), c(21, 15, 34),
  c(21, 34, 15), c(34, 15, 21), c(34, 21, 15)
)
in_use_blocks <- list(
  WT = paste0("WT_", days), KO = paste0("SETBP1_KO_", days)
)
labellings <- expand_grid(wt = seq_along(day_orders), ko = seq_along(day_orders)) %>% # nolint
  mutate(
    labelling = paste0(
      "WT ", map_chr(wt, ~ paste(day_orders[[.x]], collapse = "-")),
      " | KO ", map_chr(ko, ~ paste(day_orders[[.x]], collapse = "-"))
    ),
    # same reordering in both genotypes keeps which KO block meets which WT
    # block, so the pairing (and the genotype fingerprint) is unchanged
    category = case_when(
      wt == 1 & ko == 1 ~ "In use",
      wt == ko ~ "Same pairing, days reordered",
      TRUE ~ "Different pairing"
    ),
    labels = map2(wt, ko, function(w, k) {
      new_day <- c(
        setNames(day_orders[[w]], in_use_blocks$WT),
        setNames(day_orders[[k]], in_use_blocks$KO)
      )[cardo_meta$sample]
      paste0(if_else(str_detect(cardo_meta$sample, "KO"), "SETBP1_KO_", "WT_"), new_day) # nolint
    })
  )
if (any(geo_labels != cardo_meta$sample)) {
  labellings <- bind_rows(labellings, tibble(
    labelling = "GEO deposited", category = "GEO deposited",
    labels = list(geo_labels)
  ))
}
# name the alternative that swaps whole GEO labels between the two groups
# whose GEO genotype the edit-site reads contradict (GEO KO d15 <-> WT d34):
# it fixes genotype and keeps 3 libraries per group
swap_labels <- case_when(
  geo_labels == "SETBP1_KO_15" ~ "WT_34",
  geo_labels == "WT_34" ~ "SETBP1_KO_15",
  TRUE ~ geo_labels
)
labellings <- labellings %>%
  mutate(alias = case_when(
    category == "In use" ~ "Corrected (in use)",
    category == "GEO deposited" ~ "GEO deposited",
    map_lgl(labels, ~ identical(.x, swap_labels)) ~ "GEO KO d15 <-> WT d34 swap",
    TRUE ~ NA_character_
  ))
message("Scoring ", nrow(labellings), " labellings (refit each)...")
labelling_scores <- labellings %>%
  mutate(scores = map(labels, score_labelling)) %>%
  select(labelling, alias, category, scores) %>%
  unnest(scores) %>%
  arrange(desc(lodo_agreement_mean), desc(maturation_order)) %>%
  mutate(
    rank_pairing = rank(-round(lodo_agreement_mean, 10), ties.method = "min"),
    rank_order = rank(-maturation_order, ties.method = "min"),
    rank_overall = row_number()
  )
print(
  labelling_scores %>%
    select(labelling, category, lodo_agreement_mean, maturation_order,
           rank_pairing, rank_order),
  n = Inf
)
write_csv(labelling_scores, paste0(outdir, "label_audit_labellings.csv"))

in_use <- labelling_scores %>% filter(category == "In use")
top_pairing <- labelling_scores %>% filter(rank_pairing == 1)
next_pairing <- labelling_scores %>%
  filter(rank_pairing > 1, category != "GEO deposited") %>%
  slice_max(lodo_agreement_mean, n = 1, with_ties = FALSE)
unique_best <- in_use$rank_pairing == 1 && in_use$rank_order == 1 &&
  sum(labelling_scores$rank_pairing == 1 & labelling_scores$rank_order == 1) == 1 # nolint
message(
  "Label audit, pairing: labels in use agreement ",
  round(in_use$lodo_agreement_mean, 3), " (", nrow(top_pairing),
  " labellings tie at the top: the same pairing with days reordered; ",
  "best other pairing ", round(next_pairing$lodo_agreement_mean, 3),
  if (any(labelling_scores$category == "GEO deposited")) {
    paste0("; GEO deposited ", round(labelling_scores$lodo_agreement_mean[labelling_scores$category == "GEO deposited"], 3)) # nolint
  },
  ")\nLabel audit, order: labels in use put ",
  round(100 * in_use$maturation_order), "% of within-genotype library pairs ",
  "in day order (exact JT p: neuronal WT ", signif(in_use$p_neuronal_WT, 2),
  ", KO ", signif(in_use$p_neuronal_KO, 2), "; pluripotent WT ",
  signif(in_use$p_pluripotent_WT, 2), ", KO ", signif(in_use$p_pluripotent_KO, 2), # nolint
  "; smallest possible 1/1680 = ", signif(1 / 1680, 2), ")",
  "\nLabels in use are the only labelling top on both pairing and order: ",
  unique_best
)

# genotype check per library: held-out fingerprint score under the labels in
# use and under the GEO-deposited labels. z within the held-out day's 6
# libraries (days as the labelling assigns them), signed by the fingerprint
# direction (> 0 = KO-like).
heldout_scores <- function(labels, st) {
  genotype <- if_else(str_detect(labels, "KO"), "KO", "WT")
  label_day <- as.integer(str_extract(labels, "\\d+$"))
  map_dfr(days, function(h) {
    fp <- fingerprint(st, setdiff(days, h))
    in_day <- label_day == h
    z <- t(scale(t(v_cardo[fp$gene, cardo_meta$library[in_day], drop = FALSE])))
    tibble(
      held_out_day = h, n_fingerprint_genes = nrow(fp),
      library = cardo_meta$library[in_day], label = genotype[in_day],
      ko_likeness = colMeans(z * fp$direction, na.rm = TRUE)
    )
  }) %>%
    mutate(
      predicted = if_else(ko_likeness > 0, "KO", "WT"),
      agrees_with_label = predicted == label
    )
}
fp_scores <- heldout_scores(cardo_meta$sample, cardo_stats) %>%
  mutate(labelling = "as_labelled")
if (any(geo_labels != cardo_meta$sample)) {
  fp_scores <- bind_rows(fp_scores, heldout_scores(
    geo_labels,
    contrast_table(
      fit_dataset(cardo, contrast_defs$cardo, sample_labels = geo_labels)$fit,
      cardo$gene_names
    )
  ) %>% mutate(labelling = "geo_deposited"))
}
fp_scores <- fp_scores %>%
  mutate(labelling = factor(labelling, levels = unique(labelling)))
write_csv(fp_scores, paste0(outdir, "label_audit_fingerprint.csv"))
heldout_summary <- fp_scores %>%
  group_by(labelling, held_out_day) %>%
  summarise(
    agree = sum(agrees_with_label), n = n(), genes = n_fingerprint_genes[1],
    .groups = "drop"
  ) %>%
  group_by(labelling) %>%
  summarise(
    text = paste0("d", held_out_day, " ", agree, "/", n, collapse = ", "),
    .groups = "drop"
  )
message(
  "Held-out libraries matching their genotype label: ",
  paste0(heldout_summary$labelling, ": ", heldout_summary$text, collapse = " | ")
)
p_fp <- ggplot(fp_scores, aes(
  factor(paste0("d", held_out_day), levels = paste0("d", days)), ko_likeness,
  colour = label
)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(
    position = position_jitter(width = 0.1, height = 0, seed = 1), size = 2.5
  ) +
  facet_wrap(~labelling) +
  scale_colour_manual(values = group_colors) +
  labs(
    x = "Held-out day (fingerprint from the other two days)",
    y = "KO-likeness (signed z, > 0 = KO-like)", colour = "Genotype label"
  ) +
  theme_bw(base_size = 11)
ggsave(paste0(outdir, "label_audit_fingerprint.png"), p_fp,
  width = 8, height = 4, dpi = 300
)

# clustering: d15+d34 fingerprint genes centred within day (removes the time
# effect, leaving genotype), and the top variable genes uncentred
fp_1534 <- fingerprint(cardo_stats, c(15, 34))
centred <- v_cardo[fp_1534$gene, , drop = FALSE]
for (h in days) {
  libs <- cardo_meta$library[cardo_meta$day == h]
  centred[, libs] <- centred[, libs] - rowMeans(centred[, libs, drop = FALSE])
}
top_var <- names(sort(apply(v_cardo, 1, var), decreasing = TRUE))[1:2000]
# voom log2 CPM of the top 2,000 variable genes, for the supp figure heatmap
# (figures/supp_figure_cardo_labels.R z-scores and clusters it)
write_csv(
  bind_cols(
    tibble(gene = top_var, gene_name = unname(cardo$gene_names[top_var])),
    as_tibble(v_cardo[top_var, cardo_meta$library])
  ),
  paste0(outdir, "label_audit_top_var_genes.csv")
)
# colours as in the supp figure: genotype grey/red, day blues, expression
# purple-green (so no colour means two things)
day_cols <- c(d15 = "#DEEBF7", d21 = "#9ECAE1", d34 = "#4292C6")
geno_cols <- c(WT = "#D9D9D9", KO = "#B2182B")
expr_cols <- function(lim) colorRamp2(c(-lim, 0, lim), c("#762A83", "white", "#1B7837")) # nolint
cardo_anno <- HeatmapAnnotation(
  Day = paste0("d", cardo_meta$day),
  Labelled = as.character(cardo_meta$group),
  GEO_day = paste0("d", str_extract(geo_labels, "\\d+$")),
  GEO_label = if_else(str_detect(geo_labels, "KO"), "KO", "WT"),
  col = list(
    Day = day_cols, Labelled = geno_cols, GEO_day = day_cols, GEO_label = geno_cols
  )
)
pdf(paste0(outdir, "label_audit_clustering.pdf"), width = 8, height = 7)
draw(Heatmap(centred,
  name = "centred\nlog2 CPM",
  col = expr_cols(3),
  top_annotation = cardo_anno, show_row_names = FALSE,
  column_title = paste0(
    "Genotype fingerprint (d15 + d34; ", nrow(fp_1534),
    " genes), centred within day"
  )
))
draw(Heatmap(t(scale(t(v_cardo[top_var, ]))),
  name = "z",
  col = expr_cols(2),
  top_annotation = cardo_anno, show_row_names = FALSE,
  column_title = "Top 2,000 variable genes"
))
dev.off()

###### C. BRAINSPAN STAGING ######
shaw <- datasets$shaw
shaw_lc <- logcpm$shaw

bs_dir <- file.path(datadir, "brainspan")
bs_files <- file.path(
  bs_dir, c("expression_matrix.csv", "rows_metadata.csv", "columns_metadata.csv")
)
has_brainspan <- all(file.exists(bs_files))
predicted_age <- NULL
bs_axis <- NULL

if (has_brainspan) {
  message("C. BrainSpan staging...")
  # loaded as in permutation_analysis/02_spatiotemporal_perm.R, without the
  # per-gene scaling; dev windows from its metadata output so they match
  expr_raw <- read_csv(bs_files[1], col_names = FALSE, show_col_types = FALSE)
  rows_meta <- read_csv(bs_files[2], show_col_types = FALSE)
  stopifnot(all(expr_raw[[1]] == rows_meta$row_num))
  bs_log <- log2(as.matrix(expr_raw[, -1]) + 1)
  rm(expr_raw)
  windows_meta <- read_csv(
    file.path(resdir, "permutation_analysis", "brainspan_metadata_dev_windows.csv"), # nolint
    show_col_types = FALSE
  ) %>%
    mutate(age_days = case_when(
      !is.na(weeks) ~ weeks * 7,
      !is.na(months) ~ 280 + months * 30.44,
      !is.na(years) ~ 280 + years * 365.25
    ))
  stopifnot(nrow(windows_meta) == ncol(bs_log))
  colnames(bs_log) <- windows_meta$column_num
  keep_rows <- !duplicated(rows_meta$ensembl_gene_id)
  bs_log <- bs_log[keep_rows, ]
  rownames(bs_log) <- rows_meta$ensembl_gene_id[keep_rows]

  # neocortical samples only (in vitro cultures are forebrain/cortical)
  cortex <- windows_meta %>%
    filter(
      str_detect(structure_name, regex("cortex", ignore_case = TRUE)),
      !str_detect(structure_name, regex("cerebell", ignore_case = TRUE)),
      dev_window %in% window_levels
    ) %>%
    mutate(dev_window = factor(dev_window, levels = window_levels))
  # keep only windows with neocortical samples (empty levels break the F-test)
  window_levels <- window_levels[window_levels %in% cortex$dev_window]
  cortex <- cortex %>% mutate(dev_window = droplevels(dev_window))
  bs_ctx <- bs_log[, as.character(cortex$column_num)]
  cat("BrainSpan neocortical samples per window:\n")
  print(table(cortex$dev_window))

  # developmentally dynamic genes expressed in cortex and in both datasets
  expressed_iv <- Reduce(intersect, map(logcpm, ~ rownames(.x)[rowMeans(.x) > 1]))
  common <- intersect(rownames(bs_ctx)[rowMeans(bs_ctx) > 1], expressed_iv)
  win_design <- model.matrix(~ cortex$dev_window)
  win_fit <- eBayes(lmFit(bs_ctx[common, ], win_design))
  win_f <- topTable(win_fit, coef = 2:ncol(win_design), number = Inf, sort.by = "F") # nolint
  dyn_genes <- head(rownames(win_f), 2000)
  message(
    "Staging on ", length(dyn_genes), " dynamic genes (of ", length(common),
    " expressed in cortex and both datasets)"
  )

  # Spearman correlation of every library with every BrainSpan sample
  iv <- do.call(cbind, map(logcpm, ~ .x[dyn_genes, ]))
  rank_cols <- function(m) apply(m, 2, rank)
  cor_bs <- cor(rank_cols(iv), rank_cols(bs_ctx[dyn_genes, ]))

  window_cor <- map_dfc(set_names(window_levels), function(w) {
    rowMeans(cor_bs[, as.character(cortex$column_num[cortex$dev_window == w]),
      drop = FALSE
    ])
  }) %>%
    mutate(library = rownames(cor_bs), .before = 1)
  write_csv(
    window_cor %>% left_join(meta_all %>% select(library, dataset, stage, group),
      by = "library"
    ),
    paste0(outdir, "brainspan_staging_correlations.csv")
  )

  # predicted age = median age of the 10 most-correlated BrainSpan samples
  predicted_age <- tibble(
    library = rownames(cor_bs),
    predicted_age_days = apply(cor_bs, 1, function(r) {
      median(cortex$age_days[order(r, decreasing = TRUE)[1:10]])
    }),
    best_window = window_levels[apply(as.matrix(window_cor[, window_levels]), 1, which.max)] # nolint
  ) %>%
    mutate(predicted_age_pcw = predicted_age_days / 7) %>%
    left_join(meta_all, by = "library")
  write_csv(
    predicted_age %>% select(
      dataset, library, stage, group, variant, predicted_age_days,
      predicted_age_pcw, best_window
    ),
    paste0(outdir, "brainspan_predicted_age.csv")
  )
  print(predicted_age %>%
    group_by(dataset, stage, group) %>%
    summarise(
      n = n(), median_pcw = median(predicted_age_pcw),
      best_window = names(which.max(table(best_window))), .groups = "drop"
    ))

  # heatmap: libraries x windows, annotated with the SETBP1-target
  # permutation z per window (02_spatiotemporal_perm.R)
  perm <- read_csv(
    file.path(resdir, "permutation_analysis", "brainspan_permutation_stats.csv"),
    show_col_types = FALSE
  )
  wc <- as.matrix(window_cor[, window_levels])
  rownames(wc) <- window_cor$library
  row_meta <- meta_all[match(rownames(wc), meta_all$library), ]
  row_order <- order(row_meta$dataset, row_meta$stage, row_meta$group)
  perm_z <- perm$z_score[match(window_levels, perm$window)]
  ht_bs <- Heatmap(wc[row_order, ],
    name = "mean\nSpearman r",
    col = colorRamp2(
      quantile(wc, c(0.02, 0.5, 0.98)), c("#F7FBFF", "#6BAED6", "#08306B")
    ),
    cluster_rows = FALSE, cluster_columns = FALSE,
    row_split = paste(row_meta$dataset, row_meta$stage)[row_order],
    row_title_rot = 0, show_row_names = FALSE,
    left_annotation = rowAnnotation(
      Genotype = as.character(row_meta$group[row_order]),
      col = list(Genotype = group_colors)
    ),
    top_annotation = HeatmapAnnotation(
      `SETBP1-target z` = anno_barplot(perm_z, height = unit(1.5, "cm"))
    ),
    column_title = "BrainSpan neocortex developmental window"
  )
  pdf(paste0(outdir, "brainspan_staging_heatmap.pdf"), width = 7, height = 8)
  draw(ht_bs)
  dev.off()

  p_age <- ggplot(predicted_age, aes(stage, predicted_age_pcw, colour = group)) +
    geom_point(aes(shape = variant),
      position = position_jitter(width = 0.12, height = 0, seed = 1), size = 2
    ) +
    stat_summary(aes(group = group), fun = median, geom = "line") +
    facet_grid(~dataset_label, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = group_colors) +
    scale_shape_manual(values = c(
      WT = 16, `SETBP1-KO` = 17, PATH2 = 15, PATH3 = 18, VUS2 = 8
    )) +
    labs(
      x = NULL, y = "Predicted BrainSpan age (post-conception weeks)",
      colour = "Genotype", shape = "Line"
    ) +
    theme_bw(base_size = 11)
  ggsave(paste0(outdir, "predicted_age_by_group.png"), p_age,
    width = 7, height = 4, dpi = 300
  )

  # both datasets on one developmental axis
  common_axis <- module_scores %>%
    filter(module %in% c(panel_modules, "Replicated_up", "Replicated_down")) %>%
    left_join(predicted_age %>% select(library, predicted_age_pcw), by = "library") # nolint
  p_axis <- ggplot(common_axis, aes(predicted_age_pcw, score, colour = group)) +
    geom_point(aes(shape = dataset_label), size = 1.8, alpha = 0.85) +
    facet_wrap(~module, scales = "free_y", ncol = 2) +
    scale_colour_manual(values = group_colors) +
    labs(
      x = "Predicted BrainSpan age (post-conception weeks)", y = NULL,
      colour = "Genotype", shape = "Dataset"
    ) +
    theme_bw(base_size = 11)
  ggsave(paste0(outdir, "marker_time_course_common_axis.png"), p_axis,
    width = 8, height = 8, dpi = 300
  )

  # external differentiation axis for E: cortex Mid - Early prenatal
  bs_axis <- tibble(
    gene = rownames(bs_ctx),
    axis = rowMeans(bs_ctx[, cortex$dev_window == "Mid_Prenatal"]) -
      rowMeans(bs_ctx[, cortex$dev_window == "Early_Prenatal"])
  )
} else {
  message("C. BrainSpan files not found in ", bs_dir, "; skipping staging")
}

###### D. HETEROGENEITY BETWEEN HD CONTRASTS ######
message("D. Contrast heterogeneity...")
hd_cons <- c(
  "KOvsWT_15", "KOvsWT_21", "KOvsWT_NPC", "KOvsWT_34", "VUSvsWT",
  "PATH2vsWT", "PATH3vsWT", "NPC_HD", "IPSC_HD"
)
lfc_wide <- stats %>%
  filter(contrast %in% hd_cons) %>%
  select(gene, contrast, logFC) %>%
  pivot_wider(names_from = contrast, values_from = logFC) %>%
  drop_na()
rho <- cor(lfc_wide[, hd_cons], method = "spearman")
write_csv(
  as_tibble(rho, rownames = "contrast"),
  paste0(outdir, "contrast_logFC_spearman.csv")
)
pdf(paste0(outdir, "contrast_logFC_spearman.pdf"), width = 6.5, height = 5.5)
draw(Heatmap(rho,
  name = "Spearman r",
  col = colorRamp2(c(-0.6, 0, 0.6), c("#2166AC", "white", "#B2182B")),
  cluster_rows = FALSE, cluster_columns = FALSE,
  cell_fun = function(j, i, x, y, w, h, fill) {
    grid.text(sprintf("%.2f", rho[i, j]), x, y, gp = gpar(fontsize = 8))
  },
  column_title = paste0("KO/HD vs WT logFC (", nrow(lfc_wide), " genes)")
))
dev.off()

rep_genes <- replication %>%
  filter(replicated) %>%
  select(gene, gene_name, shared_direction)
rep_sign <- stats %>%
  filter(contrast %in% hd_cons) %>%
  inner_join(rep_genes, by = "gene", suffix = c("", "_rep")) %>%
  mutate(agrees = sign(logFC) == if_else(shared_direction == "Up", 1, -1)) %>%
  group_by(contrast, shared_direction) %>%
  summarise(
    n = n(), frac_same_sign = mean(agrees),
    frac_same_sign_P05 = mean(agrees & P < 0.05), .groups = "drop"
  ) %>%
  mutate(contrast = factor(contrast, levels = hd_cons))
write_csv(rep_sign, paste0(outdir, "replicated_gene_sign_by_contrast.csv"))
p_sign <- ggplot(rep_sign, aes(contrast, frac_same_sign, fill = shared_direction)) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  scale_fill_manual(values = c(Up = "#B2182B", Down = "#2166AC")) +
  labs(
    x = NULL, y = "Fraction of replicated genes with the consensus sign",
    fill = "Consensus"
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(paste0(outdir, "replicated_gene_sign_by_contrast.png"), p_sign,
  width = 6.5, height = 4, dpi = 300
)

###### E. COMPOSITION SENSITIVITY ######
message("E. Composition sensitivity...")
# How much of each HD effect lies along the differentiation axis? Regress the
# HD logFC on the axis logFC across genes, remove that component, and rerun
# the replication test (10) on the residual effects. If SETBP1 loss truly
# shifts differentiation timing, this removes real biology: read survivors as
# "beyond the differentiation-state shift", not as the only true genes.

hd_stats <- imap_dfr(hd_contrast, ~ stats %>%
  filter(dataset == .y, contrast == .x))
axes <- list(
  in_dataset = imap_dfr(axis_contrast, ~ stats %>%
    filter(dataset == .y, contrast == .x) %>%
    transmute(dataset, gene, axis = logFC))
)
if (!is.null(bs_axis)) {
  axes$brainspan_mid_vs_early <- map_dfr(
    names(hd_contrast), ~ bs_axis %>% mutate(dataset = .x)
  )
}

adjust_for_axis <- function(axis_tbl) {
  joined <- hd_stats %>% inner_join(axis_tbl, by = c("dataset", "gene"))
  fits_ax <- joined %>%
    group_by(dataset) %>%
    summarise(
      model = list(lm(logFC ~ axis)), n_genes = n(), .groups = "drop"
    ) %>%
    mutate(
      intercept = map_dbl(model, ~ coef(.x)[1]),
      slope = map_dbl(model, ~ coef(.x)[2]),
      r2 = map_dbl(model, ~ summary(.x)$r.squared)
    ) %>%
    select(-model)
  adjusted <- joined %>%
    left_join(fits_ax %>% select(dataset, slope), by = "dataset") %>%
    mutate(
      logFC = logFC - slope * axis,
      t = logFC / se,
      P = 2 * pt(-abs(t), df)
    )
  list(fit = fits_ax, adjusted = adjusted)
}

# two-of-two replication rule from 10: same sign, p = max(P), BH over genes
replicate_test <- function(st) {
  st %>%
    select(dataset, gene, gene_name, logFC, P) %>%
    pivot_wider(names_from = dataset, values_from = c(logFC, P)) %>%
    drop_na(logFC_cardo, logFC_shaw) %>%
    mutate(
      direction = case_when(
        logFC_cardo > 0 & logFC_shaw > 0 ~ "Up",
        logFC_cardo < 0 & logFC_shaw < 0 ~ "Down"
      ),
      p_rep = if_else(is.na(direction), 1, pmax(P_cardo, P_shaw)),
      q_rep = p.adjust(p_rep, method = "BH")
    )
}

original <- replicate_test(hd_stats) %>%
  select(gene, gene_name, direction, p_rep, q_rep)
adjustments <- map(axes, adjust_for_axis)
axis_fit <- imap_dfr(adjustments, ~ .x$fit %>% mutate(axis = .y, .before = 1)) %>% # nolint
  mutate(contrast = hd_contrast[dataset], .after = dataset)
print(axis_fit)
write_csv(axis_fit, paste0(outdir, "composition_axis_fit.csv"))

composition <- original
for (ax in names(adjustments)) {
  composition <- composition %>%
    left_join(
      replicate_test(adjustments[[ax]]$adjusted) %>%
        select(gene, direction, q_rep) %>%
        rename_with(~ paste0(.x, "_adj_", ax), -gene),
      by = "gene"
    )
}
aligned <- axes$in_dataset %>%
  inner_join(hd_stats %>% select(dataset, gene, logFC), by = c("dataset", "gene")) %>% # nolint
  group_by(gene) %>%
  summarise(
    differentiation_aligned = n() == 2 &&
      all(abs(axis) > 1) && all(sign(axis) == sign(logFC)),
    .groups = "drop"
  )
composition <- composition %>%
  left_join(aligned, by = "gene") %>%
  mutate(
    replicated = q_rep < 0.1,
    in_published_signature = gene %in% rep_genes$gene
  ) %>%
  arrange(p_rep)
write_csv(composition, paste0(outdir, "composition_adjusted_replication.csv"))

for (ax in names(adjustments)) {
  q_adj <- composition[[paste0("q_rep_adj_", ax)]]
  d_adj <- composition[[paste0("direction_adj_", ax)]]
  survive <- composition$replicated & q_adj < 0.1 &
    d_adj == composition$direction
  message(
    "Composition (", ax, "): ", sum(composition$replicated), " replicated; ",
    sum(survive, na.rm = TRUE), " still replicate after removing the axis; ",
    sum(!composition$replicated & q_adj < 0.1, na.rm = TRUE),
    " newly replicate"
  )
}
message(
  "Replicated genes aligned with the in-dataset differentiation axis ",
  "(|axis| > 1, same sign, both datasets): ",
  sum(composition$replicated & composition$differentiation_aligned, na.rm = TRUE)
)

# HD effect vs differentiation axis, per dataset
scatter_dat <- hd_stats %>%
  inner_join(axes$in_dataset, by = c("dataset", "gene")) %>%
  mutate(
    replicated = gene %in% rep_genes$gene,
    panel = paste0(dataset, ": ", hd_contrast[dataset], " vs ",
      axis_contrast[dataset])
  )
p_comp <- ggplot(scatter_dat, aes(axis, logFC)) +
  geom_point(size = 0.3, alpha = 0.15, colour = "grey40") +
  geom_point(data = filter(scatter_dat, replicated), size = 0.8,
    colour = "#B2182B"
  ) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", linewidth = 0.6) +
  facet_wrap(~panel, scales = "free") +
  labs(
    x = "Differentiation axis logFC (WT later vs earlier stage)",
    y = "KO/HD vs WT logFC"
  ) +
  theme_bw(base_size = 11)
ggsave(paste0(outdir, "composition_axis_scatter.png"), p_comp,
  width = 9, height = 4.5, dpi = 300
)

###### F. SHAW NPC CULTURE STATE ######
message("F. Shaw NPC culture state...")
# Shaw Day 24 NPC cultures fall into two states that genotype does not
# separate: crest / sensory-like (SOX10, PRPH, POU4F1, ISL1 high, FOXG1 low)
# and forebrain (FOXG1, EOMES high). WT biological replicate 6 (GSM8174185 Day 0
# and GSM8174189 Day 24, deposited inside the PATH2 block on GEO, so most likely
# differentiated alongside PATH2) is the one crest-state WT culture. The state
# is scored per library, compared with genotype, and the per-line NPC
# contrasts are refitted four ways as a sensitivity check (the primary results
# stay unadjusted, with every sample).
module_mean <- function(lc, genes) {
  colMeans(lc[ids_for("shaw", genes), , drop = FALSE])
}
state_tbl <- shaw$meta %>%
  select(any_of(c("run", "library", "Sample.Name", "geo_title", "biol_rep",
                  "variant", "group", "stage", "cells"))) %>%
  filter(as.character(cells) == "NPC") %>%
  mutate(
    # replicate label for the plot (GEO titles via --shaw_titles, else run)
    rep_label = if ("biol_rep" %in% names(.)) paste0("rep ", biol_rep) else run,
    crest_score = module_mean(shaw_lc, modules$Neural_crest_sensory)[library],
    forebrain_score = module_mean(shaw_lc, modules$Dorsal_forebrain)[library],
    state_score = crest_score - forebrain_score
  )
# the two states are well separated: split at the largest gap in the score
ord <- sort(state_tbl$state_score)
gap_at <- which.max(diff(ord))
state_cut <- mean(ord[gap_at + 0:1])
state_tbl <- state_tbl %>%
  mutate(state = if_else(state_score > state_cut, "crest/sensory", "forebrain"))
message(
  "State split at ", round(state_cut, 2), " (gap ", round(diff(ord)[gap_at], 2),
  " vs median gap ", round(median(diff(ord)), 2), ")"
)

# PC1 of the NPC libraries (top 2,000 variable genes), oriented so that
# positive = crest/sensory
npc_lc <- shaw_lc[, state_tbl$library]
npc_lc <- npc_lc[order(apply(npc_lc, 1, var), decreasing = TRUE)[1:2000], ]
npc_pca <- prcomp(t(npc_lc - rowMeans(npc_lc)))
pc1 <- npc_pca$x[, 1]
pc1_sign <- sign(cor(pc1, state_tbl$state_score))
state_tbl$PC1 <- pc1_sign * pc1
pc1_var <- round(100 * npc_pca$sdev[1]^2 / sum(npc_pca$sdev^2), 1)
pc1_loadings <- tibble(
  gene = rownames(npc_lc),
  gene_name = unname(shaw$gene_names[rownames(npc_lc)]),
  loading = pc1_sign * npc_pca$rotation[, 1]
) %>%
  arrange(desc(loading))
write_csv(
  bind_rows(head(pc1_loadings, 50), tail(pc1_loadings, 50)),
  paste0(outdir, "shaw_npc_pc1_loadings.csv")
)
message(
  "Shaw NPC PC1: ", pc1_var, "% of variance | r with state score = ",
  round(cor(state_tbl$PC1, state_tbl$state_score), 2),
  "\n  crest side: ", paste(head(pc1_loadings$gene_name, 12), collapse = " "),
  "\n  forebrain side: ", paste(rev(tail(pc1_loadings$gene_name, 12)), collapse = " ") # nolint
)
write_csv(state_tbl, paste0(outdir, "shaw_npc_culture_state.csv"))

state_by_line <- state_tbl %>% count(variant, state) %>%
  pivot_wider(names_from = state, values_from = n, values_fill = 0)
print(state_by_line)
state_fisher <- fisher.test(table(state_tbl$group, state_tbl$state))
message(
  "Culture state vs genotype (HD vs WT), Fisher p = ",
  signif(state_fisher$p.value, 2), " (descriptive: n = ", nrow(state_tbl), ")"
)

p_state <- ggplot(state_tbl, aes(forebrain_score, crest_score, colour = variant)) +
  geom_point(aes(shape = state), size = 3) +
  geom_text(
    aes(label = rep_label),
    nudge_y = 0.25, size = 3, show.legend = FALSE
  ) +
  scale_colour_manual(values = c(
    WT = "#4D4D4D", PATH2 = "#E66101", PATH3 = "#5E3C99", VUS2 = "#1B9E77"
  )) +
  labs(
    x = "Forebrain score (mean log2 CPM: FOXG1, EMX2, LHX2, OTX2)",
    y = "Crest / sensory score (mean log2 CPM)",
    colour = "Line", shape = "State",
    title = "Shaw Day 24 NPC cultures: two culture states",
    subtitle = paste0(
      "PC1 of the NPC libraries (", pc1_var, "% of variance) tracks the same split" # nolint
    )
  ) +
  theme_bw(base_size = 11)
ggsave(paste0(outdir, "shaw_npc_culture_state.png"), p_state,
  width = 7, height = 5.5, dpi = 300
)
ggsave(paste0(outdir, "shaw_npc_culture_state.pdf"), p_state, width = 7, height = 5.5) # nolint

# sensitivity refits of the per-line NPC contrasts
line_cons <- contrast_defs$shaw[c("VUSvsWT", "PATH2vsWT", "PATH3vsWT", "NPC_HD")]
subset_dataset <- function(d, keep) {
  d$counts <- d$counts[, keep]
  d$meta <- d$meta[keep, ]
  d
}
# state as an NPC-only covariate (centred over the NPC libraries; 0 at Day 0
# so iPSC libraries still inform the residual variance)
state_cov <- setNames(rep(0, nrow(shaw$meta)), shaw$meta$library)
state_cov[state_tbl$library] <- state_tbl$state_score - mean(state_tbl$state_score)
wt6 <- shaw$meta$Sample.Name %in% c("GSM8174185", "GSM8174189")
wt6_labels <- if_else(wt6, paste0(shaw$meta$sample, "6"), shaw$meta$sample)
sens_fits <- list(
  unadjusted = fits$shaw$fit,
  state_covariate = fit_dataset(
    shaw, line_cons, covariates = cbind(state_npc = state_cov)
  )$fit,
  drop_WT_rep6 = fit_dataset(subset_dataset(shaw, !wt6), line_cons)$fit,
  WT_rep6_own_group = fit_dataset(
    shaw, c(line_cons[c("VUSvsWT", "PATH2vsWT", "PATH3vsWT")],
      PATH2vsWT6 = "NPC_PATH2 - NPC_WT6", WT6vsWT = "NPC_WT6 - NPC_WT"
    ),
    sample_labels = wt6_labels
  )$fit
)
cardo_lfc <- stats %>%
  filter(dataset == "cardo", contrast %in% c("KOvsWT_NPC", "KOvsWT_15", "KOvsWT_21")) %>% # nolint
  select(gene, contrast, logFC) %>%
  pivot_wider(names_from = contrast, values_from = logFC)
sens_summary <- imap_dfr(sens_fits, function(f, nm) {
  cons <- intersect(colnames(f$coefficients), c(names(line_cons), "PATH2vsWT6", "WT6vsWT")) # nolint
  cl <- cardo_lfc[match(rownames(f$coefficients), cardo_lfc$gene), ]
  map_dfr(cons, function(cn) {
    tibble(
      fit = nm, contrast = cn,
      n_deg_q05 = sum(p.adjust(f$p.value[, cn], "BH") < 0.05),
      rho_cardo_NPC = cor(f$coefficients[, cn], cl$KOvsWT_NPC, method = "spearman", use = "complete.obs"), # nolint
      rho_cardo_15 = cor(f$coefficients[, cn], cl$KOvsWT_15, method = "spearman", use = "complete.obs"), # nolint
      rho_cardo_21 = cor(f$coefficients[, cn], cl$KOvsWT_21, method = "spearman", use = "complete.obs") # nolint
    )
  })
})
print(sens_summary, n = Inf)
write_csv(sens_summary, paste0(outdir, "shaw_state_sensitivity.csv"))
# line-to-line correlation of the per-line contrasts, against the correlation
# expected from the shared WT group alone (limma's design)
line_pairs <- combn(c("VUSvsWT", "PATH2vsWT", "PATH3vsWT"), 2, simplify = FALSE)
line_rho <- imap_dfr(sens_fits, function(f, nm) {
  null_r <- cov2cor(f$cov.coefficients)
  map_dfr(line_pairs, ~ tibble(
    fit = nm, contrast_a = .x[1], contrast_b = .x[2],
    spearman_rho = cor(f$coefficients[, .x[1]], f$coefficients[, .x[2]], method = "spearman"), # nolint
    shared_wt_null_r = null_r[.x[1], .x[2]]
  ))
})
print(line_rho, n = Inf)
write_csv(line_rho, paste0(outdir, "shaw_state_line_rho.csv"))


#### END ####
fptm <- proc.time()
message("Runtime (min): ", round((fptm[3] - ptm[3]) / 60, 2))
print(sessionInfo())
