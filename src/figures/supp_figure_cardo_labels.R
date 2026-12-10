##### Supplementary figure: evidence for the Cardo (GSE180185) label correction #####
# A. Genotype: reads at the SETBP1-KO edit site in every run, with the GEO
#    labels, the locus call and the corrected labels underneath
#    (setbp1_locus_genotype.sh, cardo).
# B. Day: maturation module scores by day under the GEO-deposited and the
#    corrected labels (time_course_heterogeneity.R).
# C. Clustering: the top 2,000 variable genes (z-scored voom log2 CPM from
#    time_course_heterogeneity.R), libraries clustered, with the GEO and the
#    corrected labels underneath. The full 36-labelling audit is in
#    label_audit_labellings.csv.
# Colours mean one thing each across panels: genotype grey (WT) / red (KO,
# and the KO deletion reads), day blues, expression purple-green.

suppressPackageStartupMessages({
  library(argparse)
  library(tidyverse)
  library(cowplot)
  library(ComplexHeatmap)
  library(circlize)
})

parser <- ArgumentParser()
parser$add_argument("-l", "--locus",
  type = "character", metavar = "PATH",
  help = "Cardo locus output directory (results/time_course/setbp1_locus/cardo/)" # nolint
)
parser$add_argument("-t", "--timecourse",
  type = "character", metavar = "PATH",
  help = "Time course output directory (results/time_course/)"
)
parser$add_argument("-m", "--meta",
  type = "character", metavar = "PATH",
  help = "Cardo SRA run table (doc/cardo_metadata.csv)"
)
parser$add_argument("-c", "--correction",
  type = "character", metavar = "PATH",
  help = "doc/cardo_label_correction.csv"
)
parser$add_argument("-f", "--functions",
  type = "character", metavar = "PATH",
  help = "src/functions.R (plot_edit_site_reads, locus_plot_colors)"
)
parser$add_argument("-o", "--outdir",
  type = "character", metavar = "PATH",
  help = "Output directory (results/figures/)"
)
args <- parser$parse_args()
source(args$functions)
if (!dir.exists(args$outdir)) dir.create(args$outdir, recursive = TRUE)

genotype_colors <- c(WT = "grey35", KO = "#B2182B")

#### Labels per run and library ####
corr <- read_csv(args$correction, show_col_types = FALSE)
run_labels <- read.csv(args$meta, check.names = TRUE) %>%
  transmute(run = Run, GSM = Sample.Name) %>%
  left_join(corr, by = "GSM") %>%
  transmute(
    run,
    geo_day = as.integer(geo_differentiation_days),
    corrected_day = as.integer(differentiation_days)
  )
calls <- read_tsv(file.path(args$locus, "setbp1_locus_calls.tsv"), show_col_types = FALSE) # nolint
site_reads <- read_tsv(file.path(args$locus, "setbp1_edit_site_reads.tsv"), show_col_types = FALSE) # nolint

#### A. Edit-site reads per run ####
samples <- site_reads %>%
  distinct(run, library) %>%
  left_join(calls, by = "library") %>%
  mutate(
    across(c(geo_day, corrected_day), as.character),
    locus_line = if_else(locus_confident, locus_line, paste0(locus_line, "?"))
  )
by_call <- site_reads %>%
  left_join(select(calls, library, locus_line), by = "library") %>%
  mutate(class = if_else(class %in% c("ref", "other"), class, "deletion")) %>%
  group_by(locus_line, class) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  pivot_wider(names_from = class, values_from = n, values_fill = 0)
headline <- by_call %>%
  mutate(txt = paste0(
    locus_line, " libraries: ", deletion, " deletion / ", ref, " reference reads"
  )) %>%
  pull(txt) %>%
  paste(collapse = "; ")
n_lr <- range(calls$call_log10_lr)

p_a <- plot_edit_site_reads(
  counts = rename(site_reads, site = site_id),
  samples = samples,
  strips = c(
    "GEO genotype" = "geo_genotype", "GEO day" = "geo_day",
    "Locus (reads)" = "locus_line",
    "Corrected genotype" = "corrected_genotype",
    "Corrected day" = "corrected_day"
  ),
  colors = locus_plot_colors,
  site_labels = c(
    exon4_cut_site = "SETBP1 exon 4, KO edit site (chr18:44,952,972-44,952,992)"
  ),
  class_labels = c(
    del_CAGCG = "5-bp deletion, CAGCG (published KO edit)",
    del_CAGCA = "5-bp deletion, CAGCA"
  ),
  title = "Genotype: SETBP1 edit-site reads in each of the 36 runs (2 per library, GEO submission order)", # nolint
  subtitle = paste0(
    headline, ". Locus call per library: log10 LR ", round(n_lr[1], 1), " to ",
    round(n_lr[2], 1), " over the other genotype."
  )
)

#### B. Maturation by day: GEO vs corrected labels ####
modules <- c(
  Pluripotent = "Pluripotent", Neural_progenitor = "Neural progenitor",
  Pan_neuronal = "Pan-neuronal"
)
scores <- read_csv(file.path(args$timecourse, "marker_module_scores.csv"), show_col_types = FALSE) %>% # nolint
  filter(dataset == "cardo", module %in% names(modules), scale == "mean log2 CPM") %>% # nolint
  transmute(run, library, panel = modules[module], value = score)
panel_levels <- unname(modules)
by_day <- scores %>%
  left_join(run_labels, by = "run") %>%
  left_join(select(calls, library, genotype = locus_line), by = "library") %>%
  pivot_longer(c(geo_day, corrected_day), names_to = "labelling", values_to = "day") %>% # nolint
  mutate(
    labelling = factor(
      recode(labelling, geo_day = "GEO-deposited day", corrected_day = "Corrected day"), # nolint
      levels = c("GEO-deposited day", "Corrected day")
    ),
    panel = factor(panel, levels = intersect(panel_levels, unique(panel)))
  )
# share of each genotype's variance explained by the day label (one-way R^2):
# near 1 when each day label is one maturation state; lower when a label
# pools libraries at different states. (Spearman rho cannot tell the two
# apart here: under the GEO labels each genotype spans only two day labels.)
r2_txt <- by_day %>%
  group_by(panel, labelling, genotype) %>%
  summarise(
    r2 = summary(lm(value ~ factor(day)))$r.squared,
    days = paste(sort(unique(day)), collapse = "/"),
    .groups = "drop"
  ) %>%
  group_by(panel, labelling) %>%
  summarise(
    label = paste0(
      genotype, " (days ", days, "): R2 ", sprintf("%.2f", r2),
      collapse = "\n"
    ),
    .groups = "drop"
  )
dodge <- position_dodge(width = 0.35)
p_b <- ggplot(by_day, aes(factor(day), value, colour = genotype)) +
  stat_summary(aes(group = genotype), fun = mean, geom = "line", position = dodge) + # nolint
  geom_point(position = dodge, size = 1.6, alpha = 0.85) +
  geom_text(
    data = r2_txt, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
    hjust = -0.05, vjust = 1.2, size = 2.4, lineheight = 0.9
  ) +
  facet_grid(panel ~ labelling, scales = "free_y") +
  scale_colour_manual(values = genotype_colors, name = "Locus genotype") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.35))) +
  labs(
    x = "Differentiation day", y = "Module score (mean log2 CPM)",
    title = "Day: each corrected day is one maturation state; GEO days pool two",
    subtitle = "R2 = share of each genotype's variance explained by the day label" # nolint
  ) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

#### C. Clustering of the top 2,000 variable genes ####
top_var <- read_csv(file.path(args$timecourse, "label_audit_top_var_genes.csv"), show_col_types = FALSE) # nolint
lib_info <- calls %>%
  select(library, lib_order, lib_label, geo_genotype, geo_day, corrected_genotype, corrected_day) %>% # nolint
  filter(library %in% names(top_var)) %>%
  arrange(lib_order) %>%
  mutate(across(c(geo_day, corrected_day), as.character))
expr <- as.matrix(top_var[, lib_info$library])
z <- t(scale(t(expr)))
z <- z[is.finite(rowSums(z)), , drop = FALSE]
geno_fill <- locus_plot_colors[c("WT", "KO")]
day_fill <- locus_plot_colors[c("15", "21", "34")]
anno_c <- HeatmapAnnotation(
  "GEO genotype" = lib_info$geo_genotype,
  "GEO day" = lib_info$geo_day,
  "Corrected genotype" = lib_info$corrected_genotype,
  "Corrected day" = lib_info$corrected_day,
  col = list(
    "GEO genotype" = geno_fill, "GEO day" = day_fill,
    "Corrected genotype" = geno_fill, "Corrected day" = day_fill
  ),
  # one legend per meaning: genotype and day share their colours
  show_legend = c(TRUE, TRUE, FALSE, FALSE),
  annotation_legend_param = list(
    "GEO genotype" = list(title = "Genotype"),
    "GEO day" = list(title = "Day")
  ),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 8),
  simple_anno_size = unit(3.5, "mm")
)
ht_c <- Heatmap(z,
  name = "z_expr", # plain name: grid.grabExpr redraws by viewport name
  col = colorRamp2(c(-2, 0, 2), c("#762A83", "white", "#1B7837")),
  top_annotation = anno_c,
  show_row_names = FALSE, show_row_dend = FALSE,
  column_labels = lib_info$lib_label, column_names_gp = gpar(fontsize = 7),
  column_dend_height = unit(15, "mm"),
  column_title = paste0(
    "Clustering: top ", format(nrow(z), big.mark = ","),
    " variable genes: libraries split by corrected day, then genotype"
  ),
  column_title_gp = gpar(fontsize = 11),
  heatmap_legend_param = list(title = "z (log2 CPM)", direction = "horizontal")
)
p_c <- grid.grabExpr(draw(
  ht_c,
  heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
  merge_legends = TRUE
))

#### Assemble ####
fig <- plot_grid(
  p_a,
  plot_grid(p_b, p_c, ncol = 2, rel_widths = c(1, 1.1), labels = c("B", "C")),
  ncol = 1, rel_heights = c(1.15, 1), labels = c("A", "")
)
ggsave(paste0(args$outdir, "supp_figure_cardo_labels.pdf"), fig, width = 16, height = 15) # nolint
ggsave(paste0(args$outdir, "supp_figure_cardo_labels.png"), fig,
  width = 16, height = 15, dpi = 300, bg = "white"
)
message("Wrote supp_figure_cardo_labels.pdf/png to ", args$outdir)
