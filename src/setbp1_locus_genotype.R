suppressPackageStartupMessages({
  library(argparse)
  library(tidyverse)
})

# Summarise the SETBP1 locus pileup from setbp1_locus_genotype.sh: which
# alleles / exon dropouts separate SETBP1-KO from WT at the trusted days
# (d15, d34), and which genotype each d21 library carries at the locus.

parser <- ArgumentParser()
parser$add_argument("-d", "--dir",
  type = "character", metavar = "PATH",
  help = "Output directory of setbp1_locus_genotype.sh (pileup files)"
)
parser$add_argument("-m", "--meta",
  type = "character", metavar = "PATH",
  help = "Cardo SRA run table (doc/cardo_metadata.csv)"
)
parser$add_argument("-t", "--titles",
  type = "character", metavar = "PATH",
  help = "GEO titles (doc/cardo_geo_sample_titles.csv) mapping runs to libraries" # nolint
)
args <- parser$parse_args()
d <- args$dir

trusted_days <- c(15, 34)
min_depth <- 5 # reads per library for a site to count
min_af_gap <- 0.3 # mean KO - WT allele fraction difference for a marker site

#### Run -> library / label ####
titles <- read_csv(args$titles, show_col_types = FALSE)
runs <- read.csv(args$meta, check.names = TRUE) %>%
  transmute(
    run = Run,
    genotype = if_else(str_detect(genotype, "KO"), "KO", "WT"),
    day = as.integer(differentiation_days),
    library = sub("^s\\d+_", "", titles$title[match(Sample.Name, titles$GSM)]),
    label = paste0(genotype, "_d", day)
  )
if (anyNA(runs$library)) stop("Runs without a GEO title")

#### Variants: allele fractions per library (both runs summed) ####
var_raw <- read_tsv(file.path(d, "variants_long.tsv"),
  col_names = c("chrom", "pos", "ref", "alt", "type", "run", "gt", "ad", "dp"),
  col_types = "cicccccc-"
)
ad_num <- map(str_split(var_raw$ad, ","), ~ suppressWarnings(as.integer(.x)))
var_raw <- var_raw %>%
  mutate(
    ref_reads = map_int(ad_num, ~ if (is.na(.x[1])) 0L else .x[1]),
    alt_reads = map_int(ad_num, ~ as.integer(sum(.x[-1], na.rm = TRUE)))
  )
missing_runs <- setdiff(unique(var_raw$run), runs$run)
if (length(missing_runs) > 0) {
  stop("BAM sample names not in the run table: ", paste(missing_runs, collapse = ", ")) # nolint
}

lib_var <- var_raw %>%
  inner_join(runs, by = "run") %>%
  group_by(chrom, pos, ref, alt, type, library, label, genotype, day) %>%
  summarise(
    runs = paste(run, collapse = ";"),
    ref_reads = sum(ref_reads), alt_reads = sum(alt_reads), .groups = "drop"
  ) %>%
  mutate(
    depth = ref_reads + alt_reads,
    alt_af = if_else(depth > 0, alt_reads / depth, NA_real_)
  )

# marker sites: alleles that separate KO from WT at d15 + d34 (labels trusted
# there); either direction (KO-only edit, or WT allele lost in the KO clone)
site_stats <- lib_var %>%
  filter(day %in% trusted_days, depth >= min_depth) %>%
  group_by(chrom, pos, ref, alt, type) %>%
  summarise(
    n_ko = sum(genotype == "KO"), n_wt = sum(genotype == "WT"),
    af_ko = mean(alt_af[genotype == "KO"]), af_wt = mean(alt_af[genotype == "WT"]),
    min_ko = suppressWarnings(min(alt_af[genotype == "KO"])),
    max_ko = suppressWarnings(max(alt_af[genotype == "KO"])),
    min_wt = suppressWarnings(min(alt_af[genotype == "WT"])),
    max_wt = suppressWarnings(max(alt_af[genotype == "WT"])),
    .groups = "drop"
  ) %>%
  mutate(
    separates = n_ko >= 4 & n_wt >= 4 & abs(af_ko - af_wt) >= min_af_gap &
      (min_ko > max_wt | max_ko < min_wt),
    ko_direction = sign(af_ko - af_wt),
    midpoint = (af_ko + af_wt) / 2
  )
markers <- filter(site_stats, separates)

write_tsv(
  lib_var %>%
    left_join(site_stats %>% select(chrom, pos, ref, alt, separates),
      by = c("chrom", "pos", "ref", "alt")
    ) %>%
    mutate(separates = replace_na(separates, FALSE)) %>%
    arrange(pos, alt, day, genotype, library),
  file.path(d, "setbp1_locus_variants.tsv")
)
cat(
  "\nSETBP1 variant sites covered (>=", min_depth, "reads) at d15/d34:",
  nrow(site_stats), "| sites separating KO from WT:", nrow(markers), "\n"
)
if (nrow(markers) > 0) print(as.data.frame(markers %>% select(-separates)))

#### Exon depth (large deletions = exon dropouts) ####
samples <- readLines(file.path(d, "bam_samples.txt"))
bc <- read_tsv(file.path(d, "exon_bedcov.tsv"), col_names = FALSE, col_types = cols())
colnames(bc) <- c(
  "chrom", "start", "end", "exon", paste0("depth__", samples),
  paste0("reads__", samples)
)
mapped <- read_tsv(file.path(d, "mapped_reads.tsv"),
  col_names = c("run", "mapped"), col_types = "cd"
)
exon_depth <- bc %>%
  pivot_longer(contains("__"), names_to = c(".value", "run"), names_sep = "__") %>%
  inner_join(runs, by = "run") %>%
  left_join(mapped, by = "run") %>%
  group_by(exon, chrom, start, end, library, label, genotype, day) %>%
  summarise(
    runs = paste(run, collapse = ";"), depth = sum(depth), reads = sum(reads),
    mapped = sum(mapped), .groups = "drop"
  ) %>%
  mutate(
    exon_number = as.integer(str_remove(exon, "exon")),
    depth_per_million = depth / (end - start) / (mapped / 1e6)
  ) %>%
  arrange(exon_number, day, genotype, library)
write_tsv(exon_depth, file.path(d, "setbp1_exon_depth.tsv"))

# log2 KO/WT depth per exon and day, as labelled
exon_ratio <- exon_depth %>%
  group_by(exon_number, day, genotype) %>%
  summarise(m = mean(depth_per_million), .groups = "drop") %>%
  pivot_wider(names_from = genotype, values_from = m) %>%
  mutate(log2_ko_wt = log2((KO + 1e-3) / (WT + 1e-3))) %>%
  select(exon_number, day, log2_ko_wt) %>%
  pivot_wider(names_from = day, values_from = log2_ko_wt, names_prefix = "log2_KO_WT_d") # nolint
cat("\nPer-exon log2(KO/WT) depth as labelled:\n")
print(as.data.frame(exon_ratio), digits = 2)
# dropout exons: KO depth < 1/4 of WT at both trusted days
dropout <- exon_ratio %>%
  filter(if_all(all_of(paste0("log2_KO_WT_d", trusted_days)), ~ .x < -2)) %>%
  pull(exon_number)
cat("Exons lost in KO at d15 and d34:", if (length(dropout)) paste(dropout, collapse = ", ") else "none", "\n") # nolint

#### Per-library locus genotype ####
calls <- runs %>%
  distinct(library, label, genotype, day)

if (nrow(markers) > 0) {
  allele_calls <- lib_var %>%
    inner_join(markers %>% select(chrom, pos, ref, alt, ko_direction, midpoint),
      by = c("chrom", "pos", "ref", "alt")
    ) %>%
    filter(depth >= min_depth) %>%
    group_by(library) %>%
    summarise(
      n_marker_sites = n(),
      allele_score = mean(ko_direction * (alt_af - midpoint)), .groups = "drop"
    ) %>%
    mutate(allele_genotype = if_else(allele_score > 0, "KO", "WT"))
  calls <- left_join(calls, allele_calls, by = "library")
}
if (length(dropout) > 0) {
  exon_calls <- exon_depth %>%
    group_by(library, genotype, day) %>%
    summarise(
      dropout_ratio = log2(
        (sum(depth[exon_number %in% dropout]) + 1) /
          (sum(depth[!exon_number %in% dropout]) + 1)
      ),
      .groups = "drop"
    )
  cut <- exon_calls %>%
    filter(day %in% trusted_days) %>%
    group_by(genotype) %>%
    summarise(m = mean(dropout_ratio)) %>%
    pull(m) %>%
    mean()
  calls <- left_join(calls,
    exon_calls %>%
      transmute(library, dropout_ratio,
        exon_genotype = if_else(dropout_ratio < cut, "KO", "WT")
      ),
    by = "library"
  )
}
calls <- calls %>%
  mutate(
    locus_genotype = coalesce(
      if ("allele_genotype" %in% names(.)) allele_genotype else NA_character_,
      if ("exon_genotype" %in% names(.)) exon_genotype else NA_character_
    ),
    agrees_with_label = locus_genotype == genotype
  ) %>%
  arrange(day, genotype, library)
write_tsv(calls, file.path(d, "setbp1_locus_calls.tsv"))
cat("\nPer-library genotype at the SETBP1 locus:\n")
print(as.data.frame(calls), digits = 3)

#### Verdict ####
trusted_ok <- calls %>% filter(day %in% trusted_days)
d21 <- calls %>% filter(day == 21)
if (all(is.na(calls$locus_genotype))) {
  cat(
    "\nVERDICT: no allele or exon dropout separates KO from WT at d15/d34.",
    "Inspect setbp1_locus_variants.tsv (low depth?) and IGV at the guide site;",
    "the edit may sit outside the canonical exons or be too lowly covered.\n"
  )
} else {
  cat(
    "\nTrusted days: ", sum(trusted_ok$agrees_with_label, na.rm = TRUE), " of ",
    sum(!is.na(trusted_ok$locus_genotype)), " d15/d34 libraries match their label",
    "\nd21: ", sum(d21$agrees_with_label, na.rm = TRUE), " of ",
    sum(!is.na(d21$locus_genotype)), " libraries match their label\n",
    sep = ""
  )
  verdict <- case_when(
    all(!d21$agrees_with_label, na.rm = TRUE) ~
      "VERDICT: every d21 library carries the opposite genotype to its label - the d21 WT/KO labels are swapped.", # nolint
    all(d21$agrees_with_label, na.rm = TRUE) ~
      "VERDICT: d21 libraries carry the genotype on their labels - no swap; the d21 reversal is biological or culture-level.", # nolint
    TRUE ~ "VERDICT: mixed - some d21 libraries match their label and some do not; inspect per library." # nolint
  )
  cat(verdict, "\n")
}
