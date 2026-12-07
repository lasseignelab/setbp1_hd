suppressPackageStartupMessages({
  library(argparse)
  library(tidyverse)
})

# Summarise the SETBP1 locus pileup from setbp1_locus_genotype.sh without
# trusting any sample labels: find alleles that split the Cardo libraries into
# carriers and non-carriers (clone markers), call each library's genotype from
# them, then compare with the GEO labels and, if given, the corrected labels.
#
# The KO line is compound heterozygous (Cardo et al. 2023): one allele carries
# a PGK-puro cassette in exon 4 (short reads do not span it) and the other a
# 5-bp CAGCG deletion in exon 4, which is what RNA-seq reads show. In an
# isogenic H7 pair, carriers of a clone-private SETBP1 allele are the KO.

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
parser$add_argument("-l", "--label_correction",
  type = "character", metavar = "PATH", default = NULL,
  help = "Optional corrected labels (doc/cardo_label_correction.csv) to check against the locus" # nolint
)
args <- parser$parse_args()
d <- args$dir

min_depth <- 5 # reads for a library to count at a site
carrier_af <- 0.2 # alt allele fraction at or above: carrier
absent_af <- 0.05 # at or below: non-carrier
min_class <- 3 # libraries needed on each side for a clone marker
# the published KO edit as it appears in GRCh38 (ACAGCG > A deletes CAGCG)
published_edit <- tibble(chrom = "chr18", pos = 44952981L, ref = "ACAGCG", alt = "A") # nolint

#### Run -> library / labels ####
titles <- read_csv(args$titles, show_col_types = FALSE)
runs <- read.csv(args$meta, check.names = TRUE) %>%
  transmute(
    run = Run, GSM = Sample.Name,
    library = sub("^s\\d+_", "", titles$title[match(GSM, titles$GSM)]),
    geo_genotype = if_else(str_detect(genotype, "KO"), "KO", "WT"),
    geo_day = as.integer(differentiation_days)
  )
if (anyNA(runs$library)) stop("Runs without a GEO title")
if (!is.null(args$label_correction)) {
  corr <- read_csv(args$label_correction, show_col_types = FALSE)
  runs <- runs %>%
    mutate(
      corrected_genotype = if_else(
        str_detect(corr$genotype[match(GSM, corr$GSM)], "KO"), "KO", "WT"
      ),
      corrected_day = as.integer(corr$differentiation_days[match(GSM, corr$GSM)])
    )
  if (anyNA(runs$corrected_genotype)) stop("Runs without a corrected label")
}
libs <- runs %>%
  select(-run, -GSM) %>%
  distinct()
if (anyDuplicated(libs$library)) stop("Runs of one library carry different labels") # nolint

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
  inner_join(runs %>% select(run, library), by = "run") %>%
  group_by(chrom, pos, ref, alt, type, library) %>%
  summarise(
    runs = paste(run, collapse = ";"),
    ref_reads = sum(ref_reads), alt_reads = sum(alt_reads), .groups = "drop"
  ) %>%
  mutate(
    depth = ref_reads + alt_reads,
    alt_af = if_else(depth > 0, alt_reads / depth, NA_real_)
  )

# clone markers: covered libraries fall cleanly into carriers and
# non-carriers, at least min_class on each side (germline SNPs are carried by
# every library; sequencing noise is low-depth or low-fraction everywhere)
site_class <- lib_var %>%
  filter(depth >= min_depth) %>%
  group_by(chrom, pos, ref, alt, type) %>%
  summarise(
    n_covered = n(),
    n_carrier = sum(alt_af >= carrier_af),
    n_absent = sum(alt_af <= absent_af),
    carrier_af_mean = mean(alt_af[alt_af >= carrier_af]),
    .groups = "drop"
  ) %>%
  mutate(
    n_ambiguous = n_covered - n_carrier - n_absent,
    clone_marker = n_carrier >= min_class & n_absent >= min_class &
      n_ambiguous == 0,
    published_edit = paste(chrom, pos, ref, alt) %in%
      with(published_edit, paste(chrom, pos, ref, alt))
  )
markers <- filter(site_class, clone_marker)

write_tsv(
  lib_var %>%
    left_join(libs, by = "library") %>%
    left_join(
      site_class %>% select(chrom, pos, ref, alt, clone_marker, published_edit),
      by = c("chrom", "pos", "ref", "alt")
    ) %>%
    mutate(across(c(clone_marker, published_edit), ~ replace_na(.x, FALSE))) %>%
    arrange(pos, alt, library),
  file.path(d, "setbp1_locus_variants.tsv")
)
cat(
  "\nSETBP1 variant sites covered (>=", min_depth, "reads) in any library:",
  nrow(site_class), "| clone markers (carriers vs non-carriers):",
  nrow(markers), "\n"
)
if (nrow(markers) > 0) print(as.data.frame(markers), digits = 3)
cat(
  "Published KO edit (CAGCG deletion) is a clone marker:",
  any(markers$published_edit), "\n"
)

#### Per-library genotype at the locus ####
# reads pooled over marker sites; carriers of the clone-private allele = KO
calls <- libs
if (nrow(markers) > 0) {
  locus <- lib_var %>%
    semi_join(markers, by = c("chrom", "pos", "ref", "alt")) %>%
    group_by(library) %>%
    summarise(
      marker_alt_reads = sum(alt_reads), marker_depth = sum(depth),
      .groups = "drop"
    ) %>%
    mutate(
      marker_af = marker_alt_reads / marker_depth,
      locus_genotype = case_when(
        marker_depth < min_depth ~ NA_character_,
        marker_af >= carrier_af ~ "KO",
        marker_af <= absent_af ~ "WT",
        TRUE ~ "ambiguous"
      )
    )
  calls <- left_join(calls, locus, by = "library")
} else {
  calls$locus_genotype <- NA_character_
}
calls <- calls %>%
  mutate(geo_label_agrees = locus_genotype == geo_genotype)
if ("corrected_genotype" %in% names(calls)) {
  calls <- mutate(calls, corrected_label_agrees = locus_genotype == corrected_genotype) # nolint
}
calls <- arrange(calls, geo_day, geo_genotype, library)
write_tsv(calls, file.path(d, "setbp1_locus_calls.tsv"))
cat("\nPer-library genotype at the SETBP1 locus:\n")
print(as.data.frame(calls), digits = 3)

#### Exon depth (descriptive) ####
# bedcov columns follow BAM order, which is also the order of mapped_reads.tsv
mapped <- read_tsv(file.path(d, "mapped_reads.tsv"),
  col_names = c("run", "mapped"), col_types = "cd"
)
bc <- read_tsv(file.path(d, "exon_bedcov.tsv"), col_names = FALSE, col_types = cols())
colnames(bc) <- c(
  "chrom", "start", "end", "exon", paste0("depth__", mapped$run),
  paste0("reads__", mapped$run)
)
exon_depth <- bc %>%
  pivot_longer(contains("__"), names_to = c(".value", "run"), names_sep = "__") %>%
  left_join(mapped, by = "run") %>%
  inner_join(runs %>% select(run, library), by = "run") %>%
  group_by(exon, chrom, start, end, library) %>%
  summarise(
    runs = paste(run, collapse = ";"), depth = sum(depth), reads = sum(reads),
    mapped = sum(mapped), .groups = "drop"
  ) %>%
  mutate(
    exon_number = as.integer(str_remove(exon, "exon")),
    depth_per_million = depth / (end - start) / (mapped / 1e6)
  ) %>%
  left_join(calls %>% select(-any_of(c("marker_alt_reads", "marker_depth"))),
    by = "library"
  ) %>%
  arrange(exon_number, library)
write_tsv(exon_depth, file.path(d, "setbp1_exon_depth.tsv"))
if (any(calls$locus_genotype %in% c("KO", "WT"))) {
  cat("\nPer-exon log2(KO/WT) depth by locus genotype (all days pooled):\n")
  print(as.data.frame(exon_depth %>%
    filter(locus_genotype %in% c("KO", "WT")) %>%
    group_by(exon_number, locus_genotype) %>%
    summarise(m = mean(depth_per_million), .groups = "drop") %>%
    pivot_wider(names_from = locus_genotype, values_from = m) %>%
    mutate(log2_KO_WT = log2((KO + 1e-3) / (WT + 1e-3)))), digits = 2)
}

#### Verdict ####
called <- filter(calls, locus_genotype %in% c("KO", "WT"))
if (nrow(called) == 0) {
  cat(
    "\nVERDICT: no allele splits the libraries into carriers and non-carriers.",
    "Inspect setbp1_locus_variants.tsv (low depth?) and IGV at the guide site.\n"
  )
} else {
  cat("\nGEO labels vs locus genotype, by GEO day:\n")
  print(as.data.frame(called %>%
    group_by(geo_day) %>%
    summarise(
      libraries = n(), geo_label_matches = sum(geo_label_agrees),
      .groups = "drop"
    )))
  cat(
    "GEO labels: ", sum(called$geo_label_agrees), " of ", nrow(called),
    " libraries match the locus genotype\n",
    sep = ""
  )
  if ("corrected_label_agrees" %in% names(called)) {
    cat(
      "Corrected labels: ", sum(called$corrected_label_agrees), " of ",
      nrow(called), " libraries match the locus genotype\n",
      sep = ""
    )
  }
  verdict <- if ("corrected_label_agrees" %in% names(called) &&
    all(called$corrected_label_agrees)) {
    "VERDICT: the corrected labels match the SETBP1 locus in every library."
  } else if (all(called$geo_label_agrees)) {
    "VERDICT: the GEO labels match the SETBP1 locus in every library."
  } else {
    "VERDICT: labels and the SETBP1 locus disagree; see setbp1_locus_calls.tsv."
  }
  cat(verdict, "\n")
}
