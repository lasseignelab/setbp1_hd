suppressPackageStartupMessages({
  library(argparse)
  library(tidyverse)
  library(cowplot)
})

# Summarise the SETBP1 locus from setbp1_locus_genotype.sh for one dataset and
# call each library's edited line from its reads, without using any labels.
# Then compare the calls with the GEO labels (and, for Cardo, the corrected
# labels in doc/cardo_label_correction.csv).
#
# Expected alleles (doc/setbp1_edit_sites.csv):
#   Cardo: the SETBP1-KO line (Cardo et al. 2023) is described as one allele
#     with a PGK-puro cassette in exon 4 (short reads do not span it) and one
#     with a 5-bp CAGCG deletion. At the exon 4 cut site, KO reads show two
#     different 5-bp deletions (CAGCG, the published one, and CAGCA) and almost
#     no reference reads; WT reads show only the reference.
#   Shaw: PATH2 p.Glu545Ter (c.1633G>T), PATH3 p.Tyr1066Ter (c.3198C>A) and
#     VUS2 p.Thr1387Met (c.4160C>T), each in its own KOLF2 line.
#
# Evidence, in order:
#   1. Label-free scan: joint variant calls over the gene, and the sites whose
#      carriers are a clean subset of the libraries (clone markers).
#   2. Edit-site reads: each read's sequence across the site window is matched
#      to the reference or to an expected allele, so an indel counts wherever
#      the aligner placed it. Calls use a likelihood ratio per library.
#   3. Exon depth (descriptive).

parser <- ArgumentParser()
parser$add_argument("-d", "--dir",
  type = "character", metavar = "PATH",
  help = "Output directory of setbp1_locus_genotype.sh for this dataset"
)
parser$add_argument("--dataset",
  type = "character", choices = c("cardo", "shaw"),
  help = "Dataset the BAMs come from"
)
parser$add_argument("-m", "--meta",
  type = "character", metavar = "PATH",
  help = "SRA run table (doc/<dataset>_metadata.csv)"
)
parser$add_argument("-s", "--sites",
  type = "character", metavar = "PATH",
  help = "Expected alleles (doc/setbp1_edit_sites.csv)"
)
parser$add_argument("-f", "--functions",
  type = "character", metavar = "PATH",
  help = "src/functions.R (plot_edit_site_reads)"
)
parser$add_argument("-t", "--titles",
  type = "character", metavar = "PATH", default = NULL,
  help = "Cardo only: GEO titles (doc/cardo_geo_sample_titles.csv) mapping runs to libraries" # nolint
)
parser$add_argument("-l", "--label_correction",
  type = "character", metavar = "PATH", default = NULL,
  help = "Cardo only: corrected labels (doc/cardo_label_correction.csv) to check against the locus" # nolint
)
args <- parser$parse_args()
d <- args$dir
source(args$functions)

# label-free scan
min_depth <- 5 # reads for a library to count at a site
carrier_af <- 0.2 # alt allele fraction at or above: carrier
absent_af <- 0.05 # at or below: non-carrier
min_class <- 3 # libraries needed on each side for a clone marker
# edit-site calls: log10 likelihood ratio, carrier vs non-carrier
error_rate <- 0.01 # per-read alt rate in non-carriers (errors, contamination)
fallback_af <- 0.25 # carrier allele fraction if no library clearly carries
lr_call <- 2 # |log10 LR| needed to call carrier / non-carrier
min_base_q <- 20 # base quality at single-base sites
wt_label <- "WT"

#### Sample sheet: runs, libraries and labels ####
bam_runs <- read_lines(file.path(d, "bam_samples.txt"))
meta <- read.csv(args$meta, check.names = TRUE)

if (args$dataset == "cardo") {
  titles <- read_csv(args$titles, show_col_types = FALSE)
  runs <- meta %>%
    transmute(
      run = Run, GSM = Sample.Name,
      title = titles$title[match(GSM, titles$GSM)],
      library = sub("^s[0-9]+_", "", title),
      submission = as.integer(sub("^s([0-9]+)_.*", "\\1", title)),
      geo_genotype = if_else(str_detect(genotype, "KO"), "KO", "WT"),
      geo_day = as.character(as.integer(differentiation_days))
    )
  if (anyNA(runs$library)) stop("Runs without a GEO title")
  if (!is.null(args$label_correction)) {
    corr <- read_csv(args$label_correction, show_col_types = FALSE)
    i <- match(runs$GSM, corr$GSM)
    if (anyNA(i)) stop("Runs without a corrected label")
    runs <- runs %>%
      mutate(
        corrected_genotype = if_else(
          str_detect(corr$genotype[i], "KO"), "KO", "WT"
        ),
        corrected_day = as.character(as.integer(corr$differentiation_days[i]))
      )
  }
  # library order = GEO submission order (s1-s18; the second runs are s19-s36)
  runs <- runs %>%
    group_by(library) %>%
    mutate(lib_order = min(submission)) %>%
    ungroup() %>%
    mutate(lib_label = paste0("s", lib_order, " ", library)) %>%
    select(-submission, -title)
  label_sets <- c(GEO = "geo_genotype", Corrected = "corrected_genotype")
  strips <- c(
    "GEO genotype" = "geo_genotype", "GEO day" = "geo_day",
    "Locus (reads)" = "locus_line",
    "Corrected genotype" = "corrected_genotype",
    "Corrected day" = "corrected_day"
  )
} else {
  runs <- meta %>%
    transmute(
      run = Run, GSM = Sample.Name, library = Run,
      geo_genotype = genotype,
      stage = if_else(str_detect(cell_type, "neural"), "NPC", "iPSC")
    ) %>%
    filter(run %in% bam_runs) %>%
    arrange(
      factor(stage, levels = c("iPSC", "NPC")),
      factor(geo_genotype, levels = c("WT", "VUS2", "PATH2", "PATH3")),
      run
    ) %>%
    mutate(lib_order = row_number(), lib_label = run)
  label_sets <- c(GEO = "geo_genotype")
  strips <- c(
    "GEO genotype" = "geo_genotype", "Stage" = "stage",
    "Locus (reads)" = "locus_line"
  )
}
label_sets <- label_sets[label_sets %in% names(runs)]
strips <- strips[strips %in% c(names(runs), "locus_line")]

missing_runs <- setdiff(bam_runs, runs$run)
if (length(missing_runs) > 0) {
  stop("BAM sample names not in the run table: ", paste(missing_runs, collapse = ", ")) # nolint
}
runs <- filter(runs, run %in% bam_runs)
libs <- runs %>%
  select(-run, -GSM) %>%
  distinct()
if (anyDuplicated(libs$library)) stop("Runs of one library carry different labels") # nolint
cat("Dataset:", args$dataset, "|", nrow(runs), "runs,", nrow(libs), "libraries\n")

#### Expected alleles: check them against the genome and the CDS ####
sites <- read_csv(args$sites, show_col_types = FALSE, col_types = cols(.default = "c")) %>% # nolint
  filter(dataset == args$dataset) %>%
  mutate(across(c(pos, window_start, window_end), as.integer))
if (nrow(sites) == 0) stop("No ", args$dataset, " rows in ", args$sites)
windows <- read_tsv(file.path(d, "edit_site_windows.tsv"),
  col_names = c("site_id", "chrom", "start", "end", "seq"),
  col_types = "cciic"
)
sites <- sites %>%
  left_join(windows %>% select(site_id, seq), by = "site_id") %>%
  mutate(
    offset = pos - window_start,
    ref_ok = offset >= 0 & pos + nchar(ref) - 1 <= window_end &
      substr(seq, offset + 1, offset + nchar(ref)) == ref,
    # the window's sequence with this allele in place of the reference
    allele_seq = paste0(
      substr(seq, 1, offset), alt,
      substr(seq, offset + nchar(ref) + 1, nchar(seq))
    )
  )
if (anyNA(sites$seq)) stop("Sites without a window sequence: ", paste(sites$site_id[is.na(sites$seq)], collapse = ", ")) # nolint
if (!all(sites$ref_ok)) {
  stop("REF does not match the genome for: ", paste(sites$allele[!sites$ref_ok], collapse = ", ")) # nolint
}

# c. position and codon of each allele from the canonical CDS (+ strand gene)
cds <- read_tsv(file.path(d, "setbp1_cds.bed"),
  col_names = c("chrom", "start0", "end", "exon", "score", "strand"),
  col_types = "ciicc"
) %>%
  arrange(start0) %>%
  mutate(cds_before = cumsum(lag(end - start0, default = 0)))
if (any(cds$strand != "+")) stop("setbp1_cds.bed: expected a + strand gene")
c_position <- function(p) {
  seg <- which(p > cds$start0 & p <= cds$end)
  if (length(seg) != 1) return(NA_integer_)
  as.integer(cds$cds_before[seg] + p - cds$start0[seg])
}
sites <- sites %>%
  mutate(
    # first changed base (VCF indels carry one anchor base)
    changed_pos = if_else(nchar(ref) == nchar(alt), pos, pos + 1L),
    c_pos = map_int(changed_pos, c_position),
    codon = as.integer(ceiling(c_pos / 3)),
    expected_c = as.integer(str_extract(hgvs_c, "[0-9]+")),
    expected_codon = as.integer(str_extract(hgvs_p, "[0-9]+"))
  )
cat("\nExpected alleles (positions from the canonical CDS):\n")
print(as.data.frame(sites %>% select(
  site_id, allele, carrier_label, pos, ref, alt, c_pos, codon, hgvs_c, hgvs_p
)))
bad_codon <- with(sites, (!is.na(expected_c) & expected_c != c_pos) |
  (!is.na(expected_codon) & expected_codon != codon))
if (any(bad_codon)) {
  stop("CDS position disagrees with hgvs_c / hgvs_p for: ", paste(sites$allele[bad_codon], collapse = ", ")) # nolint
}

#### 1. Label-free scan: allele fractions per library (runs summed) ####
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

# trim the bases shared by REF and ALT so bcftools records and the table
# compare (e.g. CCAGCACAGC > CCAGC is CCAGCA > C)
trim_allele <- function(pos, ref, alt) {
  while (nchar(ref) > 1 && nchar(alt) > 1 &&
    substring(ref, nchar(ref)) == substring(alt, nchar(alt))) {
    ref <- substr(ref, 1, nchar(ref) - 1)
    alt <- substr(alt, 1, nchar(alt) - 1)
  }
  while (nchar(ref) > 1 && nchar(alt) > 1 &&
    substr(ref, 1, 1) == substr(alt, 1, 1)) {
    ref <- substring(ref, 2)
    alt <- substring(alt, 2)
    pos <- pos + 1L
  }
  paste(pos, ref, alt)
}
expected_keys <- with(sites, setNames(allele, paste(chrom, pmap_chr(
  list(pos, ref, alt), trim_allele
))))

# clone markers: covered libraries fall cleanly into carriers and
# non-carriers (a few ambiguous libraries allowed for low-level
# contamination); germline SNPs are carried by every library and noise is
# low-depth or low-fraction everywhere
first_label <- label_sets[[1]]
site_class <- lib_var %>%
  filter(depth >= min_depth) %>%
  left_join(libs %>% select(library, label = all_of(first_label)), by = "library") %>% # nolint
  group_by(chrom, pos, ref, alt, type) %>%
  summarise(
    n_covered = n(),
    n_carrier = sum(alt_af >= carrier_af),
    n_absent = sum(alt_af <= absent_af),
    carrier_af_mean = mean(alt_af[alt_af >= carrier_af]),
    carriers_by_label = paste(
      names(table(label[alt_af >= carrier_af])),
      table(label[alt_af >= carrier_af]),
      sep = " x", collapse = ", "
    ),
    .groups = "drop"
  ) %>%
  mutate(
    n_ambiguous = n_covered - n_carrier - n_absent,
    clone_marker = n_carrier >= min_class & n_absent >= min_class &
      n_ambiguous <= pmax(1, floor(0.1 * n_covered)),
    expected_allele = unname(expected_keys[paste(chrom, pmap_chr(
      list(pos, ref, alt), trim_allele
    ))])
  )
markers <- filter(site_class, clone_marker)

write_tsv(
  lib_var %>%
    left_join(libs, by = "library") %>%
    left_join(
      site_class %>% select(chrom, pos, ref, alt, clone_marker, expected_allele),
      by = c("chrom", "pos", "ref", "alt")
    ) %>%
    mutate(clone_marker = replace_na(clone_marker, FALSE)) %>%
    arrange(pos, alt, lib_order),
  file.path(d, "setbp1_locus_variants.tsv")
)
write_tsv(arrange(site_class, desc(clone_marker), pos), file.path(d, "setbp1_locus_markers.tsv")) # nolint
cat(
  "\nLabel-free scan: SETBP1 variant sites covered (>=", min_depth,
  "reads) in any library:", nrow(site_class),
  "| clone markers (carriers vs non-carriers):", nrow(markers), "\n"
)
if (nrow(markers) > 0) {
  print(as.data.frame(markers %>% select(
    pos, ref, alt, n_covered, n_carrier, n_absent, n_ambiguous,
    carrier_af_mean, carriers_by_label, expected_allele
  )), digits = 3)
}
found <- sites$allele %in% markers$expected_allele
cat(
  "Expected alleles found as clone markers:",
  if (any(found)) paste(sites$allele[found], collapse = ", ") else "none",
  if (any(!found)) paste0("| not found: ", paste(sites$allele[!found], collapse = ", ")) else "", # nolint
  "\n"
)

#### 2. Edit-site reads ####
# columns written by the shell script (samtools view fields 1-6, 10, 11)
reads <- read_tsv(file.path(d, "edit_site_reads.tsv"),
  col_names = c("run", "qname", "flag", "chrom", "pos", "mapq", "cigar", "seq", "qual"), # nolint
  col_types = "cciciiccc", quote = "", na = character()
) %>%
  distinct(run, qname, flag, pos, cigar, .keep_all = TRUE)

# query positions aligned to the window's first and last base, or NA when the
# read does not cover them with aligned bases or splices (N) inside the window
window_span <- function(pos, cigar, ws, we) {
  len <- as.integer(regmatches(cigar, gregexpr("[0-9]+", cigar))[[1]])
  op <- regmatches(cigar, gregexpr("[MIDNSHP=X]", cigar))[[1]]
  r <- pos
  q <- 1L
  qs <- NA_integer_
  qe <- NA_integer_
  for (i in seq_along(op)) {
    if (op[i] %in% c("M", "=", "X")) {
      if (ws >= r && ws < r + len[i]) qs <- q + ws - r
      if (we >= r && we < r + len[i]) qe <- q + we - r
      r <- r + len[i]
      q <- q + len[i]
    } else if (op[i] %in% c("I", "S")) {
      q <- q + len[i]
    } else if (op[i] == "D") {
      r <- r + len[i]
    } else if (op[i] == "N") {
      if (r <= we && r + len[i] - 1 >= ws) return(c(NA_integer_, NA_integer_))
      r <- r + len[i]
    }
  }
  if (is.na(qs) || is.na(qe) || qe < qs) c(NA_integer_, NA_integer_) else c(qs, qe)
}
ref_span <- function(cigar) {
  m <- regmatches(cigar, gregexpr("[0-9]+[MDN=X]", cigar))[[1]]
  sum(as.integer(sub("[MDN=X]$", "", m)))
}

site_windows <- sites %>%
  distinct(site_id, chrom, window_start, window_end, window_seq = seq)
reads <- reads %>% mutate(read_end = pos + map_int(cigar, ref_span) - 1L)
# reads covering each window from end to end (on the reference)
read_site <- pmap_dfr(site_windows, function(site_id, chrom, window_start,
                                             window_end, window_seq) {
  reads[reads$chrom == chrom & reads$pos <= window_start &
    reads$read_end >= window_end, ] %>%
    mutate(
      site_id = site_id, window_start = window_start,
      window_end = window_end, window_seq = window_seq
    )
})
span <- pmap(
  list(read_site$pos, read_site$cigar, read_site$window_start, read_site$window_end), # nolint
  window_span
)
read_site <- read_site %>%
  mutate(
    qs = map_int(span, 1), qe = map_int(span, 2),
    haplotype = if_else(is.na(qs), NA_character_, substr(seq, qs, qe)),
    base_q = if_else(
      !is.na(qs) & qs == qe,
      map_int(substr(qual, qs, qs), ~ utf8ToInt(.x)[1] - 33L), NA_integer_
    )
  ) %>%
  filter(!is.na(haplotype), is.na(base_q) | base_q >= min_base_q)

allele_seqs <- sites %>% select(site_id, allele, allele_seq)
read_site <- read_site %>%
  left_join(allele_seqs, by = c("site_id", "haplotype" = "allele_seq")) %>%
  mutate(class = case_when(
    haplotype == window_seq ~ "ref",
    !is.na(allele) ~ allele,
    TRUE ~ "other"
  )) %>%
  # mates of one fragment count once; mates that disagree count as other
  group_by(run, site_id, qname) %>%
  summarise(
    class = if (n_distinct(class) == 1) first(class) else "other",
    .groups = "drop"
  )

classes <- sites %>%
  distinct(site_id, allele) %>%
  group_by(site_id) %>%
  summarise(class = list(c("ref", allele, "other")), .groups = "drop") %>%
  unnest(class)
site_reads <- crossing(select(runs, run, library), classes) %>%
  left_join(count(read_site, run, site_id, class, name = "n"),
    by = c("run", "site_id", "class")
  ) %>%
  mutate(n = replace_na(n, 0L)) %>%
  arrange(match(library, libs$library[order(libs$lib_order)]), run, site_id)
write_tsv(site_reads, file.path(d, "setbp1_edit_site_reads.tsv"))

#### Calls per library: likelihood ratio, carrier vs non-carrier ####
lib_site <- site_reads %>%
  group_by(library, site_id) %>%
  summarise(
    ref = sum(n[class == "ref"]),
    alt = sum(n[!class %in% c("ref", "other")]),
    other = sum(n[class == "other"]),
    .groups = "drop"
  ) %>%
  mutate(informative = ref + alt)

# carrier allele fraction per site, from the libraries that clearly carry it
# (bounded, so no single read decides a call)
site_af <- lib_site %>%
  filter(alt >= 2, alt / pmax(informative, 1) >= carrier_af) %>%
  group_by(site_id) %>%
  summarise(carrier_frac = sum(alt) / sum(informative), .groups = "drop")
site_af <- distinct(sites, site_id) %>%
  left_join(site_af, by = "site_id") %>%
  mutate(carrier_frac = pmin(pmax(replace_na(carrier_frac, fallback_af), 0.1), 0.9)) # nolint
cat("\nCarrier allele fraction per site (from clear carriers, bounded 0.1-0.9):\n") # nolint
print(as.data.frame(site_af), digits = 3)

carrier_of <- distinct(sites, site_id, carrier_label)
lib_site <- lib_site %>%
  left_join(site_af, by = "site_id") %>%
  left_join(carrier_of, by = "site_id") %>%
  mutate(
    log10_lr = (dbinom(alt, informative, carrier_frac, log = TRUE) -
      dbinom(alt, informative, error_rate, log = TRUE)) / log(10),
    site_call = case_when(
      log10_lr >= lr_call ~ "carrier",
      log10_lr <= -lr_call ~ "non-carrier",
      TRUE ~ "uncertain"
    )
  )

# which line is each library from? Every line is a hypothesis (plus WT, which
# carries none of the alleles): its sites are expected at the carrier allele
# fraction and every other site at the error rate. The call is the most likely
# line; call_log10_lr is its margin over the runner-up (confident at >= 2).
lines <- c(wt_label, unique(sites$carrier_label))
line_loglik <- map_dfr(lines, function(h) {
  lib_site %>%
    mutate(p = if_else(carrier_label == h, carrier_frac, error_rate)) %>%
    group_by(library) %>%
    summarise(
      line = h, loglik = sum(dbinom(alt, informative, p, log = TRUE)),
      .groups = "drop"
    )
})
locus <- line_loglik %>%
  group_by(library) %>%
  arrange(desc(loglik), .by_group = TRUE) %>%
  summarise(
    call_log10_lr = (loglik[1] - loglik[2]) / log(10),
    locus_line = if (call_log10_lr > 0) line[1] else "uncertain",
    runner_up = line[2],
    .groups = "drop"
  ) %>%
  mutate(locus_confident = call_log10_lr >= lr_call)

calls <- libs %>%
  left_join(locus, by = "library") %>%
  left_join(
    lib_site %>%
      select(library, site_id, ref, alt, other, log10_lr, site_call) %>%
      pivot_wider(
        names_from = site_id, values_from = c(ref, alt, other, log10_lr, site_call), # nolint
        names_glue = "{site_id}_{.value}"
      ),
    by = "library"
  )
for (ls in names(label_sets)) {
  calls[[paste0(tolower(ls), "_label_agrees")]] <- if_else(
    calls$locus_line == "uncertain", NA,
    calls$locus_line == calls[[label_sets[[ls]]]]
  )
}
calls <- arrange(calls, lib_order)
write_tsv(calls, file.path(d, "setbp1_locus_calls.tsv"))

cat("\nEdit-site reads per library (runs summed; MAPQ >= 20, no duplicates):\n")
print(as.data.frame(lib_site %>%
  left_join(libs %>% select(library, lib_order, all_of(unname(label_sets))), by = "library") %>% # nolint
  left_join(locus, by = "library") %>%
  arrange(site_id, lib_order) %>%
  select(
    library, site_id, ref, alt, other, log10_lr, site_call,
    all_of(unname(label_sets)), locus_line, call_log10_lr
  )), digits = 3)

# reads pooled by locus call: the headline numbers for the evidence figure
cat("\nReads by locus line (all libraries pooled):\n")
print(as.data.frame(site_reads %>%
  left_join(locus, by = "library") %>%
  group_by(site_id, locus_line, class) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  pivot_wider(names_from = class, values_from = n, values_fill = 0)))

#### Plot: per-run read evidence with label strips ####
# "?" marks a most-likely line whose margin over the runner-up is < lr_call
plot_samples <- runs %>%
  left_join(locus, by = "library") %>%
  mutate(locus_line = if_else(
    locus_confident | locus_line == "uncertain", locus_line,
    paste0(locus_line, "?")
  ))
site_labels <- sites %>%
  group_by(site_id) %>%
  summarise(
    lab = paste0(
      first(site_id), "\n",
      if (all(is.na(hgvs_p))) {
        paste0(first(chrom), ":", min(window_start), "-", max(window_end))
      } else {
        paste(na.omit(c(first(hgvs_c), first(hgvs_p))), collapse = " ")
      }
    ),
    .groups = "drop"
  ) %>%
  deframe()
n_confident <- sum(calls$locus_confident)
p_reads <- plot_edit_site_reads(
  counts = site_reads %>% rename(site = site_id),
  samples = plot_samples,
  strips = strips,
  colors = locus_plot_colors,
  site_labels = site_labels,
  title = paste0(
    str_to_title(args$dataset), ": SETBP1 edit-site reads per run"
  ),
  subtitle = paste0(
    "Reads spanning each site (MAPQ >= 20, duplicates removed), by sequence; ",
    "number above each bar = reads.\nLocus = most likely line per library ",
    "from all sites; ", n_confident, " of ", nrow(calls),
    " with log10 LR >= ", lr_call, " over the next line (\"?\" = below)."
  )
)
n_runs <- nrow(runs)
plot_w <- min(18, 4 + 0.3 * n_runs)
plot_h <- 3 + 1.9 * n_distinct(sites$site_id) + 0.3 * length(strips)
ggsave(file.path(d, "setbp1_edit_site_reads.pdf"), p_reads, width = plot_w, height = plot_h) # nolint
ggsave(file.path(d, "setbp1_edit_site_reads.png"), p_reads,
  width = plot_w, height = plot_h, dpi = 300, bg = "white"
)

#### 3. Exon depth (descriptive) ####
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
  left_join(calls %>% select(library, lib_order, locus_line, all_of(unname(label_sets))), # nolint
    by = "library"
  ) %>%
  arrange(exon_number, lib_order)
write_tsv(exon_depth, file.path(d, "setbp1_exon_depth.tsv"))
lines_called <- setdiff(unique(calls$locus_line), c(wt_label, "uncertain"))
if (wt_label %in% calls$locus_line && length(lines_called) > 0) {
  cat("\nPer-exon log2(line / WT) depth by locus line (all libraries pooled):\n")
  print(as.data.frame(exon_depth %>%
    filter(locus_line %in% c(wt_label, lines_called)) %>%
    group_by(exon_number, locus_line) %>%
    summarise(m = mean(depth_per_million), .groups = "drop") %>%
    pivot_wider(names_from = locus_line, values_from = m) %>%
    mutate(across(all_of(lines_called),
      ~ log2((.x + 1e-3) / (.data[[wt_label]] + 1e-3)),
      .names = "log2_{.col}_vs_WT"
    ))), digits = 2)
}

#### Verdict ####
cat("\n")
for (ls in names(label_sets)) {
  agree <- calls[[paste0(tolower(ls), "_label_agrees")]]
  called <- !is.na(agree)
  conf <- called & calls$locus_confident
  cat(
    ls, " labels: ", sum(agree[conf]), " of ", sum(conf),
    " confident locus calls match",
    if (sum(called & !conf) > 0) {
      paste0(
        "; of ", sum(called & !conf), " low-depth libraries, ",
        sum(agree[called & !conf]), " match their most likely line"
      )
    } else {
      ""
    },
    if (sum(!called) > 0) paste0("; ", sum(!called), " without reads") else "",
    "\n",
    sep = ""
  )
  mism <- calls[conf & !agree, ]
  if (nrow(mism) > 0) {
    cat("Confident calls that disagree with the", ls, "labels:\n")
    print(as.data.frame(mism %>% select(
      lib_label, all_of(unname(label_sets)), locus_line, call_log10_lr, runner_up
    )), digits = 3)
  }
}
weak <- filter(calls, !locus_confident)
if (nrow(weak) > 0) {
  cat(
    "Libraries whose most likely line leads the runner-up by log10 LR <",
    lr_call, "(low depth; see setbp1_locus_calls.tsv):\n"
  )
  print(as.data.frame(weak %>% select(
    lib_label, all_of(unname(label_sets)), locus_line, call_log10_lr,
    runner_up, ends_with("_alt"), ends_with("_ref")
  )), digits = 3)
}
# verdict on the confident calls of the last label set (Cardo: corrected)
last_set <- names(label_sets)[length(label_sets)]
last_agree <- calls[[paste0(tolower(last_set), "_label_agrees")]][calls$locus_confident] # nolint
verdict <- if (length(last_agree) > 0 && all(last_agree)) {
  paste0(
    "VERDICT: the ", tolower(last_set), " labels match the SETBP1 locus in ",
    "every confident call (", length(last_agree), " of ", nrow(calls),
    " libraries",
    if (length(last_agree) < nrow(calls)) {
      "; the rest are too shallow at the edit sites to call"
    } else {
      ""
    },
    ")."
  )
} else {
  paste0(
    "VERDICT: ", tolower(last_set), " labels and the SETBP1 locus disagree; ",
    "see setbp1_locus_calls.tsv."
  )
}
cat(verdict, "\n")
