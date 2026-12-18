suppressPackageStartupMessages({
  library(argparse)
  library(tidyverse)
})

# create parser object
parser <- ArgumentParser()

# specify desired options
parser$add_argument("-f", "--functions",
  type = "character",
  metavar = "PATH",
  default = NULL,
  help = "Path to functions file to source custom functions" # nolint
)
parser$add_argument("-c", "--counts",
  type = "character",
  metavar = "PATH",
  help = "Counts summarized experiment file (rds format) from nf-core outputs"
)
parser$add_argument("-m", "--meta",
  type = "character",
  metavar = "PATH",
  help = "Metadata for dataset used in --counts"
)
parser$add_argument("-n", "--name",
  type = "character",
  metavar = "NAME",
  help = "Dataset name for labeling purposes" # nolint
)
parser$add_argument("-o", "--output_dir",
  type = "character",
  metavar = "PATH",
  help = "Path to the directory to create and write EDA results"
)
parser$add_argument("-t", "--tech_reps",
  type = "character",
  metavar = "PATH",
  default = NULL,
  help = "Optional CSV (GSM, title) mapping runs to libraries; runs from the same library are summed" # nolint
)
parser$add_argument("-l", "--label_correction",
  type = "character",
  metavar = "PATH",
  default = NULL,
  help = "Optional CSV (GSM, geo_*, genotype, differentiation_days, cell_type, source_name) correcting deposited sample labels" # nolint
)
# get command line options, if help option encountered print help and exit
args <- parser$parse_args()

# source functions file if supplied
if (!is.null(args$functions)) source(args$functions)

# start timer
ptm <- proc.time()

#### Set variables for dataset ####
print(paste0("Reading in RSE from: ", args$rse))

rse <- readRDS(args$counts)
meta <- read.csv(args$meta, row.names = 1, stringsAsFactors = TRUE)
name <- args$name
filepath <- paste0(args$output_dir)
if (!dir.exists(filepath)) dir.create(filepath, recursive = TRUE)

#### Correct deposited labels ####
# GSE180185 (Cardo et al.) lists its 18 libraries day-major (s1-3 WT d15,
# s4-6 KO d15, s7-9 WT d21, ...) but the data follow a genotype-major order
# (s1-9 WT d15/d21/d34, s10-18 SETBP1-KO d15/d21/d34):
#   - genotype: reads with a 5-bp deletion at the SETBP1 exon 4 KO edit site
#     (the published CAGCG deletion, plus a second CAGCA deletion at the same
#     cut site) are found in every s10-18 library and in none of s1-9
#     (setbp1_locus_genotype.sh; per-run read counts in the correction table);
#   - day: within each genotype block, maturation markers rise s1-3 < s4-6 <
#     s7-9 (time_course_heterogeneity.R label audit).
# The correction table gives the corrected genotype/day (and the day-dependent
# cell_type/source_name) per GSM; deposited values are kept as geo_* columns.
if (!is.null(args$label_correction)) {
  corr <- read_csv(args$label_correction, show_col_types = FALSE)
  i <- match(meta$Sample.Name, corr$GSM)
  if (anyNA(i)) stop("Runs without a row in --label_correction")
  deposited_ok <- as.character(meta$genotype) == corr$geo_genotype[i] &
    as.character(meta$differentiation_days) ==
      as.character(corr$geo_differentiation_days[i])
  if (!all(deposited_ok)) {
    stop("--label_correction geo_* columns do not match the run table")
  }
  meta$geo_genotype <- as.character(meta$genotype)
  meta$geo_differentiation_days <- as.character(meta$differentiation_days)
  meta$genotype <- corr$genotype[i]
  meta$differentiation_days <- as.character(corr$differentiation_days[i])
  meta$cell_type <- corr$cell_type[i]
  meta$source_name <- corr$source_name[i]
  n_changed <- sum(
    meta$genotype != meta$geo_genotype |
      meta$differentiation_days != meta$geo_differentiation_days
  )
  cat("Corrected deposited labels for", n_changed, "of", nrow(meta), "runs\n")
}

#### Metadata ####
# dataset-specific adjustments for easier downstream analyses
if (name == "cardo") {
  meta_filt <- meta %>%
    select(
      !starts_with("DATASTORE") | c(
        Bytes, Consent, ReleaseDate, create_date
      )
    ) %>%
    mutate(
      # rm whitespace
      across(everything(), ~ str_replace_all(., "\\s+", "_")),
      cells = ifelse(cell_type == "hESC-derived_neurons", "Neuron", "NPC"),
      sample_type = paste0(cells, "_", genotype),
      sample = paste0(genotype, "_", differentiation_days),
      # group as deposited on GEO (differs from sample if labels corrected)
      geo_sample = if ("geo_genotype" %in% names(.)) {
        paste0(geo_genotype, "_", geo_differentiation_days)
      } else {
        sample
      },
      # broad identifier of SETBP1-KOs vs control
      condition = ifelse(
        grepl("WT", sample, ignore.case = TRUE), "Control", "SETBP1-HD"
      )
    ) %>%
    rownames_to_column() %>%
    group_by(sample) %>%
    mutate(rep = seq_along(sample)) %>%
    column_to_rownames()

  print(meta_filt)
}

if (name == "shaw") {
  meta_filt <- meta %>%
    select(
      !starts_with("DATASTORE") | c(
        Bytes, Collection_Date, Consent, ReleaseDate, create_date
      )
    ) %>%
    filter(rownames(.) %in% colnames(rse)) %>%
    mutate(
      # rm whitespace
      across(everything(), ~ str_replace_all(., "\\s+", "_")),
      cells = ifelse(cell_type == "neural_progenitor_cells", "NPC", "IPSC"),
      sample = paste0(cells, "_", genotype),
      ACMG = ifelse(
        genotype == "WT", "WT", ifelse(
          genotype == "VUS2", "VUS", "PATH"
        )
      ),
      # broad identifier of SETBP1-KOs vs control
      condition = ifelse(
        grepl("WT", sample, ignore.case = TRUE), "Control", "SETBP1-HD"
      )
    ) %>%
    rownames_to_column() %>%
    group_by(sample) %>%
    mutate(rep = seq_along(sample)) %>%
    column_to_rownames()

  print(meta_filt)
}

if (name == "tanaka") {
  meta_filt <- meta %>%
    select(
      !starts_with("DATASTORE") | c(
        Bytes, Collection_Date, Consent, ReleaseDate, create_date
      )
    ) %>%
    mutate(
      # rm whitespace
      across(everything(), ~ str_replace_all(., "\\s+", "_")),
      # rm prefix from samples
      sample = str_replace(`Sample.Name`, "^RNA-seq,_LSK,_", ""),
      rep = as.integer(str_extract(sample, "[0-9]+$")),
      source_name = ifelse(
        grepl("^RNA-seq,_LSK,_", `Sample.Name`), "LSK", "LS"
      ),
      # split sample names and rep numbers
      sample = str_replace(sample, "-", ""),
      sample_name = str_extract(sample, ".*(?=_[0-9]+$|[0-9]+$)"),
      sample_type = ifelse(
        sample_name == "KO", "Setbp1_KO",
        ifelse(sample_name == "control", "Control", sample_name)
      ),
      cells = "HSC",
      # broad identifier of SETBP1-KOs vs control
      condition = ifelse(
        grepl("control", sample, ignore.case = TRUE), "Control", "SETBP1-HD"
      )
    )

  print(meta_filt)
}

##### Collapse technical replicates #####
# Cardo et al. deposited every (18 total) library twice (36 runs)
# under separate GSMs (GEO titles s1_H7DIV15A and s19_H7DIV15A = same library)
# Sum each library's counts and average its TPM to give 1 sample/library
if (!is.null(args$tech_reps)) {
  titles <- read_csv(args$tech_reps, show_col_types = FALSE)
  meta_filt <- as.data.frame(meta_filt)[colnames(rse), ]
  meta_filt$library <- sub(
    "^s\\d+_", "", titles$title[match(meta_filt$Sample.Name, titles$GSM)]
  )
  if (anyNA(meta_filt$library)) stop("Runs without a GEO title in --tech_reps")
  lib_check <- meta_filt %>%
    group_by(library) %>%
    summarise(n_runs = n(), n_groups = n_distinct(sample), .groups = "drop")
  if (any(lib_check$n_runs != 2) || any(lib_check$n_groups != 1)) {
    print(lib_check)
    stop("Every library must have exactly 2 runs from the same group")
  }

  lib <- meta_filt$library
  first_run <- rownames(meta_filt)[!duplicated(lib)]
  runs_per_lib <- tapply(rownames(meta_filt), lib, paste, collapse = ";")
  n_per_lib <- as.vector(table(lib)[unique(lib)])

  rse_lib <- rse[, first_run]
  for (a in SummarizedExperiment::assayNames(rse)) {
    m <- t(rowsum(
      t(as.matrix(SummarizedExperiment::assay(rse, a))), lib,
      reorder = FALSE
    ))
    # counts add up across sequencing runs; abundances (TPM) are averaged
    if (!grepl("counts", a)) m <- sweep(m, 2, n_per_lib, "/")
    colnames(m) <- first_run
    SummarizedExperiment::assay(rse_lib, a) <- as.data.frame(m)
  }
  rse <- rse_lib

  meta_filt <- meta_filt[first_run, ] %>%
    mutate(runs = unname(as.character(runs_per_lib[library]))) %>%
    rownames_to_column() %>%
    group_by(sample) %>%
    mutate(rep = seq_along(sample)) %>%
    ungroup() %>%
    column_to_rownames()
  cat(
    "Collapsed", length(lib), "runs into", length(first_run),
    "libraries (one sample per library)\n"
  )
  print(table(meta_filt$sample))
}

# save filtered/refined metadata
write_csv(meta_filt, paste0(filepath, name, "_filtered_meta.csv"))

##### Remove Ensembl Versions from Gene IDs #####
print(paste0("Removing Ensembl versions from ID's... ", head(rownames(rse))))
rownames(rse) <- gsub("\\.\\d+$", "", rownames(rse))

# update rownames in individual assays as well
for (i in seq_along(assays(rse))) {
  rownames(rse@assays@data@listData[[i]]) <- rownames(rse)
}

# ensure ordering consistency with metadata and rse
meta_filt <- meta_filt[colnames(rse), ]
print(paste0("Adding metadata to RSE...", str(rse)))
rse@metadata <- meta_filt

# adding filtered metadata to rse
print(
  paste0(
    "Saving full prepped (with metadata and non-versioned gene IDs) RSE as: ",
    name, "_prepped_rse.rds"
  )
)
if (name == "tanaka") {
  # separate the 2 different tanaka data sets
  tanaka1 <- rse[, rse@metadata$BioProject == "PRJNA974068"]
  tanaka2 <- rse[, rse@metadata$BioProject == "PRJNA898600"]
  write_rds(tanaka1, paste0(filepath, name, "1_prepped_rse.rds"))
  write_rds(tanaka2, paste0(filepath, name, "2_prepped_rse.rds"))
} else {
  write_rds(rse, paste0(filepath, name, "_prepped_rse.rds"))
}
##### Detect/Filter Gene Counts #####
# filtering for 0 variance genes
cts_filtered <- calc_nonzero(
  rse@assays@data@listData[["salmon.merged.gene_tpm"]]
)
rse_filtered <- rse[rownames(cts_filtered), ]

print(
  paste0(
    "Saving prepped RSE filtered for nonzero-variance genes as: ",
    name, "_filtered_rse.rds"
  )
)
write_rds(rse_filtered, paste0(filepath, name, "_filtered_rse.rds"))

# end timer
fptm <- proc.time()
(fptm[3] / 60)

#  session info
print(sessionInfo())
