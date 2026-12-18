#!/bin/bash

#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=8G
#SBATCH --partition=express

# Supplementary figure: evidence for the Cardo label correction.
# Run after setbp1_locus_genotype.sh (cardo) and time_course_job.sh.

cap_container -c singularity "lizzyr/lw_dea:0.3.1"

singularity exec --cleanenv \
                 --containall \
                 -B "${CAP_PROJECT_PATH}" \
                 "${CAP_CONTAINER_PATH}"/lw_dea_0.3.1.sif \
                  Rscript --vanilla "${CAP_PROJECT_PATH}"/src/figures/supp_figure_cardo_labels.R \
                  -l "${CAP_RESULTS_PATH}"/time_course/setbp1_locus/cardo/ \
                  -t "${CAP_RESULTS_PATH}"/time_course/ \
                  -m "${CAP_PROJECT_PATH}"/doc/cardo_metadata.csv \
                  -c "${CAP_PROJECT_PATH}"/doc/cardo_label_correction.csv \
                  -f "${CAP_PROJECT_PATH}"/src/functions.R \
                  -o "${CAP_RESULTS_PATH}"/figures/
