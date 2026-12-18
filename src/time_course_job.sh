#!/bin/bash

#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=32G
#SBATCH --partition=express

# Time course / heterogeneity / BrainSpan staging / composition sensitivity.
# Run after 05 (Cardo technical replicates collapsed, labels corrected), 08 and 10.

cap_container -c singularity "lizzyr/lw_dea:0.3.1"

singularity exec --cleanenv \
                 --containall \
                 -B "${CAP_PROJECT_PATH}" \
                 -B "${LASSEIGNE_LAB_PATH}" \
                 "${CAP_CONTAINER_PATH}"/lw_dea_0.3.1.sif \
                  Rscript --vanilla "${CAP_PROJECT_PATH}"/src/time_course_heterogeneity.R \
                  -i "${CAP_DATA_PATH}"/ \
                  -r "${CAP_RESULTS_PATH}"/ \
                  -t "${CAP_PROJECT_PATH}"/doc/shaw_geo_sample_titles.csv \
                  -o "${CAP_RESULTS_PATH}"/time_course/
