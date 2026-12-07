#!/bin/bash

#SBATCH --ntasks=1  ## number of tasks (analyses) to run, i.e. # of nodes to request resource from
#SBATCH --cpus-per-task=4  ## the number of threads allocated to each task
#SBATCH --mem=12G  # memory per CPU core
#SBATCH --partition=express  ## the partition to run in (short == 12h max run time)
#SBATCH --array=0-2

cap_container -c singularity "lizzyr/lw_models:0.1.1"

#### DATASETS ####
dataset_names=("cardo" "shaw" "tanaka")
dataset=${dataset_names[$SLURM_ARRAY_TASK_ID]}

#### INPUTS ####
counts="${CAP_DATA_PATH}/${dataset}/star_salmon/salmon.merged.gene_counts.SummarizedExperiment.rds"
metadata="${CAP_PROJECT_PATH}/doc/${dataset}_metadata.csv"

# Cardo deposited each library as 2 runs: sum them into one sample per library;
# its GEO genotype/day labels are also corrected (see 05_data_cleaning.R)
tech_reps=()
if [ "${dataset}" == "cardo" ]; then
  tech_reps=(
    -t "${CAP_PROJECT_PATH}/doc/cardo_geo_sample_titles.csv"
    -l "${CAP_PROJECT_PATH}/doc/cardo_label_correction.csv"
  )
fi

#### RUN EDA SCRIPT ####
singularity exec --cleanenv \
                 --containall \
                 -B "${CAP_PROJECT_PATH}" \
                 -B /data/project/lasseigne_lab \
                 "${CAP_CONTAINER_PATH}/lw_models_0.1.1.sif" Rscript --vanilla "${CAP_PROJECT_PATH}/src/05_data_cleaning.R" \
                 -f "${CAP_PROJECT_PATH}/src/functions.R" \
                 -c "${counts}" \
                 -m "${metadata}" \
                 -n "${dataset}" \
                 "${tech_reps[@]}" \
                 -o "${CAP_DATA_PATH}/processed/"
