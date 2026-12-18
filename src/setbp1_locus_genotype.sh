#!/bin/bash

#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --partition=express
#SBATCH --array=0-1

# Genotype every run at the SETBP1 locus from the nf-core STAR BAMs, for
# Cardo (array task 0) and Shaw (task 1). Run one dataset with
# `sbatch src/setbp1_locus_genotype.sh shaw`.
#
# Expected alleles listed in doc/setbp1_edit_sites.csv:
#   Cardo: the KO line's 5-bp deletions at the exon 4 cut site (the published
#     CAGCG deletion and a second CAGCA deletion seen in the KO reads);
#   Shaw: PATH2 p.Glu545Ter, PATH3 p.Tyr1066Ter and VUS2 p.Thr1387Met.
# The summary (setbp1_locus_genotype.R) counts the reads carrying each allele
# per run, calls each library's line without using labels, and checks the GEO
# labels (and, for Cardo, doc/cardo_label_correction.csv) against it. A joint
# variant call over the gene also finds clone-private alleles label-free.
#
# Outputs (results/time_course/setbp1_locus/<dataset>/):
#   setbp1_locus.vcf.gz          joint calls over the SETBP1 gene, all runs
#   setbp1_locus_variants.tsv    per site x library: AD, depth, alt allele fraction
#   setbp1_locus_markers.tsv     clone-private sites and which libraries carry them
#   setbp1_edit_site_reads.tsv   per run x expected site: reads by allele
#   setbp1_locus_calls.tsv       per library: locus line vs labels
#   setbp1_edit_site_reads.pdf   per-run read evidence with label strips
#   setbp1_exon_depth.tsv        per exon x library: depth per million mapped reads
#   (summary and verdict printed to the job log)

set -eo pipefail

#### DATASET ####
dataset_names=("cardo" "shaw")
dataset="${1:-${dataset_names[${SLURM_ARRAY_TASK_ID:-0}]}}"
case "${dataset}" in
  cardo)
    expected_bams=36
    extra_args=(
      -t "${CAP_PROJECT_PATH}/doc/cardo_geo_sample_titles.csv"
      -l "${CAP_PROJECT_PATH}/doc/cardo_label_correction.csv"
    )
    ;;
  shaw)
    expected_bams=32
    extra_args=()
    ;;
  *)
    echo "Unknown dataset: ${dataset}" >&2
    exit 1
    ;;
esac
echo "Dataset: ${dataset}"

#### INPUTS ####
bam_dir="${CAP_DATA_PATH}/${dataset}/star_salmon"
fasta="${CAP_DATA_PATH}/GRCh38.primary_assembly.genome.fa"
gtf="${CAP_DATA_PATH}/gencode.v47.primary_assembly.annotation.gtf"
metadata="${CAP_PROJECT_PATH}/doc/${dataset}_metadata.csv"
sites="${CAP_PROJECT_PATH}/doc/setbp1_edit_sites.csv"
out_dir="${CAP_RESULTS_PATH}/time_course/setbp1_locus/${dataset}"
mkdir -p "${out_dir}"

#### CONTAINERS ####
# samtools/bcftools are not in the lab images: pinned biocontainers (same
# builds nf-core modules use); the R summary uses the lw_dea image
samtools_img="docker://quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
bcftools_img="docker://quay.io/biocontainers/bcftools:1.20--h8b25389_0"
cap_container -c singularity "lizzyr/lw_dea:0.3.1"
binds=(-B "${CAP_PROJECT_PATH}")
samtools() { singularity exec --cleanenv "${binds[@]}" "${samtools_img}" samtools "$@"; }
bcftools() { singularity exec --cleanenv "${binds[@]}" "${bcftools_img}" bcftools "$@"; }

#### SETBP1 REGION, EXONS AND CDS (from the pipeline's GTF) ####
region=$(awk -F'\t' '$3 == "gene" && $9 ~ /gene_name "SETBP1";/ {
  print $1 ":" $4 "-" $5; exit }' "${gtf}")
if [ -z "${region}" ]; then
  echo "SETBP1 not found in ${gtf}" >&2
  exit 1
fi
echo "SETBP1 region: ${region}"

# exons and CDS of the Ensembl canonical transcript (BED, 0-based start)
for feature in exon CDS; do
  awk -F'\t' -v feature="${feature}" 'BEGIN { OFS = "\t" }
    $3 == feature && $9 ~ /gene_name "SETBP1";/ && $9 ~ /tag "Ensembl_canonical"/ {
      match($9, /exon_number [0-9]+/)
      n = substr($9, RSTART + 12, RLENGTH - 12)
      print $1, $4 - 1, $5, "exon" n, ".", $7
    }' "${gtf}" | sort -k2,2n > "${out_dir}/setbp1_${feature,,}.bed"
done
cut -f 1-4 "${out_dir}/setbp1_exon.bed" > "${out_dir}/setbp1_exons.bed"
rm -f "${out_dir}/setbp1_exon.bed"
echo "Canonical SETBP1 exons: $(wc -l < "${out_dir}/setbp1_exons.bed")," \
  "CDS segments: $(wc -l < "${out_dir}/setbp1_cds.bed")"

#### BAMS ####
ls "${bam_dir}"/*.markdup.sorted.bam > "${out_dir}/bam_list.txt"
n_bam=$(wc -l < "${out_dir}/bam_list.txt")
echo "BAMs: ${n_bam}"
if [ "${n_bam}" -ne "${expected_bams}" ]; then
  echo "Warning: expected ${expected_bams} ${dataset} runs, found ${n_bam}" >&2
fi
# sample names = run IDs (BAM basenames), in BAM order
sed -e 's#.*/##' -e 's#\.markdup\.sorted\.bam$##' "${out_dir}/bam_list.txt" \
  > "${out_dir}/bam_samples.txt"
mapfile -t bams < "${out_dir}/bam_list.txt"

#### JOINT VARIANT CALLING OVER THE GENE (label-free discovery) ####
# STAR spliced reads (N in CIGAR) are handled by mpileup; MAPQ 20 keeps
# uniquely mapped reads; high max depth because RNA-seq coverage is uneven;
# --ignore-RG makes each BAM one sample, so samples follow BAM order
bcftools mpileup \
  -f "${fasta}" \
  -r "${region}" \
  -b "${out_dir}/bam_list.txt" \
  --ignore-RG \
  -a FORMAT/AD,FORMAT/DP \
  -q 20 -Q 20 \
  -d 100000 \
  -Ou |
  bcftools call -mv -Ob -o "${out_dir}/calls_raw.bcf"
bcftools reheader -s "${out_dir}/bam_samples.txt" \
  -o "${out_dir}/calls_named.bcf" "${out_dir}/calls_raw.bcf"
bcftools view -Oz -o "${out_dir}/setbp1_locus.vcf.gz" "${out_dir}/calls_named.bcf"
bcftools index -f "${out_dir}/setbp1_locus.vcf.gz"
rm -f "${out_dir}/calls_raw.bcf" "${out_dir}/calls_named.bcf"

# long format: one row per site x run
bcftools query \
  -f '[%CHROM\t%POS\t%REF\t%ALT\t%TYPE\t%SAMPLE\t%GT\t%AD\t%DP\n]' \
  "${out_dir}/setbp1_locus.vcf.gz" > "${out_dir}/variants_long.tsv"
echo "Variant sites: $(bcftools view -H "${out_dir}/setbp1_locus.vcf.gz" | wc -l)"

#### READS AT THE EXPECTED EDIT SITES ####
# windows of this dataset's sites (columns: site_id, chrom, start, end)
awk -F',' -v ds="${dataset}" 'BEGIN { OFS = "\t" }
  NR > 1 && $1 == ds { print $2, $5, $9, $10 }' "${sites}" |
  sort -u > "${out_dir}/edit_site_windows.bed.tmp"
if [ ! -s "${out_dir}/edit_site_windows.bed.tmp" ]; then
  echo "No ${dataset} sites in ${sites}" >&2
  exit 1
fi

# reference sequence of each window (checked against the table's REF in R)
: > "${out_dir}/edit_site_windows.tsv"
windows=()
while IFS=$'\t' read -r site_id chrom start end; do
  seq=$(samtools faidx "${fasta}" "${chrom}:${start}-${end}" |
    awk 'NR > 1 { printf "%s", toupper($0) }')
  printf "%s\t%s\t%s\t%s\t%s\n" "${site_id}" "${chrom}" "${start}" "${end}" \
    "${seq}" >> "${out_dir}/edit_site_windows.tsv"
  windows+=("${chrom}:${start}-${end}")
done < "${out_dir}/edit_site_windows.bed.tmp"
rm -f "${out_dir}/edit_site_windows.bed.tmp"

# every read: MAPQ >= 20; no unmapped, secondary, QC-fail, duplicate or supp
# reads (-F 0xF04). The R summary reads each read's seq across the window, 
# so allele is found wherever the aligner marked an indel.
: > "${out_dir}/edit_site_reads.tsv"
for bam in "${bams[@]}"; do
  run=$(basename "${bam}" .markdup.sorted.bam)
  samtools view -F 0xF04 -q 20 "${bam}" "${windows[@]}" |
    awk -v run="${run}" 'BEGIN { OFS = "\t" }
      { print run, $1, $2, $3, $4, $5, $6, $10, $11 }' \
      >> "${out_dir}/edit_site_reads.tsv"
done
echo "Reads over the edit sites: $(wc -l < "${out_dir}/edit_site_reads.tsv")"

#### PER-EXON DEPTH (large deletions show up as dropouts) ####
# columns: chrom, start, end, exon, depth sum per BAM..., read count per BAM...
samtools bedcov -c "${out_dir}/setbp1_exons.bed" "${bams[@]}" \
  > "${out_dir}/exon_bedcov.tsv"

# mapped reads per run, to normalise depth
: > "${out_dir}/mapped_reads.tsv"
for bam in "${bams[@]}"; do
  run=$(basename "${bam}" .markdup.sorted.bam)
  mapped=$(samtools idxstats "${bam}" | awk '{ s += $3 } END { print s }')
  printf "%s\t%s\n" "${run}" "${mapped}" >> "${out_dir}/mapped_reads.tsv"
done

#### SUMMARISE: edit-site reads, locus line per library vs labels ####
singularity exec --cleanenv \
  --containall \
  "${binds[@]}" \
  "${CAP_CONTAINER_PATH}"/lw_dea_0.3.1.sif \
  Rscript --vanilla "${CAP_PROJECT_PATH}"/src/setbp1_locus_genotype.R \
  -d "${out_dir}"/ \
  --dataset "${dataset}" \
  -m "${metadata}" \
  -s "${sites}" \
  -f "${CAP_PROJECT_PATH}"/src/functions.R \
  "${extra_args[@]}"
