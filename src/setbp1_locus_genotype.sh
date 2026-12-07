#!/bin/bash

#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --partition=express

# Genotype every Cardo run at the SETBP1 locus from the nf-core STAR BAMs.
#
# Why: SETBP1 mRNA does not track genotype, so only reads at the locus show
# which libraries come from the SETBP1-KO clone. The KO line (Cardo et al.
# 2023) carries a 5-bp CAGCG deletion in exon 4 on one allele (the other
# allele's PGK-puro cassette is not spanned by short reads). The summary finds
# alleles that split the libraries into carriers and non-carriers without
# using any labels, calls each library KO/WT, and checks the GEO labels and
# doc/cardo_label_correction.csv against it. This is the genotype evidence for
# the Cardo label correction applied in 05.
#
# Outputs (results/time_course/setbp1_locus/):
#   setbp1_locus.vcf.gz          joint calls over the SETBP1 gene, all runs
#   setbp1_locus_variants.tsv    per site x library: AD, depth, alt allele fraction
#   setbp1_exon_depth.tsv        per exon x library: depth per million mapped reads
#   setbp1_locus_calls.tsv       per library: locus genotype vs GEO / corrected labels
#   (summary and verdict printed to the job log)

set -eo pipefail

#### INPUTS ####
bam_dir="${CAP_DATA_PATH}/cardo/star_salmon"
fasta="${CAP_DATA_PATH}/GRCh38.primary_assembly.genome.fa"
gtf="${CAP_DATA_PATH}/gencode.v47.primary_assembly.annotation.gtf"
metadata="${CAP_PROJECT_PATH}/doc/cardo_metadata.csv"
titles="${CAP_PROJECT_PATH}/doc/cardo_geo_sample_titles.csv"
label_correction="${CAP_PROJECT_PATH}/doc/cardo_label_correction.csv"
out_dir="${CAP_RESULTS_PATH}/time_course/setbp1_locus"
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

#### SETBP1 REGION AND EXONS (from the pipeline's GTF) ####
region=$(awk -F'\t' '$3 == "gene" && $9 ~ /gene_name "SETBP1";/ {
  print $1 ":" $4 "-" $5; exit }' "${gtf}")
if [ -z "${region}" ]; then
  echo "SETBP1 not found in ${gtf}" >&2
  exit 1
fi
echo "SETBP1 region: ${region}"

# exons of the Ensembl canonical transcript (BED, 0-based start)
awk -F'\t' 'BEGIN { OFS = "\t" }
  $3 == "exon" && $9 ~ /gene_name "SETBP1";/ && $9 ~ /tag "Ensembl_canonical"/ {
    match($9, /exon_number [0-9]+/)
    n = substr($9, RSTART + 12, RLENGTH - 12)
    print $1, $4 - 1, $5, "exon" n
  }' "${gtf}" | sort -k2,2n > "${out_dir}/setbp1_exons.bed"
echo "Canonical SETBP1 exons: $(wc -l < "${out_dir}/setbp1_exons.bed")"

#### BAMS ####
ls "${bam_dir}"/*.markdup.sorted.bam > "${out_dir}/bam_list.txt"
n_bam=$(wc -l < "${out_dir}/bam_list.txt")
echo "BAMs: ${n_bam}"
if [ "${n_bam}" -ne 36 ]; then
  echo "Warning: expected 36 Cardo runs, found ${n_bam}" >&2
fi
# sample names = run IDs (BAM basenames), in BAM order
sed -e 's#.*/##' -e 's#\.markdup\.sorted\.bam$##' "${out_dir}/bam_list.txt" \
  > "${out_dir}/bam_samples.txt"

#### JOINT VARIANT CALLING OVER THE GENE ####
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

#### PER-EXON DEPTH (large deletions show up as dropouts) ####
# columns: chrom, start, end, exon, depth sum per BAM..., read count per BAM...
mapfile -t bams < "${out_dir}/bam_list.txt"
samtools bedcov -c "${out_dir}/setbp1_exons.bed" "${bams[@]}" \
  > "${out_dir}/exon_bedcov.tsv"

# mapped reads per run, to normalise depth
: > "${out_dir}/mapped_reads.tsv"
for bam in "${bams[@]}"; do
  run=$(basename "${bam}" .markdup.sorted.bam)
  mapped=$(samtools idxstats "${bam}" | awk '{ s += $3 } END { print s }')
  printf "%s\t%s\n" "${run}" "${mapped}" >> "${out_dir}/mapped_reads.tsv"
done

#### SUMMARISE: clone markers, locus genotype per library vs labels ####
singularity exec --cleanenv \
  --containall \
  "${binds[@]}" \
  "${CAP_CONTAINER_PATH}"/lw_dea_0.3.1.sif \
  Rscript --vanilla "${CAP_PROJECT_PATH}"/src/setbp1_locus_genotype.R \
  -d "${out_dir}"/ \
  -m "${metadata}" \
  -t "${titles}" \
  -l "${label_correction}"
