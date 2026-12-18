# *SETBP1*-HD: Intersection of Regulatory Analysis and Signature Reversion Uncovers Therapeutic Drugs and Targets
## Purpose
This repository contains the code and analysis pipeline for identifying repurposable drugs for *SETBP1* Haploinsufficiency Disorder (*SETBP1*-HD). By deriving a consensus transcriptomic signature from *in-vitro* models and integrating it with *SETBP1* regulatory targets, we prioritize FDA-approved therapeutics (such as cyclooxygenase inhibitors, e.g., celecoxib, and L-type calcium channel blockers, e.g., nimodipine) capable of reversing disease-associated molecular disruptions.

## Dependencies
This codebase was built using the [CAPTURE](https://github.com/lasseignelab/capture) framework (cap version 1.0) and uses a combination of Conda environments and Docker containers to ensure reproducibility. Below are the environments/images required and the scripts that run within them:

- **Conda Environment (bin/conda/nfcore-env.yml)**
  - 04_human_preprocess.sh
  - 04_mouse_preprocess.sh
- **Docker: ncbi/sra-tools:3.2.1**
  - 02_fetch_data.sh
- **Docker: lizzyr/lw_models:0.1.1**
  - 05_data_cleaning.R
  - 06_dataset_eda.R
  - 07_combined_eda.R
- **Docker: lizzyr/lw_dea:0.3.1**
  - 08_find_degs.R
  - 09_analyze_degs.R
  - 10_consensus_signature.R
  - permutation_analysis/02_spatiotemporal_perm.R
  - permutation_analysis/03_postnatal_development.R
  - permutation_analysis/04_prioritize_targets.R
  - time_course_heterogeneity.R
  - setbp1_locus_genotype.R
- **Docker: quay.io/biocontainers/samtools:1.21--h50ea8bc_0 and quay.io/biocontainers/bcftools:1.20--h8b25389_0**
  - setbp1_locus_genotype.sh
- **Docker: lizzyr/sigsearch:1.0.0**
  - 11_signature_reversion.R
  - 12_drugtarget_degs.R
- **Docker: projectassistant/sitemap-scraper:latest**
  - 13_drug_safety.py

## Data
- **Signature reversion drug repurposing analyses:**
  - GSE180185: **Cardo et al.** [Impaired neurogenesis and neural progenitor fate choice in a human stem cell model of SETBP1 disorder](https://pmc.ncbi.nlm.nih.gov/articles/PMC9940404/)
    - Each library is deposited as 2 runs (summed in 05). The GEO genotype/day labels list the 18 libraries day-major, but the data are genotype-major: reads with a 5-bp deletion at the SETBP1 exon 4 KO edit site (the published CAGCG deletion, plus a second CAGCA deletion at the same cut site) come only from s10–s18, and maturation markers order each genotype block d15 < d21 < d34. 05 applies doc/cardo_label_correction.csv. The correction renames whole triplets: the 6 GEO groups are the same 6 groups of 3 replicates. time_course_heterogeneity.R audits it by refitting all 36 block-to-day labellings, with genotype fixed by the edit-site reads, plus the GEO labels. It checks four things:
      - blocks: leave-one-out nearest triplet;
      - genotype: edit-site deletion reads (fixed, from setbp1_locus_genotype.sh);
      - pairing: which KO block shares a day with which WT block (leave-one-day-out genotype fingerprint);
      - direction of time: pan-neuronal markers rise and pluripotency markers fall with day (exact Jonckheere–Terpstra p over the 1,680 splits of each genotype's 9 libraries).
    - The evidence is in figures/supp_figure_cardo_labels.R.
    - Days 15 and 21 are neural progenitors and day 34 is neurons. Replication with Shaw (NPC only) uses the Cardo KO vs WT contrast averaged over d15 and d21 (KOvsWT_NPC).
  - GSE262710: **Shaw et al.** [Identifying SETBP1 haploinsufficiency molecular pathways to improve patient diagnosis using induced pluripotent stem cells and neural disease modelling](https://pmc.ncbi.nlm.nih.gov/articles/PMC11443744/)
    - Each line carries its own SETBP1 variant in the RNA reads and no other line does: PATH2 p.Glu545Ter (c.1633G>T), PATH3 p.Tyr1066Ter (c.3198C>A), and VUS2 p.Thr1387Met (c.4160C>T). Checked with setbp1_locus_genotype.sh. Timepoints were taken at d0 (iPSCs) and d24 (NPC) of NPC differentiation. doc/shaw_geo_sample_titles.csv gives each GSM's GEO title, day and biological replicate.
  - PRJNA898600 (Lin−c-Kit+ cells) & PRJNA974068 (Lin−c-Kit+ Sca-1+ cells): **Tanaka et al.** [SETBP1 is dispensable for normal and malignant hematopoiesis](https://www.nature.com/articles/s41375-023-01970-5)
  - GSE301238 (fibroblasts) & GSE301239 (induced neurons): **Wong et al.** [SETBP1 variants outside the degron disrupt DNA-binding, transcription and neuronal differentiation capacity to cause a heterogeneous neurodevelopmental disorder](https://www.nature.com/articles/s41467-025-64074-x)

- **Regulatory target prioritization & permutation testing:**
   - [GTEx](https://gtexportal.org/home/downloads/adult-gtex/overview) 2025-08-22 v11 RNASeQCv2.4.3 TPM and metadata files [v11 Sample and Subject Attributes DS]
   - [dGTEx](https://gtexportal.org/home/downloads/developmental-gtex) 2025-07-21 v1 RNASeQCv2.4.3 TPM and metadata files [v1 2026-01-30 Sample and Subject Attributes])
   - [BrainSpan](https://www.brainspan.org/static/download.html) api v2, developmental transcriptome zip file with expression matrix, row metadata [genes], column metadata [samples])


## Scripts
The src/ directory contains the complete pipeline for data fetching, preprocessing, exploratory data analysis (EDA), differential expression analysis (DEA), and drug prioritization.
```
src/
├── 01_ref_genome.sh                # Downloads and builds reference genome indices.
├── 02_fetch_data.sh                # Retrieves raw RNA-seq data from public repositories.
├── 03_fastq_samplesheet_job.sh     # Generates sample sheets mapping the downloaded FASTQ files.
├── 04_human_preprocess.sh          # Preprocesses raw human reads (QC, alignment, quantification).
├── 04_mouse_preprocess.sh          # Preprocesses raw mouse reads (QC, alignment, quantification).
├── 05_data_cleaning.R              # Cleans and formats raw count matrices for downstream analysis; sums Cardo's duplicate-deposited runs into one sample per library (doc/cardo_geo_sample_titles.csv) and corrects Cardo's GEO genotype/day labels (doc/cardo_label_correction.csv; deposited values kept as geo_* columns).
├── 05_job_cleaning.sh
├── 06_dataset_eda.R                # Performs Exploratory Data Analysis (EDA) on individual datasets.
├── 06_job_eda.sh
├── 07_combined_eda.R               # Evaluates cross-study batch effects and combined data structure.
├── 07_job_combined_eda.sh
├── 08_find_degs.R                  # Conducts differential expression analysis (DEA) to find significant gene changes. Also writes contrast_correlation.csv per dataset: the sampling correlation between contrasts that share a group (e.g. the Shaw per-line contrasts share one WT group), used by the meta-analysis in 10.
├── 08_job_dea.sh
├── 09_analyze_degs.R               # Analyzes and visualizes the DEGs (e.g., volcano plots, functional enrichment).
├── 09_job_analyze_degs.sh
├── 10_consensus_signature.R        # Derives the robust consensus transcriptomic signature across SETBP1-HD models. RRA (robust rank aggregation) picks the genes. A per-gene multivariate random-effects meta-analysis gives the direction and effect size (meta_logFC). It uses 6 estimates (Cardo KOvsWT_15/21/34 nested in the KO line, plus Shaw VUS2/PATH2/PATH3 vs WT) on every gene with no DEG pre-filter, with the shared-WT covariance from 08, REML and a t-test. The RRA-meta signature (RRA_meta_consensus_signature.csv) feeds 11. Also reports: a cross-dataset replication test (Cardo KOvsWT_NPC vs Shaw NPC_HD); per-line diagnostics with a sign-flip control (replication_by_line.csv); and cameraPR module tests, including forebrain and neural crest/sensory sets.
├── 10_job_consensus_sig.sh
├── 11_signature_reversion.R        # Queries the LINCS database to find drugs that reverse the consensus signature (WTCS FDR < 0.05), with drug-class enrichment. The primary query takes the top 50 genes per direction by RRA Score from the RRA-meta signature (direction from meta_logFC), keeping only genes where at most one of the five informative estimates dissents from the pooled direction. 50 per direction gives a 100-gene query, the size Yang et al. 2022 (eLife 11:e71880) recommend after benchmarking LINCS retrieval; they count size across both arms together (their own Sigevo is 82 up + 18 down = 100). RRA ranks genes without regard to sign, so without the consistency filter the down arm follows Shaw alone, matching Cardo for only 25 of 100 genes. Candidate drugs are then gated on `min_phase` (ChEMBL max_phase >= 3), so `approved_drugs_res.csv` is a late-stage set rather than an approved-only one despite its filename. Note that the number of brain-cell hits is not a quality measure: WTCS_FDR is calibrated per query and 8-10% of the whole database clears FDR < 0.05 for any query, so compare the brain-cell hit rate against the database-wide rate instead; the script reports that ratio per run and writes it to `reversal_hit_enrichment.csv`. No filtered query has yet exceeded an enrichment of 1, which the unfiltered sensitivity query reaches, so the consistency filter itself remains an open question. PATH3vsWT is excluded from the count, not from the meta-analysis: it contributes 6 DEGs, dissents 63% of the time and is dropped from RRA gene selection by the same min_list_n rule. A sensitivity query repeats the search with every RRA-meta gene, unfiltered.
├── 11_job_sigsearch.sh
├── 12_drugtarget_degs.R            # Intersects drug candidate targets with prioritized SETBP1 regulatory targets. The late-stage drug tables and plots are gated on `min_phase` (ChEMBL max_phase, currently 3 = phase III and above); the same constant is set in 11 and figures/figure_5.R and the three must agree.
├── 12_job_drugtarget_degs.sh
├── 13_drug_safety.py               # Annotates drug candidates with pediatric/pregnancy safety profiles from DailyMed. It is an annotation step, not a screen: every input drug gets a row, and the `Status` column records `ok`, `no_dailymed_label` or the error. DailyMed indexes US product labels only, so investigational compounds (staurosporine, canertinib), non-US drugs (etoricoxib) and supplements (trehalose) legitimately have no label and must not be read as failures.
├── 13_job_drug_safety.sh
├── figures/                        # Scripts for generating final publication figures. supp_figure_cardo_labels.R (job_supp_figure_cardo_labels.sh) draws the evidence for the Cardo label correction (edit-site reads per run, maturation by day, clustering of the top 2,000 variable genes with GEO and corrected labels); run it after setbp1_locus_genotype.sh and time_course_job.sh.
├── functions.R                     # Custom reusable R functions used throughout the pipeline.
├── setbp1_locus_genotype.sh        # Array job (cardo, shaw). Genotypes every run at the SETBP1 edit sites in doc/setbp1_edit_sites.csv from the STAR BAMs: the Cardo KO deletions in exon 4, and the Shaw PATH2, PATH3 and VUS2 variants. It also calls variants across the SETBP1 exons. Outputs go to results/time_course/setbp1_locus/<dataset>/. Run any time after 04.
├── setbp1_locus_genotype.R         # Classifies each read spanning an edit site as reference, an expected allele or other, then calls each library's line with a joint likelihood model (log10 LR margin over the runner-up). It checks the calls against the GEO labels (and, for Cardo, the corrected ones) and runs a label-free clone-marker scan. Plots edit-site reads per run with the label strips.
├── time_course_heterogeneity.R     # Marker time courses (Cardo vs Shaw, separate panels; Shaw stages labelled iPSC (d0) and NPC (d24), with -t doc/shaw_geo_sample_titles.csv), Shaw NPC culture state (crest/sensory vs forebrain score, PC1, state-vs-genotype, and per-line refits as a sensitivity check), Cardo label audit (all 36 block-to-day labellings plus the GEO labels: block leave-one-out, genotype pairing, exact maturation-order test; label_audit_labellings.csv, label_audit_blocks.csv), BrainSpan staging, contrast heterogeneity, and composition sensitivity of the replicated genes. Run after 10.
├── time_course_job.sh
└── permutation_analysis/
    ├── 01_fetch_temporal_exp.sh      # Fetches BrainSpan and GTEx temporal gene expression data.
    ├── 02_job_permutation.sh
    ├── 02_spatiotemporal_perm.R      # Performs permutation testing to identify critical developmental windows for SETBP1 targets.
    ├── 03_job_permutation.sh
    ├── 03_postnatal_development.R    # Analyzes SETBP1 target expression shifts during the prenatal-to-postnatal transition.
    ├── 04_job_prioritize.sh
    └── 04_prioritize_targets.R       # Prioritizes targets based on spatiotemporal co-expression, core pathways, and known druggability.
```

## Authors 

Elizabeth J. Wilk, Sasha Taluri, Tabea M. Soelter, and Brittany N. Lasseigne


## Lasseigne Lab

[What is Happening in the Lasseigne Lab?](https://www.lasseigne.org/)

<!-- markdownlint-disable-next-line MD013 -->

<img src="https://static.wixstatic.com/media/29dcd0_945b269e399141df9792e4ce78f832ff~mv2.png" width="75" height="75">

## Funding

We are grateful to our funders for this work: the [SETBP1 Society](https://www.setbp1.org/) (2024 Microgrant) and the [UAB Pilot Center for Precision Animal Modeling (C-PAM)](https://sites.uab.edu/cpam/) (U54-OD030167)

## Acknowledgements

We thank the Lasseigne Lab members for their thoughtful input and discussion. We also extend our deep gratitude to the *SETBP1* Society and the broader community of researchers, clinicians, patients, and caregivers. Your dedication, open sharing of data, and collaborative discussions have been instrumental in advancing this research and improving the care of those affected by *SETBP1* variation.

## License

This repository is licensed under the MIT License, see LICENSE
documentation within this repository for more details.
