# Reproducing the analyses

Start in a clean checkout with Linux or WSL2. To inspect results or reproduce figures only, follow the [quick start](../README.md). The full computational workflow requires source files and native tools that are distributed separately. The paths below are relative to the repository root. Re-running stages writes to the corresponding results directories.

## Inputs

[Data manifest](../config/data_manifest.tsv) lists provider links, local names and also optional cohorts. [Project configuration](../config/project_config.yaml) contains defaults from the broader analysis plan. Several scripts use their own flags and paths. The following subset describes the primary analyses.

* [FinnGen](https://www.finngen.fi/en/access_results) release 13, endpoint `DM_NEPHROPATHY_EXMORE`. Register with the provider and follow the access instructions. Store the file in `data/raw/finngen/` using the name in the manifest.
* BioBank Japan clinical diabetic nephropathy [GCST90018612](https://www.ebi.ac.uk/gwas/studies/GCST90018612) and serum creatinine [GCST90018759](https://www.ebi.ac.uk/gwas/studies/GCST90018759), from [Sakaue et al.](https://doi.org/10.1038/s41588-021-00931-x). The code reverses the creatinine effect signs to obtain `eGFRproxy_EAS_BBJ`.
* [CKDGen](https://ckdgen.imbi.uni-freiburg.de/) diabetes-stratified eGFR and UACR. Preprocessing also reads overall UACR. [T2DGGI](https://www.diagram-consortium.org/downloads.html) EUR and EAS archives are read by preprocessing. The reported conditioning analysis uses EUR.
* [1000 Genomes reference files](https://zenodo.org/records/7768714) and [UCSC liftOver chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz). Place the latter at `data/ref/chain_files/hg19ToHg38.over.chain.gz`.
* Susztak Lab [kidney eQTLs](https://data.susztaklab.com/Kidney_eQTL/download.php) and [methylation QTLs](https://data.susztaklab.com/Kidney_meQTL/Download.php) under `data/raw/qtl_susztak/`.
* [GSE195460](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE195460) processed 10x HDF5 matrices in `data/raw/kpmp/GSE195460/`. Match `GSE195460_{sample}_filtered_feature_bc_matrix.h5` for Control1–5 and DN1–3. Use `GSE195460_{sample}_filtered_peak_bc_matrix.h5` for Control1–5. The script reads all matching files in that directory.
* [Open Targets](https://platform.opentargets.org/) is queried live during scoring. The deposited tables preserve the annotations obtained during the original analysis. Future responses may change.

## Setup

```bash
conda env create -f env/environment.yml
conda activate dkd_finemap
mkdir -p data/ref/chain_files data/processed/mtcojo data/processed/loci logs env/bin
```

Install Linux executables named `SuSiEx`, `gcta64`, `plink`, `plink2` and `liftOver` in `env/bin/`. Install the R packages `susieR`, `data.table`, `yaml`, `optparse` and `R.utils`. The optional setup script `env/install_r_and_cli_tools.sh` includes extra software and an older GCTA example. The archived run used GCTA 1.95.4. Verify binaries and paths before launching a full run.

```bash
bash scripts/00_download/fetch_open_datasets.sh
python scripts/00_download/check_downloads.py
```

Complete the provider-specific downloads above. Extract `GRCh38.tgz` under `data/ref/1kg_grch38/` so that `GRCh38/plink_files.tgz` exists. Extract the LD scores and EUR weights under `data/ref/ld_scores/`. Check available space in `/tmp` for decompressed summary statistics and reference panels.

## Analysis order

```bash
bash scripts/00_download/build_1kg_grch38_panels.sh
python scripts/01_qc_munge/munge_all_fast.py
python scripts/02_meta_mtcojo/run_ivw_meta.py
```

Run European mtCOJO before building and classifying the multi-trait regions. The example below reconstructs the flags in the original run log using relative paths. The generic two-ancestry wrapper in this directory has different settings. Use separate reference and weight directories. GCTA expects chromosome-numbered files. Verify all 22 chromosome inputs and the path layout for your installation.

```bash
bash scripts/02_meta_mtcojo/mtcojo_eur_from_log.sh
bash scripts/02_meta_mtcojo/run_step2_loci.sh
bash scripts/03_finemapping/run_step3_all.sh
Rscript scripts/04_coloc_scmultiomics/map_susztak_compartment_qtls.R
python scripts/04_coloc_scmultiomics/analyze_gse195460_sc.py
python scripts/05_mr_drug/run_kidney_cismr.py
python scripts/05_mr_drug/build_target_scorecard.py
python scripts/06_figures/make_main_figures.py
```

The multi-track wrapper uses the first retained variant's sample size for each input and tolerates individual failures. Inspect logs and check the count of completed runs for each track. The B-UACR run only includes regions selected through UACR in diabetes. The eGFR and UACR inputs have variable per-variant sample sizes.

## Reuse the deposited fine-mapping outputs

No input genotype data are needed to run the summary step below. It uses the 44 selected regions from S1 and writes new summaries outside the archived result directories.

```bash
mkdir -p checks
for track in trackA trackB trackB_uacr dm_egfr; do
  multi="results/susiex_$track"
  single=""
  case "$track" in
    trackA|trackB) single=results/susie_single_eur_dkd ;;
    dm_egfr) multi=results/susie_dm_egfr ;;
  esac
  Rscript scripts/03_finemapping/summarize_finemapping.R \
    --loci results/tables/Table_S1_DKD_Loci_Classification.tsv \
    --multi_dir "$multi" --single_dir "$single" --single_suffix _EUR \
    --out_summary "checks/finemapping_summary_${track}.tsv" \
    --out_high_pip "checks/high_pip_variants_${track}.tsv"
done
```

## Scope of this release

The archive includes the primary scripts and optional alternative analyses. METAL, plasma pQTL analyses, motif analysis and full regional colocalization are not sources of the deposited main tables. Machine-specific working paths were replaced with script-relative paths. The download helper directs FinnGen users to registration. The additional mtCOJO wrapper documents the observed command options. The full analyses have not been rerun from scratch as part of packaging. Script and package versions, data snapshots and graphing software can affect reproducibility.
