#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
Rscript scripts/02_meta_mtcojo/classify_dkd_loci.R \
  --raw_loci data/processed/loci/raw_multi_axis_loci.tsv \
  --mtcojo_eur data/processed/mtcojo/DKD_EUR_cond_T2D.mtcojo.cma \
  --eur_dkd data/processed/munged/DKD_EUR_FinnGenR13.tsv.gz \
  --winkler_het data/processed/munged/Winkler2022_dm_nondm_pdiff.tsv.gz \
  --dm_uacr data/processed/munged/UACR_DM_CKDGen.tsv.gz \
  --out_loci data/processed/loci/loci_list.tsv \
  --out_supp results/tables/Table_S1_DKD_Loci_Classification.tsv
bash scripts/03_finemapping/run_step3_susiex_only.sh