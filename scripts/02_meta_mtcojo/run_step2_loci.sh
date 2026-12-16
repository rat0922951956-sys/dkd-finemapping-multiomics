#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
python3 -u scripts/02_meta_mtcojo/build_multi_axis_loci.py
Rscript scripts/02_meta_mtcojo/classify_dkd_loci.R \
  --raw_loci data/processed/loci/raw_multi_axis_loci.tsv \
  --mtcojo_eur data/processed/mtcojo/DKD_EUR_cond_T2D.mtcojo.cma \
  --eur_dkd data/processed/munged/DKD_EUR_FinnGenR13.tsv.gz \
  --winkler_het data/processed/munged/Winkler2022_dm_nondm_pdiff.tsv.gz \
  --dm_uacr data/processed/munged/UACR_DM_CKDGen.tsv.gz \
  --out_loci data/processed/loci/loci_list.tsv \
  --out_supp results/tables/Table_S1_DKD_Loci_Classification.tsv
head -n 15 data/processed/loci/loci_list.tsv
wc -l data/processed/loci/loci_list.tsv