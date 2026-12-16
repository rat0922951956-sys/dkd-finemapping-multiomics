#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."

echo "=== [1/3] Running kriging_rss LD QC across 44 loci (DKD_EUR & DM_eGFR) ==="
Rscript scripts/03_finemapping/qc_ld_kriging_batch.R \
  --loci data/processed/loci/loci_list.tsv \
  --sst_file data/processed/munged/DKD_EUR_FinnGenR13.tsv.gz \
  --bfile data/ref/1kg_grch38/1KG_EUR_GRCh38 \
  --label DKD_EUR_FinnGenR13 \
  --plink2 env/bin/plink2 \
  --out results/tables/kriging_ld_qc_dkd_eur.tsv

Rscript scripts/03_finemapping/qc_ld_kriging_batch.R \
  --loci data/processed/loci/loci_list.tsv \
  --sst_file data/processed/munged/eGFR_DM_CKDGen.tsv.gz \
  --bfile data/ref/1kg_grch38/1KG_EUR_GRCh38 \
  --label eGFR_DM_CKDGen \
  --plink2 env/bin/plink2 \
  --out results/tables/kriging_ld_qc_dm_egfr.tsv

python3 - << 'PYEOF'
import pandas as pd
a = pd.read_csv("results/tables/kriging_ld_qc_dkd_eur.tsv", sep="\t")
b = pd.read_csv("results/tables/kriging_ld_qc_dm_egfr.tsv", sep="\t")
pd.concat([a, b], ignore_index=True).to_csv("results/tables/kriging_ld_qc_summary.tsv", sep="\t", index=False)
print("Combined kriging QC rows:", len(a) + len(b))
PYEOF

echo "=== [2/3] Running Multi-Track SuSiEx Fine-Mapping ==="
bash scripts/03_finemapping/run_susiex_tracks.sh

echo "=== [3/3] Summarizing Track A, Track B, Track B-UACR, and Track C ==="
Rscript scripts/03_finemapping/summarize_finemapping.R \
  --loci data/processed/loci/loci_list.tsv \
  --multi_dir results/susiex_trackA \
  --single_dir results/susie_single_eur_dkd \
  --single_suffix _EUR \
  --out_summary results/tables/finemapping_summary_trackA.tsv \
  --out_high_pip results/tables/high_pip_variants_trackA.tsv

Rscript scripts/03_finemapping/summarize_finemapping.R \
  --loci data/processed/loci/loci_list.tsv \
  --multi_dir results/susiex_trackB \
  --single_dir results/susie_single_eur_dkd \
  --single_suffix _EUR \
  --out_summary results/tables/finemapping_summary_trackB.tsv \
  --out_high_pip results/tables/high_pip_variants_trackB.tsv

Rscript scripts/03_finemapping/summarize_finemapping.R \
  --loci data/processed/loci/loci_list.tsv \
  --multi_dir results/susiex_trackB_uacr \
  --single_dir "" \
  --out_summary results/tables/finemapping_summary_trackB_uacr.tsv \
  --out_high_pip results/tables/high_pip_variants_trackB_uacr.tsv

Rscript scripts/03_finemapping/summarize_finemapping.R \
  --loci data/processed/loci/loci_list.tsv \
  --multi_dir results/susie_dm_egfr \
  --single_dir "" \
  --out_summary results/tables/finemapping_summary_dm_egfr.tsv \
  --out_high_pip results/tables/high_pip_variants_dm_egfr.tsv