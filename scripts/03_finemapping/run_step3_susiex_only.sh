#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."

python3 - << 'PYEOF'
with open("results/tables/kriging_ld_qc_dkd_eur.tsv") as fa, \
     open("results/tables/kriging_ld_qc_dm_egfr.tsv") as fb, \
     open("results/tables/kriging_ld_qc_summary.tsv", "w") as fout:
    for line in fa:
        fout.write(line)
    next(fb)
    for line in fb:
        fout.write(line)
print("Saved results/tables/kriging_ld_qc_summary.tsv")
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