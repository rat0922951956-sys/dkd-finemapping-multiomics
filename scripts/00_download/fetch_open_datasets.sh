#!/usr/bin/env bash
set -euo pipefail

# Automated downloader for directly accessible public DKD/renal GWAS & LDSC/1000G reference files.
# Usage: bash scripts/00_download/fetch_open_datasets.sh

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${PROJECT_ROOT}"

CURL_OPTS=(-fSL --retry 3 -C -)
if [[ -n "${HTTP_PROXY:-}" ]]; then
  CURL_OPTS+=(-x "${HTTP_PROXY}")
fi

mkdir -p data/raw/finngen data/raw/bbj data/raw/ckdgen data/raw/t2dggi data/ref/ld_scores data/ref/1kg_grch38

echo "=== [1/4] FinnGen R13 requires registration ==="
echo "See https://www.finngen.fi/en/access_results for access and citation instructions."
echo "Place the authorized download at data/raw/finngen/finngen_R13_DM_NEPHROPATHY_EXMORE.gz"

echo "=== [2/4] BioBank Japan (EBI GWAS Catalog FTP, EAS, GRCh37) ==="
curl "${CURL_OPTS[@]}" -o data/raw/bbj/BBJ_Diabetic_nephropathy.txt.gz \
  "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018612/GCST90018612_buildGRCh37.tsv.gz"
curl "${CURL_OPTS[@]}" -o data/raw/bbj/BBJ_SerumCreatinine_EAS_GCST90018759.tsv.gz \
  "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018759/GCST90018759_buildGRCh37.tsv.gz"

echo "=== [3/4] CKDGen Consortium (Winkler 2022 DM-eGFR & Teumer 2019 UACR) ==="
curl "${CURL_OPTS[@]}" -o data/raw/ckdgen/Winkler2022_readme.txt \
  "https://ckdgen.imbi.uni-freiburg.de/files/Winkler2022/readme.txt"
curl "${CURL_OPTS[@]}" -o data/raw/ckdgen/meta_egfr_dmstrat_stage1plus2.txt.gz \
  "https://ckdgen.imbi.uni-freiburg.de/files/Winkler2022/meta_egfr_dmstrat_stage1plus2.txt.gz"
curl "${CURL_OPTS[@]}" -o data/raw/ckdgen/Teumer2019_DATA_DESCRIPTION.txt \
  "https://ckdgen.imbi.uni-freiburg.de/files/Teumer2019/DATA_DESCRIPTION.txt"
curl "${CURL_OPTS[@]}" -o data/raw/ckdgen/Teumer2019_UACR_DM.txt.gz \
  "https://ckdgen.imbi.uni-freiburg.de/files/Teumer2019/formatted_20170020-UACR_DM-All-nstud_18-SumMac_400.tbl.rsid.gz"
curl "${CURL_OPTS[@]}" -o data/raw/ckdgen/Teumer2019_UACR_Overall.txt.gz \
  "https://ckdgen.imbi.uni-freiburg.de/files/Teumer2019/formatted_20170711-UACR_overall-ALL-nstud_27-sumMac_400.tbl.rsid.gz"

echo "=== [4/4] Zenodo 7768714 (LDSC LD Scores & 1000G GRCh38 Reference) ==="
curl "${CURL_OPTS[@]}" -o data/ref/ld_scores/1000G_Phase3_ldscores.tgz \
  "https://zenodo.org/records/7768714/files/1000G_Phase3_ldscores.tgz?download=1"
curl "${CURL_OPTS[@]}" -o data/ref/ld_scores/1000G_Phase3_weights_hm3_no_MHC.tgz \
  "https://zenodo.org/records/7768714/files/1000G_Phase3_weights_hm3_no_MHC.tgz?download=1"
curl "${CURL_OPTS[@]}" -o data/ref/ld_scores/1000G_Phase3_EAS_weights_hm3_no_MHC.tgz \
  "https://zenodo.org/records/7768714/files/1000G_Phase3_EAS_weights_hm3_no_MHC.tgz?download=1"
curl "${CURL_OPTS[@]}" -o data/ref/1kg_grch38/1000G_Phase3_EAS_plinkfiles.tgz \
  "https://zenodo.org/records/7768714/files/1000G_Phase3_EAS_plinkfiles.tgz?download=1"
curl "${CURL_OPTS[@]}" -o data/ref/1kg_grch38/GRCh38.tgz \
  "https://zenodo.org/records/7768714/files/GRCh38.tgz?download=1"

echo ""
echo "=== Remaining Manual / Agreement-Gated Downloads ==="
echo "  1. T2DGGI (Suzuki et al. 2024 EUR & EAS T2D): Accept terms on https://diagram-consortium.org/downloads.html"
echo "  2. Susztak Lab Kidney QTLs (Figshare browser download): https://data.susztaklab.com/Kidney_eQTL/download.php & Kidney_meQTL/Download.php"
echo "  3. BBJ eGFR (optional direct eGFR vs SCr GCST90018759): https://pheweb.jp/downloads"
echo "  4. GENIE / JDRF-DNCRI (Salem et al. 2019): https://t2d.hugeamp.org/"
echo "  5. KPMP / Wilson DKD snRNA-seq & snATAC-seq: https://atlas.kpmp.org/ & GEO (GSE131882/GSE195460)"
echo "  6. UKB-PPP / deCODE plasma pQTL: Synapse syn51364943 / decode.com/summarydata"
echo ""
echo "Run: python scripts/00_download/check_downloads.py to check readiness."
