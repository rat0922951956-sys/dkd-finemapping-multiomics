#!/usr/bin/env bash
set -euo pipefail

# Stage 2b: GCTA-mtCOJO conditioning of DKD GWAS on ancestry-matched T2D GWAS (T2DGGI)
# Outputs T2D-adjusted .mtcojo.cma files & re-formatted 10-col TSVs for downstream SuSiEx / classification.

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${PROJECT_ROOT}"

GCTA_BIN="${PROJECT_ROOT}/env/bin/gcta64"
MUNGED_DIR="${PROJECT_ROOT}/data/processed/munged"
MTCOJO_DIR="${PROJECT_ROOT}/data/processed/mtcojo"
mkdir -p "${MTCOJO_DIR}"

if [[ ! -x "${GCTA_BIN}" ]]; then
  echo "[ERROR] gcta64 not found at ${GCTA_BIN}. Run env/install_r_and_cli_tools.sh." >&2
  exit 1
fi

run_mtcojo_ancestry() {
  local ANC="$1"
  local DKD_MA="$2"
  local T2D_MA="$3"
  local BFILE="$4"
  local LD_CHR_DIR="$5"

  if [[ ! -f "${DKD_MA}" || ! -f "${T2D_MA}" ]]; then
    echo "[SKIP] Missing DKD or T2D .ma file for ${ANC} (${DKD_MA}, ${T2D_MA})."
    return
  fi
  if [[ ! -f "${BFILE}.bed" ]]; then
    echo "[SKIP] Missing PLINK LD panel ${BFILE}.bed for ${ANC}."
    return
  fi

  local LIST_FILE="${MTCOJO_DIR}/mtcojo_${ANC}_list.txt"
  local OUT_PREFIX="${MTCOJO_DIR}/DKD_${ANC}_cond_T2D"

  cat > "${LIST_FILE}" << EOF
DKD_${ANC} ${DKD_MA}
T2D_${ANC} ${T2D_MA}
EOF

  echo "Running GCTA-mtCOJO for ${ANC}..."
  "${GCTA_BIN}" \
    --bfile "${BFILE}" \
    --mtcojo-file "${LIST_FILE}" \
    --ref-ld-chr "${LD_CHR_DIR}" \
    --w-ld-chr "${LD_CHR_DIR}" \
    --mtcojo-bxy 0.05 \
    --out "${OUT_PREFIX}" | tee "${PROJECT_ROOT}/logs/mtcojo_${ANC}.log"

  echo "Finished mtCOJO for ${ANC}: ${OUT_PREFIX}.mtcojo.cma"
}

run_mtcojo_ancestry \
  "EUR" \
  "${MUNGED_DIR}/DKD_EUR_FinnGenR13.ma" \
  "${MUNGED_DIR}/T2D_EUR.ma" \
  "${PROJECT_ROOT}/data/ref/1kg_grch38/1KG_EUR_GRCh38" \
  "${PROJECT_ROOT}/data/ref/ld_scores/eur_w_ld_chr/"

run_mtcojo_ancestry \
  "EAS" \
  "${MUNGED_DIR}/DKD_EAS_BBJ.ma" \
  "${MUNGED_DIR}/T2D_EAS.ma" \
  "${PROJECT_ROOT}/data/ref/1kg_grch38/1KG_EAS_GRCh38" \
  "${PROJECT_ROOT}/data/ref/ld_scores/eas_w_ld_chr/"
