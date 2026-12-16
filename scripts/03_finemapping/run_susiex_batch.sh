#!/usr/bin/env bash
set -euo pipefail

# Stage 3b: Batch cross-ancestry SuSiEx and single-ancestry SuSiE fine-mapping across loci_list.tsv
# Automatically skips MHC loci, verifies plain-text inputs for SuSiEx, and uses N_eff.

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${PROJECT_ROOT}"

SUSIEX_BIN="${PROJECT_ROOT}/env/bin/SuSiEx"
LOCI_FILE="${PROJECT_ROOT}/data/processed/loci/loci_list.tsv"
MUNGED_DIR="${PROJECT_ROOT}/data/processed/munged"
LD_CACHE="${PROJECT_ROOT}/data/processed/ld_cache"
OUT_MULTI="${PROJECT_ROOT}/results/susiex"
OUT_SINGLE="${PROJECT_ROOT}/results/susie_single"
mkdir -p "${LD_CACHE}/plain_sst" "${OUT_MULTI}" "${OUT_SINGLE}" "${PROJECT_ROOT}/logs"

if [[ ! -x "${SUSIEX_BIN}" ]]; then
  echo "[ERROR] SuSiEx not found at ${SUSIEX_BIN}. Run env/install_r_and_cli_tools.sh." >&2
  exit 1
fi
if [[ ! -f "${LOCI_FILE}" ]]; then
  echo "[ERROR] Loci file missing: ${LOCI_FILE}. Run Stage 2 first." >&2
  exit 1
fi

# Cohort inputs (prefer post-mtCOJO or munged GRCh38 standardized 10-column files)
# Column order from munge_sumstats.R:
# 1:CHR 2:SNP 3:BP 4:A1 5:A2 6:EAF 7:BETA 8:SE 9:P 10:N
EUR_GZ="${MUNGED_DIR}/DKD_EUR_FinnGenR13.tsv.gz"
EAS_GZ="${MUNGED_DIR}/eGFR_EAS_BBJ.tsv.gz"   # High-power EAS renal anchor (or DKD_EAS_BBJ.tsv.gz)
AFR_GZ="${MUNGED_DIR}/DKD_AFR_PanUKBB.tsv.gz"

REF_EUR="${PROJECT_ROOT}/data/ref/1kg_grch38/1KG_EUR_GRCh38"
REF_EAS="${PROJECT_ROOT}/data/ref/1kg_grch38/1KG_EAS_GRCh38"
REF_AFR="${PROJECT_ROOT}/data/ref/1kg_grch38/1KG_AFR_GRCh38"

# SuSiEx C++ binary expects uncompressed plain-text --sst_file
prepare_plain_sst() {
  local GZ_PATH="$1"
  local OUT_TXT="$2"
  if [[ -f "${GZ_PATH}" && ! -f "${OUT_TXT}" ]]; then
    gzip -dc "${GZ_PATH}" > "${OUT_TXT}"
  fi
}

get_median_n() {
  local TXT_PATH="$1"
  awk 'NR==2 {print int($10); exit}' "${TXT_PATH}"
}

EUR_TXT="${LD_CACHE}/plain_sst/EUR.tsv"
EAS_TXT="${LD_CACHE}/plain_sst/EAS.tsv"
AFR_TXT="${LD_CACHE}/plain_sst/AFR.tsv"

prepare_plain_sst "${EUR_GZ}" "${EUR_TXT}"
prepare_plain_sst "${EAS_GZ}" "${EAS_TXT}"
prepare_plain_sst "${AFR_GZ}" "${AFR_TXT}"

# Build comma-separated ancestry arguments dynamically from available cohorts
SST_LIST=()
N_LIST=()
REF_LIST=()
ANC_LABELS=()

if [[ -f "${EUR_TXT}" && -f "${REF_EUR}.bed" ]]; then
  SST_LIST+=("${EUR_TXT}")
  N_LIST+=("$(get_median_n "${EUR_TXT}")")
  REF_LIST+=("${REF_EUR}")
  ANC_LABELS+=("EUR")
fi
if [[ -f "${EAS_TXT}" && -f "${REF_EAS}.bed" ]]; then
  SST_LIST+=("${EAS_TXT}")
  N_LIST+=("$(get_median_n "${EAS_TXT}")")
  REF_LIST+=("${REF_EAS}")
  ANC_LABELS+=("EAS")
fi
if [[ -f "${AFR_TXT}" && -f "${REF_AFR}.bed" ]]; then
  SST_LIST+=("${AFR_TXT}")
  N_LIST+=("$(get_median_n "${AFR_TXT}")")
  REF_LIST+=("${REF_AFR}")
  ANC_LABELS+=("AFR")
fi

if [[ "${#SST_LIST[@]}" -lt 2 ]]; then
  echo "[ERROR] Cross-ancestry SuSiEx requires >=2 available ancestry cohorts + LD panels." >&2
  exit 1
fi

join_by() { local IFS="$1"; shift; echo "$*"; }

SST_ARG="$(join_by , "${SST_LIST[@]}")"
N_ARG="$(join_by , "${N_LIST[@]}")"
REF_ARG="$(join_by , "${REF_LIST[@]}")"
NCOL="${#SST_LIST[@]}"
COL_ONES="$(yes 1 | head -n "${NCOL}" | paste -sd, -)"
COL_TWOS="$(yes 2 | head -n "${NCOL}" | paste -sd, -)"
COL_THREES="$(yes 3 | head -n "${NCOL}" | paste -sd, -)"
COL_FOURS="$(yes 4 | head -n "${NCOL}" | paste -sd, -)"
COL_FIVES="$(yes 5 | head -n "${NCOL}" | paste -sd, -)"
COL_SEVENS="$(yes 7 | head -n "${NCOL}" | paste -sd, -)"
COL_EIGHTS="$(yes 8 | head -n "${NCOL}" | paste -sd, -)"
COL_NINES="$(yes 9 | head -n "${NCOL}" | paste -sd, -)"

export PROJECT_ROOT SUSIEX_BIN LD_CACHE OUT_MULTI OUT_SINGLE
export SST_ARG N_ARG REF_ARG COL_ONES COL_TWOS COL_THREES COL_FOURS COL_FIVES COL_SEVENS COL_EIGHTS COL_NINES
export EUR_TXT REF_EUR

run_one_locus() {
  local LOCUS_ID="$1"
  local CHR="$2"
  local START="$3"
  local END="$4"
  local REGION_TYPE="$5"

  if [[ "${REGION_TYPE}" == "MHC_EXCLUDE" ]]; then
    echo "[SKIP-MHC] ${LOCUS_ID}"
    return
  fi

  # Build LD file prefixes matching ANC_LABELS order
  local LD_FILES=""
  for IDX in $(seq 1 "$(echo "${SST_ARG}" | tr ',' '\n' | wc -l)"); do
    local PFX="${LD_CACHE}/${LOCUS_ID}_pop${IDX}"
    LD_FILES="${LD_FILES:+${LD_FILES},}${PFX}"
  done

  echo "[SuSiEx-Multi] Running ${LOCUS_ID} (chr${CHR}:${START}-${END})"
  "${SUSIEX_BIN}" \
    --sst_file="${SST_ARG}" \
    --n_gwas="${N_ARG}" \
    --ref_file="${REF_ARG}" \
    --ld_file="${LD_FILES}" \
    --chr="${CHR}" \
    --bp="${START},${END}" \
    --chr_col="${COL_ONES}" \
    --snp_col="${COL_TWOS}" \
    --bp_col="${COL_THREES}" \
    --a1_col="${COL_FOURS}" \
    --a2_col="${COL_FIVES}" \
    --eff_col="${COL_SEVENS}" \
    --se_col="${COL_EIGHTS}" \
    --pval_col="${COL_NINES}" \
    --level=0.95 \
    --n_sig=5 \
    --pval_thresh=1e-5 \
    --maf_thresh=0.005 \
    --out_dir="${OUT_MULTI}" \
    --out_name="${LOCUS_ID}" \
    > "${PROJECT_ROOT}/logs/susiex_${LOCUS_ID}.log" 2>&1

  # Apples-to-apples single-ancestry (EUR) baseline run for Figure 2a comparison
  if [[ -n "${EUR_TXT:-}" && -f "${EUR_TXT}" ]]; then
    echo "[SuSiE-EUR] Running baseline ${LOCUS_ID}"
    local EUR_N
    EUR_N="$(awk 'NR==2 {print int($10); exit}' "${EUR_TXT}")"
    "${SUSIEX_BIN}" \
      --sst_file="${EUR_TXT}" \
      --n_gwas="${EUR_N}" \
      --ref_file="${REF_EUR}" \
      --ld_file="${LD_CACHE}/${LOCUS_ID}_pop1" \
      --chr="${CHR}" \
      --bp="${START},${END}" \
      --chr_col=1 --snp_col=2 --bp_col=3 \
      --a1_col=4 --a2_col=5 --eff_col=7 --se_col=8 --pval_col=9 \
      --level=0.95 --n_sig=5 --pval_thresh=1e-5 --maf_thresh=0.005 \
      --out_dir="${OUT_SINGLE}" \
      --out_name="${LOCUS_ID}_EUR" \
      > "${PROJECT_ROOT}/logs/susie_eur_${LOCUS_ID}.log" 2>&1
  fi
}

export -f run_one_locus

# Read loci_list.tsv (skip header) and run up to 4 loci in parallel
awk -F'\t' 'NR>1 {print $1, $2, $3, $4, $8}' "${LOCI_FILE}" | \
  xargs -P 4 -n 5 bash -c 'run_one_locus "$1" "$2" "$3" "$4" "$5"' _

echo "All loci fine-mapping runs completed. Run summarize_finemapping.R next."
