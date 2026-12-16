#!/usr/bin/env bash
set -euo pipefail

# Stage 1b: Check pairwise sample overlap across cohorts via LDSC genetic covariance intercept.
# Run inside an LDSC-compatible Python environment (e.g., conda activate ldsc) with EUR/EAS LD scores.

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${PROJECT_ROOT}"

LDSC_DIR="${PROJECT_ROOT}/env/ldsc"
MUNGED_DIR="${PROJECT_ROOT}/data/processed/munged"
LD_EUR="${PROJECT_ROOT}/data/ref/ld_scores/eur_w_ld_chr/"
HM3_SNPLIST="${PROJECT_ROOT}/data/ref/ld_scores/w_hm3.snplist"
OUT_DIR="${PROJECT_ROOT}/results/tables"
mkdir -p "${OUT_DIR}" "${MUNGED_DIR}/ldsc_tmp"

if [[ ! -f "${LDSC_DIR}/munge_sumstats.py" ]]; then
  echo "[ERROR] LDSC not found at ${LDSC_DIR}. Run env/install_r_and_cli_tools.sh first." >&2
  exit 1
fi

if [[ ! -f "${HM3_SNPLIST}" || ! -d "${LD_EUR}" ]]; then
  echo "[ERROR] Missing HapMap3 snplist or EUR LD scores in data/ref/ld_scores/." >&2
  exit 1
fi

# Convert standardized GWAS files to LDSC .sumstats.gz
COHORTS=(
  "DKD_EUR_FinnGenR13"
  "DKD_EUR_GENIE"
  "eGFR_DM_CKDGen"
  "T2D_EUR"
)

for C in "${COHORTS[@]}"; do
  IN_FILE="${MUNGED_DIR}/${C}.tsv.gz"
  if [[ -f "${IN_FILE}" ]]; then
    echo "Munging ${C} for LDSC..."
    python "${LDSC_DIR}/munge_sumstats.py" \
      --sumstats "${IN_FILE}" \
      --snp SNP --a1 A1 --a2 A2 --p P --signed-sumstats BETA,0 --N-col N \
      --merge-alleles "${HM3_SNPLIST}" \
      --out "${MUNGED_DIR}/ldsc_tmp/${C}"
  else
    echo "[SKIP] Missing ${IN_FILE}"
  fi
done

# Compute pairwise genetic covariance intercepts (flag if gcov_int >> 0, e.g., FinnGen vs GENIE)
OUT_TSV="${OUT_DIR}/ldsc_overlap_intercepts.tsv"
echo -e "trait1\ttrait2\trg\tse\tz\tp\tgcov_int\tgcov_int_se\toverlap_flag" > "${OUT_TSV}"

run_rg_pair() {
  local T1="$1"
  local T2="$2"
  local F1="${MUNGED_DIR}/ldsc_tmp/${T1}.sumstats.gz"
  local F2="${MUNGED_DIR}/ldsc_tmp/${T2}.sumstats.gz"
  if [[ ! -f "${F1}" || ! -f "${F2}" ]]; then
    return
  fi
  local PREFIX="${MUNGED_DIR}/ldsc_tmp/rg_${T1}_vs_${T2}"
  python "${LDSC_DIR}/ldsc.py" \
    --rg "${F1},${F2}" \
    --ref-ld-chr "${LD_EUR}" \
    --w-ld-chr "${LD_EUR}" \
    --out "${PREFIX}"

  awk -v t1="${T1}" -v t2="${T2}" '
    /^p1[ \t]+p2/ { getline; rg=$3; se=$4; z=$5; p=$6; gcov=$11; gcov_se=$12;
      flag = (sqrt(gcov*gcov) > 0.05) ? "CHECK_OVERLAP" : "OK_LOW_OVERLAP";
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", t1, t2, rg, se, z, p, gcov, gcov_se, flag
    }' "${PREFIX}.log" >> "${OUT_TSV}"
}

run_rg_pair "DKD_EUR_FinnGenR13" "DKD_EUR_GENIE"
run_rg_pair "DKD_EUR_FinnGenR13" "eGFR_DM_CKDGen"
run_rg_pair "DKD_EUR_FinnGenR13" "T2D_EUR"
run_rg_pair "DKD_EUR_GENIE" "eGFR_DM_CKDGen"

echo "Overlap report saved to: ${OUT_TSV}"
