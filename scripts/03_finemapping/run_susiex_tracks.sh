#!/usr/bin/env bash
set -euo pipefail

# Stage 3b: Zero-Overlap Multi-Track SuSiEx Fine-Mapping across loci_list.tsv
# Stages plain-text sumstats and 1KG_GRCh38 PLINK panels in /tmp for fast WSL2 ext4 I/O.
#
# Tracks:
#   Track A (Clinical DKD Cross-Ancestry, 0% overlap): DKD_EUR_FinnGenR13 + DKD_EAS_BBJ -> results/susiex_trackA/
#     + Single-ancestry baseline: DKD_EUR_FinnGenR13 -> results/susie_single_eur_dkd/
#   Track B (High-Power Renal Anchor Cross-Ancestry, 0% overlap): DKD_EUR_FinnGenR13 + eGFRproxy_EAS_BBJ -> results/susiex_trackB/
#     + DM-UACR Renal Anchor (on DM_UACR_GWS loci): UACR_DM_CKDGen + eGFRproxy_EAS_BBJ -> results/susiex_trackB_uacr/
#   Track C (DM-eGFR Single-Pop Fine-Mapping, no BBJ duplication): eGFR_DM_CKDGen (1KG_EUR_GRCh38) -> results/susie_dm_egfr/

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
LOCI_FILE="${PROJECT_ROOT}/data/processed/loci/loci_list.tsv"
MUNGED_DIR="${PROJECT_ROOT}/data/processed/munged"
REF_DIR="${PROJECT_ROOT}/data/ref/1kg_grch38"
SUSIEX_BIN="${PROJECT_ROOT}/env/bin/SuSiEx"
PLINK1_BIN="${PROJECT_ROOT}/env/bin/plink"

WORK="/tmp/susiex_work_$$"
mkdir -p "${WORK}/sst" "${WORK}/ld" "${WORK}/out_trackA" "${WORK}/out_single_eur" "${WORK}/out_trackB" "${WORK}/out_trackB_uacr" "${WORK}/out_dm_egfr"
trap 'rm -rf "${WORK}"' EXIT

mkdir -p "${PROJECT_ROOT}/results/susiex_trackA" \
         "${PROJECT_ROOT}/results/susie_single_eur_dkd" \
         "${PROJECT_ROOT}/results/susiex_trackB" \
         "${PROJECT_ROOT}/results/susiex_trackB_uacr" \
         "${PROJECT_ROOT}/results/susie_dm_egfr" \
         "${PROJECT_ROOT}/logs"

echo "=== Staging binaries, LD panels, and plain-text sumstats in ${WORK} ==="
cp "${SUSIEX_BIN}" "${WORK}/SuSiEx"
cp "${PLINK1_BIN}" "${WORK}/plink"
chmod +x "${WORK}/SuSiEx" "${WORK}/plink"

cp "${REF_DIR}/1KG_EUR_GRCh38.bed" "${REF_DIR}/1KG_EUR_GRCh38.bim" "${REF_DIR}/1KG_EUR_GRCh38.fam" "${WORK}/"
cp "${REF_DIR}/1KG_EAS_GRCh38.bed" "${REF_DIR}/1KG_EAS_GRCh38.bim" "${REF_DIR}/1KG_EAS_GRCh38.fam" "${WORK}/"

gzip -dc "${MUNGED_DIR}/DKD_EUR_FinnGenR13.tsv.gz" > "${WORK}/sst/DKD_EUR.tsv"
gzip -dc "${MUNGED_DIR}/DKD_EAS_BBJ.tsv.gz" > "${WORK}/sst/DKD_EAS.tsv"
gzip -dc "${MUNGED_DIR}/eGFRproxy_EAS_BBJ.tsv.gz" > "${WORK}/sst/eGFRproxy_EAS.tsv"
gzip -dc "${MUNGED_DIR}/eGFR_DM_CKDGen.tsv.gz" > "${WORK}/sst/eGFR_DM.tsv"
gzip -dc "${MUNGED_DIR}/UACR_DM_CKDGen.tsv.gz" > "${WORK}/sst/UACR_DM.tsv"

N_DKD_EUR="$(awk 'NR==2 {print int($10); exit}' "${WORK}/sst/DKD_EUR.tsv")"
N_DKD_EAS="$(awk 'NR==2 {print int($10); exit}' "${WORK}/sst/DKD_EAS.tsv")"
N_EGFR_EAS="$(awk 'NR==2 {print int($10); exit}' "${WORK}/sst/eGFRproxy_EAS.tsv")"
N_EGFR_DM="$(awk 'NR==2 {print int($10); exit}' "${WORK}/sst/eGFR_DM.tsv")"
N_UACR_DM="$(awk 'NR==2 {print int($10); exit}' "${WORK}/sst/UACR_DM.tsv")"

echo "Effective/Sample Sizes: DKD_EUR=${N_DKD_EUR}, DKD_EAS=${N_DKD_EAS}, eGFRproxy_EAS=${N_EGFR_EAS}, eGFR_DM=${N_EGFR_DM}, UACR_DM=${N_UACR_DM}"

export WORK PROJECT_ROOT N_DKD_EUR N_DKD_EAS N_EGFR_EAS N_EGFR_DM N_UACR_DM

run_locus() {
  local LID="$1"
  local CHR="$2"
  local START="$3"
  local END="$4"
  local RTYPE="$5"
  local SRCS="$6"

  if [[ "${RTYPE}" == "MHC_EXCLUDE" ]]; then
    return
  fi

  # Track A: Clinical DKD EUR + EAS (run on Clinical_DKD loci or all loci for comparison)
  "${WORK}/SuSiEx" \
    --sst_file="${WORK}/sst/DKD_EUR.tsv,${WORK}/sst/DKD_EAS.tsv" \
    --n_gwas="${N_DKD_EUR},${N_DKD_EAS}" \
    --ref_file="${WORK}/1KG_EUR_GRCh38,${WORK}/1KG_EAS_GRCh38" \
    --ld_file="${WORK}/ld/${LID}_trA_eur,${WORK}/ld/${LID}_trA_eas" \
    --chr="${CHR}" --bp="${START},${END}" \
    --chr_col=1,1 --snp_col=2,2 --bp_col=3,3 --a1_col=4,4 --a2_col=5,5 \
    --eff_col=7,7 --se_col=8,8 --pval_col=9,9 \
    --plink="${WORK}/plink" --maf=0.005 --level=0.95 --n_sig=5 --pval_thresh=1e-5 --mult-step=True --threads=2 \
    --out_dir="${WORK}/out_trackA" --out_name="${LID}" \
    > "${PROJECT_ROOT}/logs/susiex_trackA_${LID}.log" 2>&1 || true

  # Single-ancestry EUR Clinical DKD baseline
  "${WORK}/SuSiEx" \
    --sst_file="${WORK}/sst/DKD_EUR.tsv" \
    --n_gwas="${N_DKD_EUR}" \
    --ref_file="${WORK}/1KG_EUR_GRCh38" \
    --ld_file="${WORK}/ld/${LID}_trA_eur" \
    --chr="${CHR}" --bp="${START},${END}" \
    --chr_col=1 --snp_col=2 --bp_col=3 --a1_col=4 --a2_col=5 \
    --eff_col=7 --se_col=8 --pval_col=9 \
    --plink="${WORK}/plink" --maf=0.005 --level=0.95 --n_sig=5 --pval_thresh=1e-5 --mult-step=True --threads=2 \
    --out_dir="${WORK}/out_single_eur" --out_name="${LID}_EUR" \
    > "${PROJECT_ROOT}/logs/susie_single_eur_${LID}.log" 2>&1 || true

  # Track B: High-Power Renal Anchor (FinnGen EUR DKD + BBJ eGFRproxy EAS, 0% overlap)
  "${WORK}/SuSiEx" \
    --sst_file="${WORK}/sst/DKD_EUR.tsv,${WORK}/sst/eGFRproxy_EAS.tsv" \
    --n_gwas="${N_DKD_EUR},${N_EGFR_EAS}" \
    --ref_file="${WORK}/1KG_EUR_GRCh38,${WORK}/1KG_EAS_GRCh38" \
    --ld_file="${WORK}/ld/${LID}_trA_eur,${WORK}/ld/${LID}_trA_eas" \
    --chr="${CHR}" --bp="${START},${END}" \
    --chr_col=1,1 --snp_col=2,2 --bp_col=3,3 --a1_col=4,4 --a2_col=5,5 \
    --eff_col=7,7 --se_col=8,8 --pval_col=9,9 \
    --plink="${WORK}/plink" --maf=0.005 --level=0.95 --n_sig=5 --pval_thresh=1e-5 --mult-step=True --threads=2 \
    --out_dir="${WORK}/out_trackB" --out_name="${LID}" \
    > "${PROJECT_ROOT}/logs/susiex_trackB_${LID}.log" 2>&1 || true

  # Track B-UACR (if DM_UACR_GWS): Teumer 2019 DM-UACR (no BBJ) + BBJ eGFRproxy EAS
  if [[ "${SRCS}" == *"DM_UACR_GWS"* ]]; then
    "${WORK}/SuSiEx" \
      --sst_file="${WORK}/sst/UACR_DM.tsv,${WORK}/sst/eGFRproxy_EAS.tsv" \
      --n_gwas="${N_UACR_DM},${N_EGFR_EAS}" \
      --ref_file="${WORK}/1KG_EUR_GRCh38,${WORK}/1KG_EAS_GRCh38" \
      --ld_file="${WORK}/ld/${LID}_trA_eur,${WORK}/ld/${LID}_trA_eas" \
      --chr="${CHR}" --bp="${START},${END}" \
      --chr_col=1,1 --snp_col=2,2 --bp_col=3,3 --a1_col=4,4 --a2_col=5,5 \
      --eff_col=7,7 --se_col=8,8 --pval_col=9,9 \
      --plink="${WORK}/plink" --maf=0.005 --level=0.95 --n_sig=5 --pval_thresh=1e-5 --mult-step=True --threads=2 \
      --out_dir="${WORK}/out_trackB_uacr" --out_name="${LID}" \
      > "${PROJECT_ROOT}/logs/susiex_trackB_uacr_${LID}.log" 2>&1 || true
  fi

  # Track C: DM-eGFR Single-Pop Fine-Mapping (no BBJ duplication)
  "${WORK}/SuSiEx" \
    --sst_file="${WORK}/sst/eGFR_DM.tsv" \
    --n_gwas="${N_EGFR_DM}" \
    --ref_file="${WORK}/1KG_EUR_GRCh38" \
    --ld_file="${WORK}/ld/${LID}_trA_eur" \
    --chr="${CHR}" --bp="${START},${END}" \
    --chr_col=1 --snp_col=2 --bp_col=3 --a1_col=4 --a2_col=5 \
    --eff_col=7 --se_col=8 --pval_col=9 \
    --plink="${WORK}/plink" --maf=0.005 --level=0.95 --n_sig=5 --pval_thresh=1e-5 --mult-step=True --threads=2 \
    --out_dir="${WORK}/out_dm_egfr" --out_name="${LID}" \
    > "${PROJECT_ROOT}/logs/susie_dm_egfr_${LID}.log" 2>&1 || true

  # Clean per-locus LD matrix cache immediately to keep /tmp lean
  rm -f "${WORK}/ld/${LID}_trA_eur"* "${WORK}/ld/${LID}_trA_eas"*
  echo "[DONE] ${LID}"
}

export -f run_locus

echo "=== Running SuSiEx across all loci in ${LOCI_FILE} (2 parallel jobs) ==="
awk -F'\t' 'NR>1 {print $1, $2, $3, $4, $8, $9}' "${LOCI_FILE}" | \
  xargs -P 2 -n 6 bash -c 'run_locus "$1" "$2" "$3" "$4" "$5" "$6"' _

echo "=== Copying results back to project results/ ==="
cp -r "${WORK}/out_trackA/." "${PROJECT_ROOT}/results/susiex_trackA/" || true
cp -r "${WORK}/out_single_eur/." "${PROJECT_ROOT}/results/susie_single_eur_dkd/" || true
cp -r "${WORK}/out_trackB/." "${PROJECT_ROOT}/results/susiex_trackB/" || true
cp -r "${WORK}/out_trackB_uacr/." "${PROJECT_ROOT}/results/susiex_trackB_uacr/" || true
cp -r "${WORK}/out_dm_egfr/." "${PROJECT_ROOT}/results/susie_dm_egfr/" || true
echo "=== All SuSiEx tracks completed! ==="
