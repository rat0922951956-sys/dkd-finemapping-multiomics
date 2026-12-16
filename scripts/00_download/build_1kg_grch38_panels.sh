#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PLINK2="${PROJECT_ROOT}/env/bin/plink2"
LIFTOVER="${PROJECT_ROOT}/env/bin/liftOver"
CHAIN="${PROJECT_ROOT}/data/ref/chain_files/hg19ToHg38.over.chain.gz"
REF_DIR="${PROJECT_ROOT}/data/ref/1kg_grch38"
WORK="/tmp/1kg_build_$$"
mkdir -p "${WORK}/eur" "${WORK}/eas"
trap 'rm -rf "${WORK}"' EXIT

echo "=== [1/2] Building 1KG_EUR_GRCh38 (sorted, biallelic, MAF>=0.005) ==="
tar -xzf "${REF_DIR}/GRCh38/plink_files.tgz" -C "${WORK}/eur"
: > "${WORK}/eur/merge_list.txt"
for c in $(seq 1 22); do
  PFX="${WORK}/eur/plink_files/1000G.EUR.hg38.${c}"
  "${PLINK2}" --bfile "${PFX}" \
    --snps-only just-acgt --max-alleles 2 --maf 0.005 --rm-dup exclude-all \
    --sort-vars --make-pgen --out "${WORK}/eur/chr${c}_p" --threads 8 --silent
  "${PLINK2}" --pfile "${WORK}/eur/chr${c}_p" \
    --make-bed --out "${WORK}/eur/chr${c}" --threads 8 --silent
  echo "${WORK}/eur/chr${c}" >> "${WORK}/eur/merge_list.txt"
done
"${PLINK2}" --pmerge-list "${WORK}/eur/merge_list.txt" bfile \
  --make-bed --out "${WORK}/1KG_EUR_GRCh38" --threads 8 --silent
cp "${WORK}/1KG_EUR_GRCh38.bed" "${WORK}/1KG_EUR_GRCh38.bim" "${WORK}/1KG_EUR_GRCh38.fam" "${REF_DIR}/"
rm -rf "${WORK}/eur"
echo "1KG_EUR_GRCh38 SNPs: $(wc -l < "${REF_DIR}/1KG_EUR_GRCh38.bim"), samples: $(wc -l < "${REF_DIR}/1KG_EUR_GRCh38.fam")"

echo "=== [2/2] Building 1KG_EAS_GRCh38 (liftOver hg19->hg38, sorted, biallelic, MAF>=0.005) ==="
tar -xzf "${REF_DIR}/1000G_Phase3_EAS_plinkfiles.tgz" -C "${WORK}/eas"
: > "${WORK}/eas/merge_list.txt"
for c in $(seq 1 22); do
  PFX="${WORK}/eas/1000G_Phase3_EAS_plinkfiles/1000G.EAS.QC.${c}"
  awk '{print "chr"$1"\t"($4-1)"\t"$4"\t"$2}' "${PFX}.bim" > "${WORK}/eas/chr${c}_hg19.bed"
  "${LIFTOVER}" "${WORK}/eas/chr${c}_hg19.bed" "${CHAIN}" "${WORK}/eas/chr${c}_hg38.bed" "${WORK}/eas/chr${c}_unmapped.bed" >/dev/null 2>&1 || true
  awk -v chr="chr${c}" '$1 == chr {print $4"\t"$3}' "${WORK}/eas/chr${c}_hg38.bed" | sort -u -k1,1 > "${WORK}/eas/chr${c}_map.txt"
  cut -f1 "${WORK}/eas/chr${c}_map.txt" > "${WORK}/eas/chr${c}_keep.txt"
  "${PLINK2}" --bfile "${PFX}" \
    --extract "${WORK}/eas/chr${c}_keep.txt" \
    --update-map "${WORK}/eas/chr${c}_map.txt" 2 1 \
    --sort-vars --snps-only just-acgt --max-alleles 2 --maf 0.005 --rm-dup exclude-all \
    --make-pgen --out "${WORK}/eas/chr${c}_p" --threads 8 --silent
  "${PLINK2}" --pfile "${WORK}/eas/chr${c}_p" \
    --make-bed --out "${WORK}/eas/chr${c}" --threads 8 --silent
  echo "${WORK}/eas/chr${c}" >> "${WORK}/eas/merge_list.txt"
done
"${PLINK2}" --pmerge-list "${WORK}/eas/merge_list.txt" bfile \
  --make-bed --out "${WORK}/1KG_EAS_GRCh38" --threads 8 --silent
cp "${WORK}/1KG_EAS_GRCh38.bed" "${WORK}/1KG_EAS_GRCh38.bim" "${WORK}/1KG_EAS_GRCh38.fam" "${REF_DIR}/"
echo "1KG_EAS_GRCh38 SNPs: $(wc -l < "${REF_DIR}/1KG_EAS_GRCh38.bim"), samples: $(wc -l < "${REF_DIR}/1KG_EAS_GRCh38.fam")"
