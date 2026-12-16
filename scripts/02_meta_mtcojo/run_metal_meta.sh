#!/usr/bin/env bash
set -euo pipefail

# Stage 2a: Run inverse-variance weighted METAL meta-analysis across non-overlapping DKD cohorts
# and extract independent genome-wide significant loci (P < 5e-8, +/- 500 kb), separating MHC.

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${PROJECT_ROOT}"

METAL_BIN="${PROJECT_ROOT}/env/bin/metal"
MUNGED_DIR="${PROJECT_ROOT}/data/processed/munged"
META_DIR="${PROJECT_ROOT}/data/processed/mtcojo"
LOCI_DIR="${PROJECT_ROOT}/data/processed/loci"
mkdir -p "${META_DIR}" "${LOCI_DIR}"

if [[ ! -x "${METAL_BIN}" ]]; then
  echo "[ERROR] METAL binary not found at ${METAL_BIN}. Run env/install_r_and_cli_tools.sh." >&2
  exit 1
fi

EUR_FILE="${MUNGED_DIR}/DKD_EUR_FinnGenR13.tsv.gz"
EAS_FILE="${MUNGED_DIR}/DKD_EAS_BBJ.tsv.gz"
AFR_FILE="${MUNGED_DIR}/DKD_AFR_PanUKBB.tsv.gz"

METAL_CFG="${META_DIR}/metal_dkd_cross_ancestry.cfg"
cat > "${METAL_CFG}" << EOF
SCHEME STDERR
AVERAGEFREQ ON
MINMAXFREQ ON
TRACKPOSITIONS ON
CHROMOSOME CHR
POSITION BP
MARKER SNP
ALLELE A1 A2
FREQ EAF
EFFECT BETA
STDERR SE
PVALUE P
WEIGHT N

EOF

ADDED=0
for F in "${EUR_FILE}" "${EAS_FILE}" "${AFR_FILE}"; do
  if [[ -f "${F}" ]]; then
    echo "PROCESS ${F}" >> "${METAL_CFG}"
    ADDED=$((ADDED + 1))
  else
    echo "[INFO] Optional/missing cohort skipped in METAL: ${F}"
  fi
done

if [[ "${ADDED}" -lt 1 ]]; then
  echo "[ERROR] No munged cohort files found in ${MUNGED_DIR}." >&2
  exit 1
fi

cat >> "${METAL_CFG}" << EOF

OUTFILE ${META_DIR}/METAL_DKD_CROSS_ .tbl
ANALYZE HETEROGENEITY
QUIT
EOF

"${METAL_BIN}" "${METAL_CFG}" | tee "${PROJECT_ROOT}/logs/metal_dkd.log"
gzip -f "${META_DIR}/METAL_DKD_CROSS_1.tbl"

# Extract independent autosomal & MHC loci (P < 5e-8, merged within +/- 500 kb)
Rscript - "${META_DIR}/METAL_DKD_CROSS_1.tbl.gz" "${LOCI_DIR}" << 'EOF'
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
meta_path <- args[1]
loci_dir  <- args[2]

dt <- fread(meta_path)
setnames(dt, c("Chromosome", "Position", "MarkerName", "Allele1", "Allele2", "P-value"),
             c("CHR", "BP", "SNP", "A1", "A2", "P"), skip_absent = TRUE)
dt[, CHR := as.integer(CHR)]
dt[, BP := as.integer(BP)]
dt[, P := as.numeric(P)]

sig <- dt[!is.na(CHR) & CHR >= 1 & CHR <= 22 & !is.na(P) & P < 5e-8][order(CHR, BP)]
if (nrow(sig) == 0) {
  fwrite(data.table(locus_id=character(), chr=integer(), start=integer(), end=integer(),
                    lead_snp=character(), lead_bp=integer(), lead_p=numeric(), region_type=character()),
         file.path(loci_dir, "raw_meta_loci.tsv"), sep = "\t")
  fwrite(data.table(), file.path(loci_dir, "mhc_loci.tsv"), sep = "\t")
  message("No genome-wide significant loci found at P < 5e-8.")
  quit(save = "no", status = 0)
}

# Greedy 500 kb window merging
sig <- sig[order(P)]
loci_list <- list()
used <- rep(FALSE, nrow(sig))
half_win <- 500000L

for (i in seq_len(nrow(sig))) {
  if (used[i]) next
  c_i <- sig$CHR[i]
  bp_i <- sig$BP[i]
  in_win <- (!used) & (sig$CHR == c_i) & (abs(sig$BP - bp_i) <= half_win)
  used[in_win] <- TRUE
  s_bp <- max(1L, bp_i - half_win)
  e_bp <- bp_i + half_win
  is_mhc <- (c_i == 6L) & !(e_bp < 25000000L | s_bp > 34000000L)
  loci_list[[length(loci_list) + 1L]] <- data.table(
    locus_id = sprintf("chr%d_%d_%d", c_i, s_bp, e_bp),
    chr = c_i, start = s_bp, end = e_bp,
    lead_snp = sig$SNP[i], lead_bp = bp_i, lead_p = sig$P[i],
    region_type = ifelse(is_mhc, "MHC_EXCLUDE", "AUTOSOMAL")
  )
}

all_loci <- rbindlist(loci_list)[order(chr, start)]
fwrite(all_loci[region_type == "AUTOSOMAL"], file.path(loci_dir, "raw_meta_loci.tsv"), sep = "\t")
fwrite(all_loci[region_type == "MHC_EXCLUDE"], file.path(loci_dir, "mhc_loci.tsv"), sep = "\t")
message("Extracted ", sum(all_loci$region_type == "AUTOSOMAL"), " autosomal loci and ",
        sum(all_loci$region_type == "MHC_EXCLUDE"), " MHC loci (excluded from SuSiEx).")
EOF
