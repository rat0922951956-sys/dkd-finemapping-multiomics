#!/usr/bin/env bash
set -euo pipefail

# Install SuSiEx, GCTA, METAL, LDSC, and required CRAN/Bioconductor R packages
# Run inside: conda activate dkd_finemap

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BIN_DIR="${PROJECT_ROOT}/env/bin"
SRC_DIR="${PROJECT_ROOT}/env/src"
mkdir -p "${BIN_DIR}" "${SRC_DIR}"

echo "=== [1/4] Building SuSiEx from GitHub ==="
if [[ ! -x "${BIN_DIR}/SuSiEx" ]]; then
  rm -rf "${SRC_DIR}/SuSiEx"
  git clone --depth 1 https://github.com/getian107/SuSiEx.git "${SRC_DIR}/SuSiEx"
  # Use prebuilt binary if compatible, otherwise compile from src
  if [[ -f "${SRC_DIR}/SuSiEx/bin/SuSiEx" ]]; then
    cp "${SRC_DIR}/SuSiEx/bin/SuSiEx" "${BIN_DIR}/SuSiEx"
  elif [[ -d "${SRC_DIR}/SuSiEx/src" ]]; then
    make -C "${SRC_DIR}/SuSiEx/src" -j4
    cp "${SRC_DIR}/SuSiEx/src/SuSiEx" "${BIN_DIR}/SuSiEx"
  fi
  chmod +x "${BIN_DIR}/SuSiEx"
fi
echo "SuSiEx path: ${BIN_DIR}/SuSiEx"

echo "=== [2/4] Downloading GCTA64 ==="
if [[ ! -x "${BIN_DIR}/gcta64" ]]; then
  GCTA_VER="1.94.1"
  wget -q -O "${SRC_DIR}/gcta.zip" \
    "https://yanglab.westlake.edu.cn/software/gcta/bin/gcta-${GCTA_VER}-linux-kernel-3-x86_64.zip"
  unzip -o -q "${SRC_DIR}/gcta.zip" -d "${SRC_DIR}/"
  cp "${SRC_DIR}/gcta-${GCTA_VER}-linux-kernel-3-x86_64/gcta-${GCTA_VER}" "${BIN_DIR}/gcta64"
  chmod +x "${BIN_DIR}/gcta64"
fi
echo "GCTA64 path: ${BIN_DIR}/gcta64"

echo "=== [3/4] Installing METAL & LDSC ==="
if [[ ! -x "${BIN_DIR}/metal" ]]; then
  wget -q -O "${SRC_DIR}/metal.tar.gz" \
    "https://github.com/statgen/METAL/archive/refs/tags/2020-05-05.tar.gz"
  tar -xzf "${SRC_DIR}/metal.tar.gz" -C "${SRC_DIR}/"
  mkdir -p "${SRC_DIR}/METAL-2020-05-05/build"
  cmake -S "${SRC_DIR}/METAL-2020-05-05" -B "${SRC_DIR}/METAL-2020-05-05/build" -DCMAKE_BUILD_TYPE=Release
  cmake --build "${SRC_DIR}/METAL-2020-05-05/build" -j4
  cp "${SRC_DIR}/METAL-2020-05-05/build/metal/metal" "${BIN_DIR}/metal"
  chmod +x "${BIN_DIR}/metal"
fi

if [[ ! -d "${PROJECT_ROOT}/env/ldsc" ]]; then
  git clone --depth 1 https://github.com/bulik/ldsc.git "${PROJECT_ROOT}/env/ldsc"
  echo "Note: LDSC uses Python 2.7/legacy env or mamba create -n ldsc -f env/ldsc/environment.yml."
fi

echo "=== [4/4] Installing CRAN & Bioconductor R packages ==="
Rscript - << 'EOF'
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran_pkgs <- c("susieR", "coloc", "remotes", "BiocManager", "data.table", "yaml", "optparse", "ggplot2")
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

bioc_pkgs <- c(
  "MungeSumstats",
  "SNPlocs.Hsapiens.dbSNP155.GRCh38",
  "BSgenome.Hsapiens.UCSC.hg38",
  "SNPlocs.Hsapiens.dbSNP155.GRCh37",
  "BSgenome.Hsapiens.UCSC.hg19",
  "motifbreakR",
  "BSgenome.Hsapiens.UCSC.hg38",
  "MotifDb",
  "GenomicRanges",
  "rtracklayer"
)
BiocManager::install(unique(bioc_pkgs), update = FALSE, ask = FALSE)

if (!requireNamespace("TwoSampleMR", quietly = TRUE)) {
  remotes::install_github("MRCIEU/TwoSampleMR", upgrade = "never")
}
if (!requireNamespace("Seurat", quietly = TRUE)) install.packages("Seurat")
if (!requireNamespace("Signac", quietly = TRUE)) install.packages("Signac")
cat("All R packages checked/installed.\n")
EOF

echo "=== Setup complete! ==="
