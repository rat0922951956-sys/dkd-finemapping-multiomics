#!/usr/bin/env bash
set -euo pipefail
Rscript -e 'options(repos=c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/")); if(!requireNamespace("R.utils",quietly=TRUE)) install.packages("R.utils")'
bash "$(dirname "${BASH_SOURCE[0]}")/run_step2_loci.sh"