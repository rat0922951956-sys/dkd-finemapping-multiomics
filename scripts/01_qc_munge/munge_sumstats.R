#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(MungeSumstats)
  library(yaml)
})

option_list <- list(
  make_option("--input", type = "character", help = "Path to raw GWAS summary stats"),
  make_option("--out_prefix", type = "character", help = "Output prefix (creates .tsv.gz and .ma)"),
  make_option("--build", type = "character", default = "GRCh37", help = "Input genome build: GRCh37 or GRCh38"),
  make_option("--trait_type", type = "character", default = "binary", help = "binary or quantitative"),
  make_option("--n_case", type = "numeric", default = NA_real_, help = "Number of cases (for binary traits)"),
  make_option("--n_ctrl", type = "numeric", default = NA_real_, help = "Number of controls (for binary traits)"),
  make_option("--n_total", type = "numeric", default = NA_real_, help = "Total sample size (for quantitative traits)"),
  make_option("--config", type = "character", default = "config/project_config.yaml", help = "Path to YAML config"),
  make_option("--threads", type = "integer", default = 8, help = "CPU threads")
)

opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$input) || is.null(opt$out_prefix)) {
  stop("Both --input and --out_prefix are required.")
}

cfg <- yaml::read_yaml(opt$config)
info_min <- cfg$qc$info_min
maf_min <- cfg$qc$maf_min
pal_max <- cfg$qc$palindromic_maf_max

# Compute effective sample size N_eff for case-control GWAS
calc_neff <- function(ncase, nctrl) {
  4.0 / (1.0 / ncase + 1.0 / nctrl)
}

tmp_munged <- paste0(opt$out_prefix, "_raw_munge.tsv.gz")
dir.create(dirname(opt$out_prefix), recursive = TRUE, showWarnings = FALSE)

message("[munge_sumstats] Formatting and lifting over to GRCh38: ", opt$input)
MungeSumstats::format_sumstats(
  path = opt$input,
  ref_genome = opt$build,
  convert_ref_genome = "GRCh38",
  save_path = tmp_munged,
  INFO_filter = info_min,
  FRQ_filter = maf_min,
  bi_allelic_filter = TRUE,
  flip_frq_as_biallelic = TRUE,
  strand_ambig_filter = FALSE,
  nThread = opt$threads,
  return_data = FALSE,
  force_new = TRUE
)

dt <- fread(tmp_munged)

# Standardize column names exported by MungeSumstats
if (!"FRQ" %in% names(dt) && "EAF" %in% names(dt)) dt[, FRQ := EAF]
if (!"FRQ" %in% names(dt)) {
  warning("FRQ/EAF missing after MungeSumstats; setting placeholder EAF=NA.")
  dt[, FRQ := NA_real_]
}

# Remove ambiguous palindromic SNPs (A/T or C/G with MAF > palindromic_maf_max)
dt[, A1 := toupper(A1)]
dt[, A2 := toupper(A2)]
is_pal <- (dt$A1 == "A" & dt$A2 == "T") | (dt$A1 == "T" & dt$A2 == "A") |
          (dt$A1 == "C" & dt$A2 == "G") | (dt$A1 == "G" & dt$A2 == "C")
if (!all(is.na(dt$FRQ))) {
  maf_vec <- pmin(dt$FRQ, 1 - dt$FRQ)
  drop_pal <- is_pal & !is.na(maf_vec) & (maf_vec > pal_max)
  message("[munge_sumstats] Dropping ambiguous palindromic SNPs (MAF > ", pal_max, "): ", sum(drop_pal))
  dt <- dt[!drop_pal]
  # Enforce MAF >= maf_min on both ends
  dt <- dt[is.na(FRQ) | (FRQ >= maf_min & FRQ <= (1 - maf_min))]
}

# Keep autosomes + X (1..22, X -> 23) cleanly as integer/character 1..22
dt <- dt[CHR %in% as.character(1:22) | CHR %in% 1:22]
dt[, CHR := as.integer(CHR)]

# Compute or assign N (use N_eff for binary traits)
if (tolower(opt$trait_type) == "binary") {
  if (!is.na(opt$n_case) && !is.na(opt$n_ctrl)) {
    n_eff <- calc_neff(opt$n_case, opt$n_ctrl)
    dt[, N_EFF := round(n_eff, 2)]
    message("[munge_sumstats] Binary N_eff = ", round(n_eff, 2),
            " (cases=", opt$n_case, ", ctrls=", opt$n_ctrl, ")")
  } else if ("N_CAS" %in% names(dt) && "N_CON" %in% names(dt)) {
    dt[, N_EFF := round(calc_neff(N_CAS, N_CON), 2)]
  } else if ("N" %in% names(dt)) {
    warning("Case/ctrl counts not provided; using existing N column as fallback.")
    dt[, N_EFF := N]
  } else {
    stop("Binary trait requires --n_case and --n_ctrl (or N_CAS/N_CON columns).")
  }
} else {
  if (!is.na(opt$n_total)) {
    dt[, N_EFF := opt$n_total]
  } else if ("N" %in% names(dt)) {
    dt[, N_EFF := N]
  } else {
    stop("Quantitative trait requires --n_total or an N column.")
  }
}

# Ensure BETA & SE exist (convert OR if needed)
if (!"BETA" %in% names(dt) && "OR" %in% names(dt)) {
  dt[, BETA := log(OR)]
}
dt <- dt[!is.na(BETA) & !is.na(SE) & SE > 0 & !is.na(P) & P > 0]
dt <- dt[order(CHR, BP)]

# Export standardized 10-column file matching config$standardized_columns:
# 1:CHR 2:SNP 3:BP 4:A1 5:A2 6:EAF 7:BETA 8:SE 9:P 10:N
out_std <- dt[, .(
  CHR = CHR,
  SNP = SNP,
  BP  = BP,
  A1  = A1,
  A2  = A2,
  EAF = FRQ,
  BETA = BETA,
  SE  = SE,
  P   = P,
  N   = N_EFF
)]

std_path <- paste0(opt$out_prefix, ".tsv.gz")
fwrite(out_std, std_path, sep = "\t")
message("[munge_sumstats] Wrote standardized GWAS (", nrow(out_std), " SNPs): ", std_path)

# Also export GCTA .ma format for GCTA-mtCOJO: SNP A1 A2 freq b se p N
ma_out <- out_std[, .(
  SNP = SNP,
  A1 = A1,
  A2 = A2,
  freq = EAF,
  b = BETA,
  se = SE,
  p = P,
  N = N
)]
ma_path <- paste0(opt$out_prefix, ".ma")
fwrite(ma_out, ma_path, sep = "\t")
message("[munge_sumstats] Wrote GCTA .ma file: ", ma_path)

unlink(tmp_munged)
