#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(susieR)
  library(yaml)
})

option_list <- list(
  make_option("--sst_file", type = "character", help = "Standardized GWAS .tsv or .tsv.gz"),
  make_option("--bfile", type = "character", help = "PLINK binary prefix for matched ancestry LD"),
  make_option("--chr", type = "integer", help = "Chromosome number"),
  make_option("--start", type = "integer", help = "Region start BP"),
  make_option("--end", type = "integer", help = "Region end BP"),
  make_option("--n_gwas", type = "numeric", help = "Effective GWAS sample size (N_eff)"),
  make_option("--locus_id", type = "character", help = "Locus identifier"),
  make_option("--out_dir", type = "character", default = "data/processed/ld_cache/kriging_qc"),
  make_option("--plink2", type = "character", default = "plink2"),
  make_option("--config", type = "character", default = "config/project_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))

cfg <- yaml::read_yaml(opt$config)
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Read locus summary statistics
dt <- fread(opt$sst_file)
reg <- dt[CHR == opt$chr & BP >= opt$start & BP <= opt$end & !is.na(BETA) & !is.na(SE) & SE > 0]
reg <- reg[!duplicated(SNP)]

if (nrow(reg) < 10) {
  stop("Too few SNPs (<10) in region ", opt$locus_id)
}

# 2. Match alleles with reference .bim and extract LD matrix via PLINK2
bim_file <- paste0(opt$bfile, ".bim")
bim <- fread(bim_file, col.names = c("CHR_B", "SNP", "CM", "BP_B", "ALT_B", "REF_B"))
bim_sub <- bim[CHR_B == opt$chr & BP_B >= opt$start & BP_B <= opt$end]

merged <- merge(reg, bim_sub[, .(SNP, ALT_B, REF_B)], by = "SNP")
# Keep allele-consistent SNPs (exact or flipped)
same_dir <- (merged$A1 == merged$ALT_B & merged$A2 == merged$REF_B)
flip_dir <- (merged$A1 == merged$REF_B & merged$A2 == merged$ALT_B)
merged <- merged[same_dir | flip_dir]
merged[, Z := ifelse(A1 == ALT_B, BETA / SE, -BETA / SE)]
merged <- merged[!duplicated(SNP)][order(BP)]

snp_list_file <- file.path(opt$out_dir, paste0(opt$locus_id, "_snps.txt"))
fwrite(merged[, .(SNP)], snp_list_file, col.names = FALSE)

ld_prefix <- file.path(opt$out_dir, paste0(opt$locus_id, "_ld"))
cmd <- sprintf(
  "%s --bfile %s --extract %s --r-unphased square yes-really --out %s --silent",
  shQuote(opt$plink2), shQuote(opt$bfile), shQuote(snp_list_file), shQuote(ld_prefix)
)
status <- system(cmd)
if (status != 0) stop("PLINK2 LD computation failed for ", opt$locus_id)

R_mat <- as.matrix(fread(paste0(ld_prefix, ".unphased.vcor1")))
vars <- fread(paste0(ld_prefix, ".unphased.vcor1.vars"), header = FALSE)$V1
merged <- merged[match(vars, merged$SNP)]
dimnames(R_mat) <- list(vars, vars)

# Replace any NA correlations on off-diagonals with 0 and ensure symmetry
R_mat[is.na(R_mat)] <- 0
diag(R_mat) <- 1
R_mat <- (R_mat + t(R_mat)) / 2

# 3. Run susieR::estimate_s_rss & susieR::kriging_rss diagnostic
s_hat <- tryCatch(susieR::estimate_s_rss(z = merged$Z, R = R_mat, n = opt$n_gwas, method = "null-mle"), error = function(e) NA_real_)
krig <- susieR::kriging_rss(z = merged$Z, R = R_mat, n = opt$n_gwas, s = ifelse(is.na(s_hat), 0.01, s_hat))
condz <- as.data.table(krig$conditional_dist)
condz[, SNP := vars]

loglr_max <- cfg$qc$kriging_loglr_max
z_min <- cfg$qc$kriging_z_min
outliers <- condz[logLR > loglr_max & abs(z) > z_min]

summary_row <- data.table(
  locus_id = opt$locus_id,
  n_snps_tested = length(vars),
  s_hat_mismatch = round(s_hat, 4),
  n_outliers = nrow(outliers),
  max_logLR = round(max(condz$logLR, na.rm = TRUE), 3),
  qc_pass = ifelse(nrow(outliers) == 0 && !is.na(s_hat) && s_hat < 0.1, TRUE, FALSE)
)

fwrite(summary_row, file.path(opt$out_dir, paste0(opt$locus_id, "_kriging_summary.tsv")), sep = "\t")
fwrite(outliers, file.path(opt$out_dir, paste0(opt$locus_id, "_outliers.tsv")), sep = "\t")

# Cleanup large square matrix to save disk
unlink(c(paste0(ld_prefix, ".unphased.vcor1"), paste0(ld_prefix, ".unphased.vcor1.vars"), snp_list_file))
message("[kriging_rss] ", opt$locus_id, ": s=", summary_row$s_hat_mismatch,
        ", outliers=", summary_row$n_outliers, ", pass=", summary_row$qc_pass)
