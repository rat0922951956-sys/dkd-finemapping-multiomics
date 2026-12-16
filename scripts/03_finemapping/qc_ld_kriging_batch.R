#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(susieR)
  library(yaml)
  library(parallel)
})

option_list <- list(
  make_option("--loci", type = "character", default = "data/processed/loci/loci_list.tsv"),
  make_option("--sst_file", type = "character", default = "data/processed/munged/DKD_EUR_FinnGenR13.tsv.gz"),
  make_option("--bfile", type = "character", default = "data/ref/1kg_grch38/1KG_EUR_GRCh38"),
  make_option("--label", type = "character", default = "DKD_EUR_FinnGenR13"),
  make_option("--plink2", type = "character", default = "env/bin/plink2"),
  make_option("--out", type = "character", default = "results/tables/kriging_ld_qc_summary.tsv"),
  make_option("--config", type = "character", default = "config/project_config.yaml"),
  make_option("--cores", type = "integer", default = 2)
)
opt <- parse_args(OptionParser(option_list = option_list))
cfg <- yaml::read_yaml(opt$config)

loci <- fread(opt$loci)
loci <- loci[region_type != "MHC_EXCLUDE"]

tmp_dir <- tempfile(pattern = "krig_batch_")
dir.create(tmp_dir, recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

# Stage bfile and plink2 into /tmp for fast native ext4 I/O
message("[kriging_batch] Staging reference panel in ", tmp_dir)
bfile_local <- file.path(tmp_dir, "ref_panel")
file.copy(paste0(opt$bfile, ".bed"), paste0(bfile_local, ".bed"))
file.copy(paste0(opt$bfile, ".bim"), paste0(bfile_local, ".bim"))
file.copy(paste0(opt$bfile, ".fam"), paste0(bfile_local, ".fam"))
plink2_local <- file.path(tmp_dir, "plink2")
file.copy(opt$plink2, plink2_local)
Sys.chmod(plink2_local, "0755")

message("[kriging_batch] Loading GWAS: ", opt$sst_file)
gwas <- fread(opt$sst_file)
bim <- fread(paste0(bfile_local, ".bim"), col.names = c("CHR_B", "SNP", "CM", "BP_B", "ALT_B", "REF_B"))

# Pre-slice per locus before mclapply to keep memory light
locus_inputs <- lapply(seq_len(nrow(loci)), function(i) {
  lid <- loci$locus_id[i]
  c_i <- loci$chr[i]
  s_i <- loci$start[i]
  e_i <- loci$end[i]
  reg <- gwas[CHR == c_i & BP >= s_i & BP <= e_i & !is.na(BETA) & !is.na(SE) & SE > 0]
  reg <- reg[!duplicated(SNP)]
  bim_sub <- bim[CHR_B == c_i & BP_B >= s_i & BP_B <= e_i]
  merged <- merge(reg, bim_sub[, .(SNP, ALT_B, REF_B)], by = "SNP")
  same_dir <- (merged$A1 == merged$ALT_B & merged$A2 == merged$REF_B)
  flip_dir <- (merged$A1 == merged$REF_B & merged$A2 == merged$ALT_B)
  merged <- merged[same_dir | flip_dir]
  merged[, Z := ifelse(A1 == ALT_B, BETA / SE, -BETA / SE)]
  merged <- merged[!duplicated(SNP)][order(BP)]
  # Cap at 2,000 SNPs closest to lead_bp so 44x2 eigen() finishes in ~2 min safely within 7.6 GB RAM
  if (nrow(merged) > 2000L) {
    lbp <- loci$lead_bp[i]
    merged[, dist_lead := abs(BP - lbp)]
    merged <- merged[order(dist_lead)][1:2000L][order(BP)]
    merged[, dist_lead := NULL]
  }
  list(lid = lid, merged = merged[, .(SNP, BP, Z, N)])
})
rm(gwas, bim)
gc()

run_one_krig <- function(item) {
  lid <- item$lid
  merged <- item$merged
  if (nrow(merged) < 20) {
    return(data.table(cohort = opt$label, locus_id = lid, n_snps_tested = nrow(merged),
                      s_hat_mismatch = NA_real_, n_outliers = NA_integer_, max_logLR = NA_real_, qc_pass = FALSE))
  }

  snp_file <- file.path(tmp_dir, paste0(lid, "_snps.txt"))
  ld_pfx <- file.path(tmp_dir, paste0(lid, "_ld"))
  fwrite(merged[, .(SNP)], snp_file, col.names = FALSE)
  cmd <- sprintf("%s --bfile %s --extract %s --r-unphased square yes-really --memory 1200 --out %s --threads 2 --silent",
                 shQuote(plink2_local), shQuote(bfile_local), shQuote(snp_file), shQuote(ld_pfx))
  if (system(cmd) != 0) {
    unlink(snp_file)
    return(data.table(cohort = opt$label, locus_id = lid, n_snps_tested = nrow(merged),
                      s_hat_mismatch = NA_real_, n_outliers = NA_integer_, max_logLR = NA_real_, qc_pass = FALSE))
  }

  R_mat <- as.matrix(fread(paste0(ld_pfx, ".unphased.vcor1")))
  vars <- fread(paste0(ld_pfx, ".unphased.vcor1.vars"), header = FALSE)$V1
  unlink(c(snp_file, paste0(ld_pfx, ".unphased.vcor1"), paste0(ld_pfx, ".unphased.vcor1.vars")))

  merged <- merged[match(vars, merged$SNP)]
  R_mat[is.na(R_mat)] <- 0
  diag(R_mat) <- 1
  R_mat <- (R_mat + t(R_mat)) / 2
  dimnames(R_mat) <- list(vars, vars)

  n_eff <- median(merged$N, na.rm = TRUE)
  s_hat <- tryCatch(
    suppressWarnings(susieR::estimate_s_rss(z = merged$Z, R = R_mat, n = n_eff, method = "null-mle")),
    error = function(e) NA_real_
  )
  if (is.na(s_hat)) {
    return(data.table(cohort = opt$label, locus_id = lid, n_snps_tested = length(vars),
                      s_hat_mismatch = NA_real_, n_outliers = NA_integer_, max_logLR = NA_real_, qc_pass = FALSE))
  }
  krig <- tryCatch(
    suppressWarnings(susieR::kriging_rss(z = merged$Z, R = R_mat, n = n_eff, s = s_hat)),
    error = function(e) NULL
  )
  if (is.null(krig)) {
    return(data.table(cohort = opt$label, locus_id = lid, n_snps_tested = length(vars),
                      s_hat_mismatch = round(s_hat, 4), n_outliers = NA_integer_, max_logLR = NA_real_, qc_pass = FALSE))
  }

  condz <- as.data.table(krig$conditional_dist)
  n_out <- sum(condz$logLR > cfg$qc$kriging_loglr_max & abs(condz$z) > cfg$qc$kriging_z_min, na.rm = TRUE)
  data.table(
    cohort = opt$label,
    locus_id = lid,
    n_snps_tested = length(vars),
    s_hat_mismatch = round(s_hat, 4),
    n_outliers = n_out,
    max_logLR = round(max(condz$logLR, na.rm = TRUE), 3),
    qc_pass = (n_out == 0 && s_hat < 0.1)
  )
}

rows <- mclapply(locus_inputs, run_one_krig, mc.cores = opt$cores)
res_dt <- rbindlist(rows)
dir.create(dirname(opt$out), recursive = TRUE, showWarnings = FALSE)
fwrite(res_dt, opt$out, sep = "\t")
message("[kriging_batch] ", opt$label, ": pass=", sum(res_dt$qc_pass, na.rm = TRUE), "/", nrow(res_dt),
        " | median s_hat=", round(median(res_dt$s_hat_mismatch, na.rm = TRUE), 4))
