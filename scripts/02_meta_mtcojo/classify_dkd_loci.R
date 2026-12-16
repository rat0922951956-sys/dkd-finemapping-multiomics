#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(yaml)
})

option_list <- list(
  make_option("--raw_loci", type = "character", default = "data/processed/loci/raw_meta_loci.tsv"),
  make_option("--mtcojo_eur", type = "character", default = "data/processed/mtcojo/DKD_EUR_cond_T2D.mtcojo.cma"),
  make_option("--eur_dkd", type = "character", default = "data/processed/munged/DKD_EUR_FinnGenR13.tsv.gz"),
  make_option("--winkler_het", type = "character", default = "data/processed/munged/Winkler2022_dm_nondm_pdiff.tsv.gz"),
  make_option("--dm_uacr", type = "character", default = "data/processed/munged/UACR_DM_CKDGen.tsv.gz"),
  make_option("--out_loci", type = "character", default = "data/processed/loci/loci_list.tsv"),
  make_option("--out_supp", type = "character", default = "results/tables/Table_S1_DKD_Loci_Classification.tsv"),
  make_option("--config", type = "character", default = "config/project_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
cfg <- yaml::read_yaml(opt$config)

loci <- fread(opt$raw_loci)
if (nrow(loci) == 0) stop("Input loci table is empty: ", opt$raw_loci)

# Guard against MHC overlap
loci <- loci[!(chr == cfg$qc$mhc_chr & !(end < cfg$qc$mhc_start | start > cfg$qc$mhc_end))]

# GCTA .mtcojo.cma lines often have a trailing tab; strip trailing whitespace cleanly via sed
mt_dt <- if (file.exists(opt$mtcojo_eur)) {
  fread(cmd = paste("sed 's/[[:space:]]*$//'", shQuote(opt$mtcojo_eur)))
} else NULL
eur_dt <- if (file.exists(opt$eur_dkd)) fread(cmd = paste("gzip -dc", shQuote(opt$eur_dkd)), select = c("SNP", "BETA", "SE", "P")) else NULL
wk_dt <- if (file.exists(opt$winkler_het)) fread(cmd = paste("gzip -dc", shQuote(opt$winkler_het))) else NULL
uacr_dt <- if (file.exists(opt$dm_uacr)) fread(cmd = paste("gzip -dc", shQuote(opt$dm_uacr)), select = c("SNP", "BETA", "SE", "P")) else NULL

# Detect mtCOJO conditional p-value column (GCTA v1.95.4 outputs bC, bC_se, bC_pval)
mt_p_col <- if (!is.null(mt_dt)) intersect(c("bC_pval", "bC_p", "p_mtcojo", "p"), names(mt_dt))[1] else NA_character_
mt_b_col <- if (!is.null(mt_dt)) intersect(c("bC", "b_mtcojo", "b"), names(mt_dt))[1] else NA_character_

res_list <- vector("list", nrow(loci))
for (i in seq_len(nrow(loci))) {
  row <- loci[i]
  snp <- row$lead_snp
  c_i <- row$chr
  s_i <- row$start
  e_i <- row$end

  # EUR DKD unconditioned stats at lead SNP
  eur_b <- eur_p <- NA_real_
  if (!is.null(eur_dt)) {
    hit <- eur_dt[SNP == snp]
    if (nrow(hit) > 0) { eur_b <- hit$BETA[1]; eur_p <- hit$P[1] }
  }

  # GCTA-mtCOJO conditional stats (exact lead SNP, or best SNP in locus if lead SNP missing from HapMap3/LD)
  b_cond <- p_cond <- NA_real_
  if (!is.null(mt_dt) && !is.na(mt_p_col)) {
    hit <- mt_dt[SNP == snp]
    if (nrow(hit) > 0) {
      b_cond <- hit[[mt_b_col]][1]
      p_cond <- hit[[mt_p_col]][1]
    }
  }

  # Winkler 2022 DM-eGFR vs Non-DM-eGFR (look up lead SNP, or strongest DM-eGFR SNP within +/-50 kb)
  b_dm <- p_dm <- b_ndm <- p_ndm <- p_het_dm <- NA_real_
  if (!is.null(wk_dt)) {
    hit <- wk_dt[SNP == snp]
    if (nrow(hit) == 0) {
      win <- wk_dt[CHR == c_i & BP >= (row$lead_bp - 50000L) & BP <= (row$lead_bp + 50000L)]
      if (nrow(win) > 0) hit <- win[which.min(P_DM)]
    }
    if (nrow(hit) > 0) {
      b_dm <- hit$BETA_DM[1]; p_dm <- hit$P_DM[1]
      b_ndm <- hit$BETA_NONDM[1]; p_ndm <- hit$P_NONDM[1]
      p_het_dm <- hit$PDIFF[1]
    }
  }

  # Teumer 2019 DM-UACR
  b_uacr_dm <- p_uacr_dm <- NA_real_
  if (!is.null(uacr_dt)) {
    hit <- uacr_dt[SNP == snp]
    if (nrow(hit) > 0) { b_uacr_dm <- hit$BETA[1]; p_uacr_dm <- hit$P[1] }
  }

  # Classification logic:
  # Class III (DM-Enhanced): Significant heterogeneity (PDIFF < 0.05) with larger effect in DM vs Non-DM
  # Class II (T2D-Mediated): Clinical EUR DKD signal attenuated after T2D mtCOJO adjustment (eur_dkd_p < 1e-5 & p_cond >= 1e-4)
  # Class I (Kidney-Intrinsic): True kidney-intrinsic/diabetes-shared renal loci (p_cond < 1e-4 or DM-eGFR/DM-UACR GWS)
  locus_class <- if (!is.na(p_het_dm) && p_het_dm < 0.05 && !is.na(b_dm) && (is.na(b_ndm) || abs(b_dm) > abs(b_ndm))) {
    "Class_III_DMEnhanced"
  } else if (!is.na(eur_p) && eur_p < 1e-5 && !is.na(p_cond) && p_cond >= 1e-4) {
    "Class_II_T2DMediated"
  } else if ((!is.na(p_cond) && p_cond < 1e-4) || (!is.na(p_dm) && p_dm < 5e-8) || (!is.na(p_uacr_dm) && p_uacr_dm < 5e-8)) {
    "Class_I_KidneyIntrinsic"
  } else {
    "Class_II_T2DMediated"
  }

  res_list[[i]] <- cbind(row, data.table(
    eur_dkd_beta = eur_b,
    eur_dkd_p = eur_p,
    mtcojo_beta_cond_t2d = b_cond,
    p_mtcojo_cond_t2d = p_cond,
    dm_egfr_beta = b_dm,
    dm_egfr_p = p_dm,
    nondm_egfr_beta = b_ndm,
    nondm_egfr_p = p_ndm,
    p_het_dm_vs_nondm = p_het_dm,
    dm_uacr_beta = b_uacr_dm,
    dm_uacr_p = p_uacr_dm,
    locus_class = locus_class
  ))
}

out_dt <- rbindlist(res_list)
dir.create(dirname(opt$out_loci), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(opt$out_supp), recursive = TRUE, showWarnings = FALSE)
fwrite(out_dt, opt$out_loci, sep = "\t")
fwrite(out_dt, opt$out_supp, sep = "\t")
message("[classify_dkd_loci] Classified ", nrow(out_dt), " autosomal loci -> ", opt$out_loci)
print(table(out_dt$locus_class))
