#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(coloc)
  library(yaml)
})

option_list <- list(
  make_option("--loci", type = "character", default = "data/processed/loci/loci_list.tsv"),
  make_option("--gwas_eur", type = "character", default = "data/processed/munged/DKD_EUR_FinnGenR13.tsv.gz"),
  make_option("--ld_bfile", type = "character", default = "data/ref/1kg_grch38/1KG_EUR_GRCh38",
              help = "PLINK binary prefix for coloc.susie; falls back to coloc.abf if absent"),
  make_option("--tubule_eqtl", type = "character", default = "data/raw/qtl_susztak/Tubule_eQTL.txt.gz"),
  make_option("--glom_eqtl", type = "character", default = "data/raw/qtl_susztak/Glomerulus_eQTL.txt.gz"),
  make_option("--kidney_sqtl", type = "character", default = "data/raw/qtl_susztak/Kidney_sQTL.txt.gz"),
  make_option("--kidney_meqtl", type = "character", default = "data/raw/qtl_susztak/Kidney_meQTL.txt.gz"),
  make_option("--out", type = "character", default = "results/tables/coloc_kidney_qtl.tsv"),
  make_option("--config", type = "character", default = "config/project_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
cfg <- yaml::read_yaml(opt$config)

loci <- fread(opt$loci)
loci <- loci[region_type != "MHC_EXCLUDE"]
gwas <- fread(opt$gwas_eur)

# Helper: harmonize column names for Susztak Lab QTL summary tables
read_qtl_safe <- function(path) {
  if (!file.exists(path)) {
    message("[SKIP] QTL file not found: ", path)
    return(NULL)
  }
  dt <- fread(path)
  # Map common Susztak Lab / QTLtools / FastQTL column aliases
  alias_map <- list(
    SNP = c("SNP", "rsid", "variant_id", "ID"),
    CHR = c("CHR", "chr", "seqnames"),
    BP  = c("BP", "pos", "POS", "position"),
    GENE = c("GENE", "gene_id", "gene_name", "phenotype_id", "probe"),
    BETA = c("BETA", "beta", "slope", "Effect"),
    SE   = c("SE", "se", "slope_se"),
    P    = c("P", "pval", "pval_nominal", "Pvalue"),
    N    = c("N", "n", "ma_samples")
  )
  for (std_name in names(alias_map)) {
    if (!std_name %in% names(dt)) {
      hit <- intersect(alias_map[[std_name]], names(dt))
      if (length(hit) > 0) setnames(dt, hit[1], std_name)
    }
  }
  dt
}

# Helper: extract matched LD matrix via PLINK2 for coloc.susie when reference panel exists
extract_ld_matrix <- function(snps, bfile, tmp_prefix) {
  if (!file.exists(paste0(bfile, ".bed"))) return(NULL)
  snp_file <- paste0(tmp_prefix, "_snps.txt")
  fwrite(data.table(SNP = snps), snp_file, col.names = FALSE)
  cmd <- sprintf("plink2 --bfile %s --extract %s --r-unphased square yes-really --out %s --silent",
                 shQuote(bfile), shQuote(snp_file), shQuote(tmp_prefix))
  if (system(cmd) != 0) {
    unlink(snp_file)
    return(NULL)
  }
  vfile <- paste0(tmp_prefix, ".unphased.vcor1.vars")
  mfile <- paste0(tmp_prefix, ".unphased.vcor1")
  if (!file.exists(vfile) || !file.exists(mfile)) return(NULL)
  vars <- fread(vfile, header = FALSE)$V1
  R <- as.matrix(fread(mfile))
  R[is.na(R)] <- 0
  diag(R) <- 1
  R <- (R + t(R)) / 2
  dimnames(R) <- list(vars, vars)
  unlink(c(snp_file, vfile, mfile))
  R
}

run_coloc_for_qtl <- function(qtl_dt, qtl_label, qtl_n_default, gwas_dt, loci_dt, pp_h4_min, ld_bfile) {
  if (is.null(qtl_dt)) return(data.table())
  results <- list()

  for (i in seq_len(nrow(loci_dt))) {
    c_i <- loci_dt$chr[i]
    s_i <- loci_dt$start[i]
    e_i <- loci_dt$end[i]
    lid <- loci_dt$locus_id[i]

    g_sub <- gwas_dt[CHR == c_i & BP >= s_i & BP <= e_i & !is.na(BETA) & !is.na(SE) & SE > 0]
    if (nrow(g_sub) < 20) next

    q_sub <- if ("CHR" %in% names(qtl_dt) && "BP" %in% names(qtl_dt)) {
      qtl_dt[CHR == c_i & BP >= s_i & BP <= e_i]
    } else {
      qtl_dt[SNP %in% g_sub$SNP]
    }
    if (nrow(q_sub) == 0) next

    genes <- unique(q_sub$GENE)
    for (g_id in genes) {
      qg <- q_sub[GENE == g_id]
      m <- merge(g_sub[, .(SNP, BETA_G = BETA, SE_G = SE, EAF_G = EAF, N_G = N)],
                 qg[, .(SNP, BETA_Q = BETA, SE_Q = SE, P_Q = P)],
                 by = "SNP")
      m <- m[!duplicated(SNP) & !is.na(SE_Q) & SE_Q > 0]
      if (nrow(m) < 20 || min(m$P_Q, na.rm = TRUE) > 1e-4) next

      R_mat <- extract_ld_matrix(m$SNP, ld_bfile, file.path(tempdir(), paste0(lid, "_", gsub("[^A-Za-z0-9]", "", g_id))))
      if (!is.null(R_mat)) {
        m <- m[SNP %in% rownames(R_mat)]
        R_mat <- R_mat[m$SNP, m$SNP, drop = FALSE]
      }
      if (nrow(m) < 20) next

      d1 <- list(beta = m$BETA_G, varbeta = m$SE_G^2, snp = m$SNP, type = "cc", N = median(m$N_G, na.rm = TRUE))
      q_n <- if ("N" %in% names(qg)) median(qg$N, na.rm = TRUE) else qtl_n_default
      d2 <- list(beta = m$BETA_Q, varbeta = m$SE_Q^2, snp = m$SNP, type = "quant", N = q_n, sdY = 1)

      coloc_method <- "coloc.abf"
      res <- NULL
      if (!is.null(R_mat)) {
        d1$LD <- R_mat
        d2$LD <- R_mat
        s1 <- tryCatch(coloc::runsusie(d1), error = function(e) NULL)
        s2 <- tryCatch(coloc::runsusie(d2), error = function(e) NULL)
        if (!is.null(s1) && !is.null(s2)) {
          res <- tryCatch(suppressMessages(coloc::coloc.susie(s1, s2)), error = function(e) NULL)
          if (!is.null(res) && !is.null(res$summary) && nrow(res$summary) > 0) {
            coloc_method <- "coloc.susie"
            best_row <- res$summary[which.max(res$summary$PP.H4.abf), ]
            results[[length(results) + 1L]] <- data.table(
              locus_id = lid,
              qtl_layer = qtl_label,
              gene_or_feature = g_id,
              method = coloc_method,
              nsnps = as.integer(best_row$nsnps),
              PP.H3 = round(as.numeric(best_row$PP.H3.abf), 4),
              PP.H4 = round(as.numeric(best_row$PP.H4.abf), 4),
              coloc_hit = as.numeric(best_row$PP.H4.abf) >= pp_h4_min
            )
            next
          }
        }
      }

      # Fallback to coloc.abf when LD panel is unavailable or SuSiE yields no credible sets
      res_abf <- tryCatch(suppressMessages(coloc::coloc.abf(dataset1 = d1, dataset2 = d2)), error = function(e) NULL)
      if (is.null(res_abf)) next
      s_vec <- res_abf$summary
      results[[length(results) + 1L]] <- data.table(
        locus_id = lid,
        qtl_layer = qtl_label,
        gene_or_feature = g_id,
        method = "coloc.abf",
        nsnps = as.integer(s_vec["nsnps"]),
        PP.H3 = round(as.numeric(s_vec["PP.H3.abf"]), 4),
        PP.H4 = round(as.numeric(s_vec["PP.H4.abf"]), 4),
        coloc_hit = as.numeric(s_vec["PP.H4.abf"]) >= pp_h4_min
      )
    }
  }
  if (length(results) == 0) return(data.table())
  rbindlist(results)
}

tub_dt  <- read_qtl_safe(opt$tubule_eqtl)
glom_dt <- read_qtl_safe(opt$glom_eqtl)
sqtl_dt <- read_qtl_safe(opt$kidney_sqtl)
me_dt   <- read_qtl_safe(opt$kidney_meqtl)

all_coloc <- rbindlist(list(
  run_coloc_for_qtl(tub_dt,  "Tubule_eQTL",     356, gwas, loci, cfg$coloc$pp_h4_min, opt$ld_bfile),
  run_coloc_for_qtl(glom_dt, "Glomerulus_eQTL", 303, gwas, loci, cfg$coloc$pp_h4_min, opt$ld_bfile),
  run_coloc_for_qtl(sqtl_dt, "Kidney_sQTL",     400, gwas, loci, cfg$coloc$pp_h4_min, opt$ld_bfile),
  run_coloc_for_qtl(me_dt,   "Kidney_meQTL",    443, gwas, loci, cfg$coloc$pp_h4_min, opt$ld_bfile)
), fill = TRUE)

dir.create(dirname(opt$out), recursive = TRUE, showWarnings = FALSE)
fwrite(all_coloc[order(-PP.H4)], opt$out, sep = "\t")
message("[run_coloc_kidney_qtl] Total pairs tested: ", nrow(all_coloc),
        " | Strong hits (PP.H4 >= ", cfg$coloc$pp_h4_min, "): ",
        sum(all_coloc$coloc_hit, na.rm = TRUE))
