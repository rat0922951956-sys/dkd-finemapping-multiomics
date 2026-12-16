#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(yaml)
})

option_list <- list(
  make_option("--loci", type = "character", default = "data/processed/loci/loci_list.tsv"),
  make_option("--multi_dir", type = "character", default = "results/susiex_trackA"),
  make_option("--single_dir", type = "character", default = "results/susie_single_eur_dkd"),
  make_option("--single_suffix", type = "character", default = "_EUR"),
  make_option("--out_summary", type = "character", default = "results/tables/finemapping_summary_trackA.tsv"),
  make_option("--out_high_pip", type = "character", default = "results/tables/high_pip_variants_trackA.tsv"),
  make_option("--config", type = "character", default = "config/project_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
cfg <- yaml::read_yaml(opt$config)

loci <- fread(opt$loci)
loci <- loci[region_type != "MHC_EXCLUDE"]

parse_cs_and_snp <- function(dir_path, prefix, locus_id) {
  out <- list(n_cs = 0L, min_cs_size = NA_integer_, median_cs_size = NA_real_,
              max_pip = NA_real_, n_pip_ge_05 = 0L, n_pip_ge_08 = 0L, snps = data.table())
  if (is.null(dir_path) || !dir.exists(dir_path)) return(out)

  cs_file <- file.path(dir_path, paste0(prefix, ".cs"))
  snp_file <- file.path(dir_path, paste0(prefix, ".snp"))

  if (file.exists(cs_file) && file.info(cs_file)$size > 0) {
    cs_dt <- tryCatch(fread(cs_file), error = function(e) data.table())
    if (nrow(cs_dt) > 0) {
      cs_col <- intersect(c("CS_ID", "CS", "cs_id"), names(cs_dt))[1]
      if (!is.na(cs_col)) {
        cs_sizes <- cs_dt[, .N, by = cs_col]$N
        out$n_cs <- length(cs_sizes)
        out$min_cs_size <- min(cs_sizes)
        out$median_cs_size <- median(cs_sizes)
      }
    }
  }

  if (file.exists(snp_file) && file.info(snp_file)$size > 0) {
    snp_dt <- tryCatch(fread(snp_file), error = function(e) data.table())
    pip_cols <- grep("^PIP", names(snp_dt), value = TRUE)
    if (nrow(snp_dt) > 0 && length(pip_cols) > 0) {
      snp_dt[, MAX_PIP := do.call(pmax, c(.SD, na.rm = TRUE)), .SDcols = pip_cols]
      snp_dt[, locus_id := locus_id]
      out$max_pip <- max(snp_dt$MAX_PIP, na.rm = TRUE)
      out$n_pip_ge_05 <- sum(snp_dt$MAX_PIP >= cfg$susiex$pip_high, na.rm = TRUE)
      out$n_pip_ge_08 <- sum(snp_dt$MAX_PIP >= cfg$susiex$pip_very_high, na.rm = TRUE)
      out$snps <- snp_dt[MAX_PIP >= 0.1]
    }
  }
  out
}

summary_rows <- vector("list", nrow(loci))
high_pip_list <- list()

for (i in seq_len(nrow(loci))) {
  lid <- loci$locus_id[i]
  m_res <- parse_cs_and_snp(opt$multi_dir, lid, lid)
  s_res <- if (!is.null(opt$single_dir) && nzchar(opt$single_dir) && dir.exists(opt$single_dir)) {
    parse_cs_and_snp(opt$single_dir, paste0(lid, opt$single_suffix), lid)
  } else {
    list(n_cs = NA_integer_, min_cs_size = NA_integer_, max_pip = NA_real_)
  }

  cs_reduction_pct <- if (!is.na(s_res$min_cs_size) && !is.na(m_res$min_cs_size) && s_res$min_cs_size > 0) {
    round(100 * (s_res$min_cs_size - m_res$min_cs_size) / s_res$min_cs_size, 1)
  } else {
    NA_real_
  }

  summary_rows[[i]] <- cbind(loci[i], data.table(
    susiex_n_cs = m_res$n_cs,
    susiex_min_cs_size = m_res$min_cs_size,
    susiex_max_pip = round(m_res$max_pip, 4),
    susiex_pip_ge_05 = m_res$n_pip_ge_05,
    susiex_pip_ge_08 = m_res$n_pip_ge_08,
    single_n_cs = s_res$n_cs,
    single_min_cs_size = s_res$min_cs_size,
    single_max_pip = round(s_res$max_pip, 4),
    cs_size_reduction_pct = cs_reduction_pct
  ))

  if (nrow(m_res$snps) > 0) {
    high_pip_list[[length(high_pip_list) + 1L]] <- m_res$snps
  }
}

sum_dt <- rbindlist(summary_rows)
dir.create(dirname(opt$out_summary), recursive = TRUE, showWarnings = FALSE)
fwrite(sum_dt, opt$out_summary, sep = "\t")

if (length(high_pip_list) > 0) {
  hp_dt <- rbindlist(high_pip_list, fill = TRUE)[order(-MAX_PIP)]
  fwrite(hp_dt, opt$out_high_pip, sep = "\t")
} else {
  fwrite(data.table(), opt$out_high_pip, sep = "\t")
}

message("[summarize_finemapping] Loci with >=1 CS: ", sum(sum_dt$susiex_n_cs > 0, na.rm = TRUE),
        "/", nrow(sum_dt), " | Total PIP>=0.5: ", sum(sum_dt$susiex_pip_ge_05, na.rm = TRUE),
        " | PIP>=0.8: ", sum(sum_dt$susiex_pip_ge_08, na.rm = TRUE))
