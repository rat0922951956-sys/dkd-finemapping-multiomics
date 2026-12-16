#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(TwoSampleMR)
  library(yaml)
})

option_list <- list(
  make_option("--pqtl_index", type = "character", default = "data/raw/pqtl/plasma_pqtl_index.tsv"),
  make_option("--dkd_outcome", type = "character", default = "data/processed/munged/DKD_EUR_FinnGenR13.tsv.gz"),
  make_option("--high_pip", type = "character", default = "results/tables/kpmp_sc_motif_annotations.tsv"),
  make_option("--coloc_hits", type = "character", default = "results/tables/coloc_kidney_qtl.tsv"),
  make_option("--sc_de", type = "character", default = "results/tables/kpmp_dkd_celltype_de.tsv"),
  make_option("--out_mr", type = "character", default = "results/tables/cis_mr_pqtl.tsv"),
  make_option("--out_scorecard", type = "character", default = "results/tables/dkd_target_scorecard.tsv"),
  make_option("--config", type = "character", default = "config/project_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
cfg <- yaml::read_yaml(opt$config)

# 1. Run cis-MR on plasma pQTL instruments for prioritized genes
mr_results <- data.table()
if (file.exists(opt$pqtl_index) && file.exists(opt$dkd_outcome)) {
  idx <- fread(opt$pqtl_index)
  dkd <- fread(opt$dkd_outcome)
  mr_list <- list()

  for (i in seq_len(nrow(idx))) {
    gene <- idx$gene_symbol[i]
    pqtl_file <- idx$pqtl_file_path[i]
    if (!file.exists(pqtl_file)) next

    pq <- fread(pqtl_file)
    pq_iv <- pq[P < cfg$cis_mr$p_instrument]
    if (nrow(pq_iv) == 0) next

    exp_dat <- TwoSampleMR::format_data(
      as.data.frame(pq_iv), type = "exposure",
      snp_col = "SNP", beta_col = "BETA", se_col = "SE",
      eaf_col = "EAF", effect_allele_col = "A1", other_allele_col = "A2", pval_col = "P"
    )
    exp_dat$exposure <- gene
    exp_clump <- tryCatch(
      TwoSampleMR::clump_data(exp_dat, clump_kb = cfg$cis_mr$clump_kb, clump_r2 = cfg$cis_mr$clump_r2),
      error = function(e) exp_dat[which.min(exp_dat$pval.exposure), , drop = FALSE]
    )

    out_sub <- dkd[SNP %in% exp_clump$SNP]
    if (nrow(out_sub) == 0) next
    out_dat <- TwoSampleMR::format_data(
      as.data.frame(out_sub), type = "outcome",
      snp_col = "SNP", beta_col = "BETA", se_col = "SE",
      eaf_col = "EAF", effect_allele_col = "A1", other_allele_col = "A2", pval_col = "P"
    )
    out_dat$outcome <- "DKD"

    harm <- TwoSampleMR::harmonise_data(exp_clump, out_dat)
    harm <- harm[harm$mr_keep, ]
    if (nrow(harm) == 0) next

    method_use <- if (nrow(harm) == 1) "mr_wald_ratio" else "mr_ivw"
    mr_res <- TwoSampleMR::mr(harm, method_list = method_use)
    steiger <- tryCatch(TwoSampleMR::directionality_test(harm), error = function(e) NULL)

    mr_list[[gene]] <- data.table(
      gene = gene,
      method = mr_res$method[1],
      nsnp = mr_res$nsnp[1],
      mr_beta = round(mr_res$b[1], 4),
      mr_se = round(mr_res$se[1], 4),
      mr_pval = mr_res$pval[1],
      steiger_correct_dir = if (!is.null(steiger)) steiger$correct_causal_direction[1] else NA
    )
  }
  if (length(mr_list) > 0) mr_results <- rbindlist(mr_list)
} else {
  message("[SKIP] Plasma pQTL index or DKD outcome missing; skipping cis-MR calculation.")
}

dir.create(dirname(opt$out_mr), recursive = TRUE, showWarnings = FALSE)
fwrite(mr_results, opt$out_mr, sep = "\t")

# 2. Assemble 6-Dimension DKD Target Prioritization Scorecard (Figure 4a)
coloc_dt <- if (file.exists(opt$coloc_hits)) fread(opt$coloc_hits) else data.table()
annot_dt <- if (file.exists(opt$high_pip)) fread(opt$high_pip) else data.table()
sc_de_dt <- if (file.exists(opt$sc_de)) fread(opt$sc_de) else data.table()

candidate_genes <- unique(c(
  if (nrow(coloc_dt) > 0) coloc_dt[coloc_hit == TRUE, gene_or_feature] else character(),
  if (nrow(mr_results) > 0) mr_results$gene else character()
))

if (length(candidate_genes) == 0) {
  fwrite(data.table(), opt$out_scorecard, sep = "\t")
  message("[Scorecard] No candidate genes yet; wrote empty scorecard table.")
  quit(save = "no", status = 0)
}

score_rows <- lapply(candidate_genes, function(g) {
  gene_loci <- if (nrow(coloc_dt) > 0) unique(coloc_dt[gene_or_feature == g & coloc_hit, locus_id]) else character()

  dim1_high_pip <- if (nrow(annot_dt) > 0) {
    if ("nearest_gene" %in% names(annot_dt)) {
      any(annot_dt$nearest_gene == g & annot_dt$MAX_PIP >= 0.5, na.rm = TRUE)
    } else if (length(gene_loci) > 0 && "locus_id" %in% names(annot_dt)) {
      any(annot_dt$locus_id %in% gene_loci & annot_dt$MAX_PIP >= 0.5, na.rm = TRUE)
    } else FALSE
  } else FALSE

  dim2_sqtl <- if (nrow(coloc_dt) > 0) {
    any(coloc_dt$gene_or_feature == g & coloc_dt$qtl_layer == "Kidney_sQTL" & coloc_dt$coloc_hit, na.rm = TRUE)
  } else FALSE

  dim3_comp_eqtl <- if (nrow(coloc_dt) > 0) {
    any(coloc_dt$gene_or_feature == g & coloc_dt$qtl_layer %in% c("Tubule_eQTL", "Glomerulus_eQTL") & coloc_dt$coloc_hit, na.rm = TRUE)
  } else FALSE

  dim4_atac_motif <- if (nrow(annot_dt) > 0) {
    if ("nearest_gene" %in% names(annot_dt)) {
      any(annot_dt$nearest_gene == g & (annot_dt$in_dkd_snatac | !is.na(annot_dt$disrupted_tf)), na.rm = TRUE)
    } else if (length(gene_loci) > 0 && "locus_id" %in% names(annot_dt)) {
      any(annot_dt$locus_id %in% gene_loci & (annot_dt$in_dkd_snatac | !is.na(annot_dt$disrupted_tf)), na.rm = TRUE)
    } else FALSE
  } else FALSE
  dim5_kpmp_de <- if (nrow(sc_de_dt) > 0) {
    any(sc_de_dt$gene == g & sc_de_dt$p_val_adj < 0.05, na.rm = TRUE)
  } else FALSE
  dim6_cis_mr <- if (nrow(mr_results) > 0) {
    any(mr_results$gene == g & mr_results$mr_pval < 0.05 & isTRUE(mr_results$steiger_correct_dir), na.rm = TRUE)
  } else FALSE

  total_score <- sum(c(dim1_high_pip, dim2_sqtl, dim3_comp_eqtl, dim4_atac_motif, dim5_kpmp_de, dim6_cis_mr))
  tier <- ifelse(total_score >= 4, "Tier_1_HighConfidence", ifelse(total_score >= 2, "Tier_2_Moderate", "Tier_3_Exploratory"))

  data.table(
    gene = g,
    dim1_susiex_pip_ge_05 = dim1_high_pip,
    dim2_kidney_sqtl_coloc = dim2_sqtl,
    dim3_compartment_eqtl_coloc = dim3_comp_eqtl,
    dim4_snatac_or_motif = dim4_atac_motif,
    dim5_kpmp_sc_de = dim5_kpmp_de,
    dim6_plasma_cismr = dim6_cis_mr,
    total_score_max6 = total_score,
    priority_tier = tier
  )
})

scorecard <- rbindlist(score_rows)[order(-total_score_max6, gene)]
fwrite(scorecard, opt$out_scorecard, sep = "\t")
message("[Scorecard] Written 6-dimension target scorecard (", nrow(scorecard), " genes) to ", opt$out_scorecard)
