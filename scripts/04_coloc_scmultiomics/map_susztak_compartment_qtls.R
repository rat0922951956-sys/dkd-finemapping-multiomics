#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
})

option_list <- list(
  make_option("--pip_trackA", type = "character", default = "results/tables/high_pip_variants_trackA.tsv"),
  make_option("--pip_trackB", type = "character", default = "results/tables/high_pip_variants_trackB.tsv"),
  make_option("--pip_trackB_uacr", type = "character", default = "results/tables/high_pip_variants_trackB_uacr.tsv"),
  make_option("--pip_dm_egfr", type = "character", default = "results/tables/high_pip_variants_dm_egfr.tsv"),
  make_option("--loci", type = "character", default = "data/processed/loci/loci_list.tsv"),
  make_option("--tubule_eqtl", type = "character", default = "data/raw/qtl_susztak/Kidney_eQTL.TubsigeQTLsFormated.txt.gz"),
  make_option("--glom_eqtl", type = "character", default = "data/raw/qtl_susztak/Kidney_eQTL.GlomsigeQTLsFormated.txt.gz"),
  make_option("--meqtl", type = "character", default = "data/raw/qtl_susztak/Kidney_meQTL_S443_Significant.q0.01.txt.gz"),
  make_option("--out", type = "character", default = "results/tables/susztak_compartment_qtl_hits.tsv"),
  make_option("--out_gene_summary", type = "character", default = "results/tables/susztak_target_gene_summary.tsv")
)
opt <- parse_args(OptionParser(option_list = option_list))

load_pip <- function(path, track_label) {
  if (!file.exists(path) || file.info(path)$size == 0) return(data.table())
  dt <- fread(path)
  if (nrow(dt) == 0) return(data.table())
  dt[, track := track_label]
  if (!"SNP" %in% names(dt)) {
    cand <- intersect(c("rsid", "SNP_ID", "ID", "V2"), names(dt))
    if (length(cand) > 0) setnames(dt, cand[1], "SNP")
  }
  dt
}

pA <- load_pip(opt$pip_trackA, "TrackA_ClinicalDKD")
pB <- load_pip(opt$pip_trackB, "TrackB_RenalAnchor")
pBU <- load_pip(opt$pip_trackB_uacr, "TrackB_UACR_RenalAnchor")
pC <- load_pip(opt$pip_dm_egfr, "TrackC_DM_eGFR")
pips <- rbindlist(list(pA, pB, pBU, pC), fill = TRUE)

if (nrow(pips) == 0) {
  fwrite(data.table(), opt$out, sep = "\t")
  fwrite(data.table(), opt$out_gene_summary, sep = "\t")
  message("[map_susztak] No PIP >= 0.1 variants found; wrote empty tables.")
  quit(save = "no", status = 0)
}

loci_dt <- if (file.exists(opt$loci)) fread(opt$loci) else data.table()
if (nrow(loci_dt) > 0 && "locus_id" %in% names(pips)) {
  keep_cols <- intersect(c("locus_id", "lead_snp", "locus_class", "discovery_sources"), names(loci_dt))
  pips <- merge(pips, loci_dt[, ..keep_cols], by = "locus_id", all.x = TRUE)
}

# Stream-filter large Susztak Lab QTL files via gzip + awk by candidate rsIDs to avoid >3 GB RAM OOM
snp_filter_file <- tempfile(fileext = ".txt")
writeLines(unique(pips$SNP), snp_filter_file)
on.exit(unlink(snp_filter_file), add = TRUE)

read_qtl_filtered <- function(path, snp_col_idx) {
  cmd_str <- sprintf(
    "bash -c 'awk \"NR==FNR{a[\\$1]=1;next} FNR==1 || (\\$%d in a)\" %s <(gzip -dc %s)'",
    snp_col_idx, shQuote(snp_filter_file), shQuote(path)
  )
  fread(cmd = cmd_str)
}

# Tubule & Glomerulus header: GeneID(1) Gene_Symbol(2) rsID(3) SNP(4) ...
tub_dt  <- read_qtl_filtered(opt$tubule_eqtl, 3L)
glom_dt <- read_qtl_filtered(opt$glom_eqtl, 3L)
# meQTL header: CpG(1) SNP(2) Ref(3) Alt(4) Beta(5) SE(6) Pvalue(7)
me_dt   <- read_qtl_filtered(opt$meqtl, 2L)

tub_hits <- merge(
  pips[, .(track, locus_id, locus_class, SNP, MAX_PIP)],
  tub_dt[, .(SNP = rsID, GeneID, Gene_Symbol, QTL_Ref = Ref, QTL_Alt = Alt,
             QTL_Beta = Beta, QTL_SE = Std, QTL_P = Pvalue, Compartment = "Tubule_eQTL")],
  by = "SNP", allow.cartesian = TRUE
)

glom_hits <- merge(
  pips[, .(track, locus_id, locus_class, SNP, MAX_PIP)],
  glom_dt[, .(SNP = rsID, GeneID, Gene_Symbol, QTL_Ref = Ref, QTL_Alt = Alt,
              QTL_Beta = Beta, QTL_SE = Std, QTL_P = Pvalue, Compartment = "Glomerulus_eQTL")],
  by = "SNP", allow.cartesian = TRUE
)

me_hits <- merge(
  pips[, .(track, locus_id, locus_class, SNP, MAX_PIP)],
  me_dt[, .(SNP = SNP, GeneID = CpG, Gene_Symbol = CpG, QTL_Ref = Ref, QTL_Alt = Alt,
            QTL_Beta = Beta, QTL_SE = SE, QTL_P = Pvalue, Compartment = "Kidney_meQTL")],
  by = "SNP", allow.cartesian = TRUE
)

all_hits <- rbindlist(list(tub_hits, glom_hits, me_hits), fill = TRUE)

eqtl_only <- all_hits[Compartment %in% c("Tubule_eQTL", "Glomerulus_eQTL")]
if (nrow(eqtl_only) > 0) {
  gene_comp <- eqtl_only[, .(
    in_tubule = any(Compartment == "Tubule_eQTL"),
    in_glom   = any(Compartment == "Glomerulus_eQTL"),
    max_pip   = max(MAX_PIP, na.rm = TRUE),
    min_qtl_p = min(QTL_P, na.rm = TRUE),
    loci      = paste(unique(locus_id), collapse = ";"),
    locus_classes = paste(unique(locus_class), collapse = ";"),
    tracks    = paste(unique(track), collapse = ";"),
    lead_qtl_snps = paste(unique(SNP[MAX_PIP >= 0.1]), collapse = ";")
  ), by = .(GeneID, Gene_Symbol)]

  gene_comp[, specificity := fifelse(
    in_tubule & in_glom, "Shared_Tubule_Glomerulus",
    fifelse(in_tubule, "Tubule_specific", "Glomerulus_specific")
  )]
  gene_comp <- gene_comp[order(-max_pip, min_qtl_p)]
} else {
  gene_comp <- data.table()
}

dir.create(dirname(opt$out), recursive = TRUE, showWarnings = FALSE)
fwrite(all_hits[order(-MAX_PIP, QTL_P)], opt$out, sep = "\t")
fwrite(gene_comp, opt$out_gene_summary, sep = "\t")

message("[map_susztak] Total SNP-QTL hits: ", nrow(all_hits),
        " (Tubule=", nrow(tub_hits), ", Glom=", nrow(glom_hits), ", meQTL=", nrow(me_hits), ")")
if (nrow(gene_comp) > 0) {
  print(table(gene_comp$specificity))
}
