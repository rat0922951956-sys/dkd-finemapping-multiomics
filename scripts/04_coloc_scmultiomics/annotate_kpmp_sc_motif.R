#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(Seurat)
  library(motifbreakR)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(MotifDb)
})

option_list <- list(
  make_option("--high_pip", type = "character", default = "results/tables/high_pip_variants.tsv"),
  make_option("--snatac_peaks", type = "character", default = "data/raw/kpmp/KPMP_DKD_snATAC_peaks.bed"),
  make_option("--scrna_rds", type = "character", default = "data/raw/kpmp/KPMP_DKD_snRNA_Seurat.rds"),
  make_option("--coloc_hits", type = "character", default = "results/tables/coloc_kidney_qtl.tsv"),
  make_option("--out", type = "character", default = "results/tables/kpmp_sc_motif_annotations.tsv"),
  make_option("--pip_thresh", type = "numeric", default = 0.1)
)
opt <- parse_args(OptionParser(option_list = option_list))

if (!file.exists(opt$high_pip)) stop("Missing high_pip file: ", opt$high_pip)
snps <- fread(opt$high_pip)
if (nrow(snps) == 0) {
  fwrite(data.table(), opt$out, sep = "\t")
  message("[annotate_kpmp] No high-PIP variants found; wrote empty table.")
  quit(save = "no", status = 0)
}

snps <- snps[MAX_PIP >= opt$pip_thresh]
snps[, chr_ucsc := ifelse(grepl("^chr", CHR), as.character(CHR), paste0("chr", CHR))]

# 1. Intersect high-PIP SNPs with KPMP/Wilson DKD snATAC-seq chromatin accessibility peaks
snps[, in_dkd_snatac := FALSE]
snps[, snatac_peak_id := NA_character_]
if (file.exists(opt$snatac_peaks)) {
  peaks <- rtracklayer::import(opt$snatac_peaks, format = "BED")
  snp_gr <- GenomicRanges::GRanges(
    seqnames = snps$chr_ucsc,
    ranges = IRanges::IRanges(start = snps$BP, end = snps$BP),
    SNP = snps$SNP
  )
  ov <- GenomicRanges::findOverlaps(snp_gr, peaks)
  if (length(ov) > 0) {
    hit_idx <- S4Vectors::queryHits(ov)
    subj_idx <- S4Vectors::subjectHits(ov)
    snps$in_dkd_snatac[hit_idx] <- TRUE
    snps$snatac_peak_id[hit_idx] <- paste0(
      as.character(seqnames(peaks)[subj_idx]), ":",
      start(peaks)[subj_idx], "-", end(peaks)[subj_idx]
    )
  }
  message("[annotate_kpmp] SNPs overlapping DKD snATAC peaks: ", sum(snps$in_dkd_snatac))
} else {
  message("[SKIP] snATAC peak BED not found: ", opt$snatac_peaks)
}

# 2. Predict transcription factor binding disruption via motifbreakR (for PIP >= 0.5 or ATAC-overlapping SNPs)
cand_rsids <- unique(snps[grepl("^rs", SNP) & (MAX_PIP >= 0.5 | in_dkd_snatac), SNP])
motif_summary <- data.table(SNP = character(), disrupted_tf = character(), motif_effect = character())

if (length(cand_rsids) > 0) {
  message("[motifbreakR] Testing ", length(cand_rsids), " candidate rsIDs...")
  snps_mb <- tryCatch(
    motifbreakR::snps.from.rsid(
      rsid = cand_rsids,
      dbSNP = SNPlocs.Hsapiens.dbSNP155.GRCh38::SNPlocs.Hsapiens.dbSNP155.GRCh38,
      search.genome = BSgenome.Hsapiens.UCSC.hg38
    ),
    error = function(e) { warning("motifbreakR rsid lookup failed: ", e$message); NULL }
  )
  if (!is.null(snps_mb) && length(snps_mb) > 0) {
    jaspar_motifs <- MotifDb::subset(MotifDb::MotifDb, organism == "Hsapiens" & dataSource == "jaspar2022")
    mb_res <- motifbreakR::motifbreakR(
      snpList = snps_mb,
      filterp = TRUE,
      pwmList = jaspar_motifs,
      threshold = 1e-4,
      method = "ic",
      bkg = c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)
    )
    if (length(mb_res) > 0) {
      mb_dt <- as.data.table(mcols(mb_res))
      mb_dt[, SNP := names(mb_res)]
      mb_strong <- mb_dt[effect == "strong"]
      if (nrow(mb_strong) > 0) {
        motif_summary <- mb_strong[, .(
          disrupted_tf = paste(unique(geneSymbol), collapse = ";"),
          motif_effect = "strong"
        ), by = SNP]
      }
    }
  }
}

snps_annot <- merge(snps, motif_summary, by = "SNP", all.x = TRUE)

# 3. Query KPMP Seurat snRNA-seq object for DKD vs Healthy differential expression of colocalized genes
if (file.exists(opt$scrna_rds) && file.exists(opt$coloc_hits)) {
  coloc_dt <- fread(opt$coloc_hits)
  target_genes <- unique(coloc_dt[coloc_hit == TRUE, gene_or_feature])
  if (length(target_genes) > 0) {
    seu <- readRDS(opt$scrna_rds)
    avail_genes <- intersect(target_genes, rownames(seu))
    message("[KPMP-snRNA] Evaluating ", length(avail_genes), " colocalized target genes across cell types...")
    # Expect metadata columns 'cell_type' and 'disease_status' (adjust to your KPMP object schema)
    if (all(c("cell_type", "disease_status") %in% colnames(seu@meta.data)) && length(avail_genes) > 0) {
      de_list <- list()
      for (ct in unique(seu$cell_type)) {
        sub_obj <- subset(seu, subset = cell_type == ct)
        Idents(sub_obj) <- "disease_status"
        if (length(unique(Idents(sub_obj))) >= 2) {
          mk <- tryCatch(
            Seurat::FindMarkers(sub_obj, ident.1 = "DKD", ident.2 = "Healthy",
                                features = avail_genes, logfc.threshold = 0.1, min.pct = 0.05),
            error = function(e) NULL
          )
          if (!is.null(mk) && nrow(mk) > 0) {
            mk$gene <- rownames(mk)
            mk$cell_type <- ct
            de_list[[ct]] <- as.data.table(mk)
          }
        }
      }
      if (length(de_list) > 0) {
        fwrite(rbindlist(de_list, fill = TRUE), "results/tables/kpmp_dkd_celltype_de.tsv", sep = "\t")
      }
    }
  }
} else {
  message("[SKIP] KPMP snRNA RDS or coloc hits missing; skipping single-cell DE query.")
}

dir.create(dirname(opt$out), recursive = TRUE, showWarnings = FALSE)
fwrite(snps_annot[order(-MAX_PIP)], opt$out, sep = "\t")
message("[annotate_kpmp] Saved SNP multi-omic annotations to ", opt$out)
