#!/usr/bin/env python3
"""
Stage 4b: Analyze GSE195460 Human Diabetic Nephropathy snRNA-seq & snATAC-seq matrices.
  1. snATAC-seq open chromatin overlap for all SuSiEx PIP >= 0.1 candidate SNPs.
  2. snRNA-seq QC, canonical kidney cell-type annotation, and DN vs Control
     Wilcoxon differential expression for all 30 Susztak eQTL target genes.
"""

import csv
import glob
import os
from pathlib import Path
import h5py
import numpy as np
from scipy import sparse, stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
H5_DIR = PROJECT_ROOT / "data" / "raw" / "kpmp" / "GSE195460"
TABLES_DIR = PROJECT_ROOT / "results" / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)


def load_10x_h5(path: Path):
    """Read 10x CellRanger v3 HDF5 feature/peak matrix as CSC/CSR sparse matrix + feature names/ids."""
    with h5py.File(path, "r") as f:
        if "matrix" in f:
            grp = f["matrix"]
        else:
            grp = f[list(f.keys())[0]]
        data = grp["data"][:]
        indices = grp["indices"][:]
        indptr = grp["indptr"][:]
        shape = tuple(grp["shape"][:])
        feats = grp["features"]
        feat_names = [x.decode("utf-8", errors="replace") for x in feats["name"][:]]
        feat_ids = [x.decode("utf-8", errors="replace") for x in feats["id"][:]]
        mat = sparse.csc_matrix((data, indices, indptr), shape=shape)
    return mat, feat_names, feat_ids


def parse_peak_str(pk: str):
    """Parse peak string like 'chr1:10000-10500' or 'chr1_10000_10500' -> (chr_int, start, end)."""
    s = pk.replace("_", ":").replace("-", ":")
    parts = s.split(":")
    if len(parts) < 3:
        return None
    c_str = parts[0].replace("chr", "")
    if not c_str.isdigit():
        return None
    try:
        return int(c_str), int(parts[1]), int(parts[2])
    except ValueError:
        return None


def analyze_snatac():
    peak_files = sorted(H5_DIR.glob("*_filtered_peak_bc_matrix.h5"))
    if not peak_files:
        print("[snATAC] No peak h5 files found; skipping.")
        return set()

    # Build per-chromosome sorted interval arrays across all Control1..5 snATAC peak sets
    peaks_by_chr = {c: set() for c in range(1, 23)}
    for pf in peak_files:
        _, feat_names, feat_ids = load_10x_h5(pf)
        for pk in feat_ids:
            parsed = parse_peak_str(pk)
            if parsed is not None:
                c, s, e = parsed
                if 1 <= c <= 22:
                    peaks_by_chr[c].add((s, e, pk))
        print(f"[snATAC] Loaded peaks from {pf.name}: {len(feat_ids):,} features", flush=True)

    # Sort intervals per chr
    chr_intervals = {}
    for c in range(1, 23):
        lst = sorted(peaks_by_chr[c])
        chr_intervals[c] = lst

    # Load loci chromosome map
    locus_chr = {}
    with open(PROJECT_ROOT / "data" / "processed" / "loci" / "loci_list.tsv", "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            locus_chr[row["locus_id"]] = int(row["chr"])

    # Load all PIP >= 0.1 SNPs across all 4 tracks
    pip_files = [
        ("TrackA_ClinicalDKD", TABLES_DIR / "high_pip_variants_trackA.tsv"),
        ("TrackB_RenalAnchor", TABLES_DIR / "high_pip_variants_trackB.tsv"),
        ("TrackB_UACR_RenalAnchor", TABLES_DIR / "high_pip_variants_trackB_uacr.tsv"),
        ("TrackC_DM_eGFR", TABLES_DIR / "high_pip_variants_dm_egfr.tsv"),
    ]

    overlaps = []
    overlapping_loci = set()
    for track, pf in pip_files:
        if not pf.exists() or pf.stat().st_size == 0:
            continue
        with open(pf, "rt", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                pip = float(row["MAX_PIP"])
                if pip < 0.1:
                    continue
                lid = row["locus_id"]
                c = locus_chr.get(lid)
                bp = int(row["BP"])
                snp = row["SNP"]
                if c is None:
                    continue
                # Check interval overlap (with +/- 250 bp regulatory flank optional exact vs +/-250bp)
                exact_hits = []
                flank_hits = []
                for s, e, pk in chr_intervals.get(c, []):
                    if s > bp + 250:
                        break
                    if s <= bp <= e:
                        exact_hits.append(pk)
                    elif (s - 250) <= bp <= (e + 250):
                        flank_hits.append(pk)
                if exact_hits or flank_hits:
                    overlapping_loci.add(lid)
                    overlaps.append({
                        "track": track,
                        "locus_id": lid,
                        "chr": c,
                        "BP": bp,
                        "SNP": snp,
                        "MAX_PIP": pip,
                        "overlap_type": "exact_peak" if exact_hits else "flank_250bp",
                        "snatac_peaks": ";".join((exact_hits or flank_hits)[:5]),
                    })

    out_path = TABLES_DIR / "gse195460_snatac_snp_overlaps.tsv"
    with open(out_path, "wt", encoding="utf-8", newline="") as fh:
        cols = ["track", "locus_id", "chr", "BP", "SNP", "MAX_PIP", "overlap_type", "snatac_peaks"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        overlaps.sort(key=lambda x: -x["MAX_PIP"])
        w.writerows(overlaps)
    print(f"[snATAC] Overlapping PIP>=0.1 SNP-track rows: {len(overlaps)} across {len(overlapping_loci)} loci -> {out_path.name}", flush=True)
    return overlapping_loci


def bh_fdr(pvals):
    n = len(pvals)
    if n == 0:
        return []
    order = np.argsort(pvals)
    ranked = np.empty(n, dtype=float)
    prev = 1.0
    for rank_idx in range(n - 1, -1, -1):
        orig_idx = order[rank_idx]
        val = min(prev, pvals[orig_idx] * n / (rank_idx + 1))
        ranked[orig_idx] = val
        prev = val
    return ranked.tolist()


def analyze_snrna():
    rna_files = sorted(H5_DIR.glob("*_filtered_feature_bc_matrix.h5"))
    if not rna_files:
        print("[snRNA] No RNA h5 files found; skipping.")
        return

    # Load target genes from Stage 4a
    target_genes = []
    with open(TABLES_DIR / "susztak_target_gene_summary.tsv", "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            target_genes.append(row["Gene_Symbol"])
    target_genes = sorted(set(target_genes))

    # Canonical kidney marker genes for cell-type assignment
    markers = {
        "PT": ["LRP2", "CUBN", "SLC5A2", "ALDOB"],
        "TAL": ["UMOD", "SLC12A1", "CASR"],
        "DCT": ["SLC12A3", "TRPM6"],
        "CD_PC": ["AQP2", "SCNN1G", "FXYD4"],
        "Podocyte": ["NPHS1", "NPHS2", "PODXL"],
        "Endothelial": ["EMCN", "PECAM1", "KDR", "FLT1"],
        "Mesangial_Fib": ["PDGFRB", "ACTA2", "COL1A1"],
        "Immune": ["PTPRC", "CD163", "CD3E"],
    }
    all_needed = sorted(set(target_genes + [g for gl in markers.values() for g in gl]))

    # Accumulate per-gene normalized expression vectors split by group (Control vs DN) and cell_type
    expr_store = {}  # (cell_type, group) -> dict[gene -> list of np.ndarray]
    ct_counts = {}   # (sample, group, cell_type) -> count

    for rf in rna_files:
        sample = rf.name.replace("_filtered_feature_bc_matrix.h5", "").replace("GSE195460_", "")
        group = "DN" if sample.startswith("DN") else "Control"

        mat, feat_names, _ = load_10x_h5(rf)  # shape: n_genes x n_cells (CSC: col-sliced by cell)
        feat_names_arr = np.array(feat_names)
        name_to_idx = {}
        for idx, gname in enumerate(feat_names):
            if gname not in name_to_idx:
                name_to_idx[gname] = idx

        # Per-cell QC: total counts, n_genes detected, pct_mt
        total_counts = np.asarray(mat.sum(axis=0)).ravel()
        n_genes = np.asarray((mat > 0).sum(axis=0)).ravel()
        mt_idx = [i for i, g in enumerate(feat_names) if g.startswith("MT-")]
        mt_counts = np.asarray(mat[mt_idx, :].sum(axis=0)).ravel() if mt_idx else np.zeros_like(total_counts)
        pct_mt = np.where(total_counts > 0, 100.0 * mt_counts / total_counts, 100.0)

        keep_cells = np.where((n_genes >= 300) & (total_counts >= 500) & (pct_mt < 10.0))[0]
        if len(keep_cells) == 0:
            continue

        # Convert to CSR for fast row slicing of needed genes on kept cells
        sub_csr = mat[:, keep_cells].tocsr()
        lib_sizes = total_counts[keep_cells]
        scale = 10000.0 / lib_sizes

        # Extract log1p(CP10K) for marker + target genes only (tiny memory footprint!)
        gene_expr = {}
        for g in all_needed:
            if g in name_to_idx:
                raw_vec = sub_csr[name_to_idx[g], :].toarray().ravel()
                gene_expr[g] = np.log1p(raw_vec * scale)

        # Assign cell type by max average marker score (require score > 0.25 else "Other_Tubule")
        n_kept = len(keep_cells)
        ct_names = list(markers.keys())
        score_mat = np.zeros((len(ct_names), n_kept), dtype=float)
        for ci, ct in enumerate(ct_names):
            avail = [gene_expr[m] for m in markers[ct] if m in gene_expr]
            if avail:
                score_mat[ci, :] = np.mean(avail, axis=0)

        best_idx = np.argmax(score_mat, axis=0)
        best_val = np.max(score_mat, axis=0)
        cell_types = np.where(best_val >= 0.25, np.array(ct_names)[best_idx], "Other_Epithelial")

        for ct in np.unique(cell_types):
            mask = cell_types == ct
            cnt = int(mask.sum())
            ct_counts[(sample, group, ct)] = cnt
            key = (ct, group)
            if key not in expr_store:
                expr_store[key] = {g: [] for g in target_genes}
            for g in target_genes:
                if g in gene_expr:
                    expr_store[key][g].append(gene_expr[g][mask])

        print(f"[snRNA] {sample} ({group}): kept {n_kept:,}/{mat.shape[1]:,} nuclei", flush=True)

    # Save cell-type counts
    cnt_path = TABLES_DIR / "gse195460_celltype_counts.tsv"
    with open(cnt_path, "wt", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample", "group", "cell_type", "n_nuclei"])
        for (s, grp, ct), cnt in sorted(ct_counts.items()):
            w.writerow([s, grp, ct, cnt])

    # Run DN vs Control Wilcoxon DE across ALL nuclei ("All_Nuclei") + each specific cell type
    all_cts = sorted(set(ct for ct, _ in expr_store.keys()))
    de_rows = []
    for ct in ["All_Nuclei"] + all_cts:
        for g in target_genes:
            if ct == "All_Nuclei":
                dn_vecs = [v for (c_k, grp_k), d in expr_store.items() if grp_k == "DN" for v in d.get(g, [])]
                ctrl_vecs = [v for (c_k, grp_k), d in expr_store.items() if grp_k == "Control" for v in d.get(g, [])]
            else:
                dn_vecs = expr_store.get((ct, "DN"), {}).get(g, [])
                ctrl_vecs = expr_store.get((ct, "Control"), {}).get(g, [])

            if not dn_vecs or not ctrl_vecs:
                continue
            x_dn = np.concatenate(dn_vecs)
            x_ctrl = np.concatenate(ctrl_vecs)
            if len(x_dn) < 20 or len(x_ctrl) < 20:
                continue

            mean_dn = float(np.mean(x_dn))
            mean_ctrl = float(np.mean(x_ctrl))
            pct_dn = float(np.mean(x_dn > 0))
            pct_ctrl = float(np.mean(x_ctrl > 0))
            if pct_dn < 0.01 and pct_ctrl < 0.01:
                continue

            # Approximate log2FC in CP10K space
            log2fc = float(np.log2((np.expm1(mean_dn) + 0.1) / (np.expm1(mean_ctrl) + 0.1)))
            _, pval = stats.ranksums(x_dn, x_ctrl)
            de_rows.append({
                "cell_type": ct,
                "gene": g,
                "n_dn": len(x_dn),
                "n_ctrl": len(x_ctrl),
                "mean_dn": round(mean_dn, 4),
                "mean_ctrl": round(mean_ctrl, 4),
                "pct_dn": round(pct_dn, 3),
                "pct_ctrl": round(pct_ctrl, 3),
                "log2FC": round(log2fc, 4),
                "pval": float(pval),
            })

    # Apply BH FDR across all tested (cell_type, gene) pairs
    fdrs = bh_fdr([r["pval"] for r in de_rows])
    for r, q in zip(de_rows, fdrs):
        r["fdr"] = q
    de_rows.sort(key=lambda x: (x["fdr"], -abs(x["log2FC"])))

    de_path = TABLES_DIR / "gse195460_dkd_celltype_de.tsv"
    cols = ["cell_type", "gene", "n_dn", "n_ctrl", "mean_dn", "mean_ctrl", "pct_dn", "pct_ctrl", "log2FC", "pval", "fdr"]
    with open(de_path, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(de_rows)
    n_sig = sum(1 for r in de_rows if r["fdr"] < 0.05)
    print(f"[snRNA] Tested {len(de_rows)} gene-celltype pairs; FDR < 0.05 hits: {n_sig} -> {de_path.name}", flush=True)


def main():
    analyze_snatac()
    analyze_snrna()


if __name__ == "__main__":
    main()
