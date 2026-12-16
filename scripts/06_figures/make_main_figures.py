#!/usr/bin/env python3
"""
Generate publication-grade Main Figures 1-4 (300 dpi PNG + vector PDF)
from verified Stage 2-5 result tables in results/tables/.
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
TABLES_DIR = PROJECT_ROOT / "results" / "tables"
FIG_DIR = PROJECT_ROOT / "results" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "figure.dpi": 300,
})

CLASS_PALETTE = {
    "Class_I_KidneyIntrinsic": "#1f77b4",
    "Class_III_DMEnhanced": "#d62728",
    "Class_II_T2DMediated": "#ff7f0e",
}


def save_fig(fig, name: str):
    fig.savefig(FIG_DIR / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"[FIG] Saved {name}.png & {name}.pdf")


def make_fig1():
    df = pd.read_csv(TABLES_DIR / "Table_S1_DKD_Loci_Classification.tsv", sep="\t")
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    # 1a: Locus class counts
    ax = axes[0]
    counts = df["locus_class"].value_counts().reindex(
        ["Class_I_KidneyIntrinsic", "Class_III_DMEnhanced", "Class_II_T2DMediated"], fill_value=0
    )
    labels = ["Class I\nKidney-Intrinsic", "Class III\nDM-Enhanced", "Class II\nT2D-Mediated"]
    colors = [CLASS_PALETTE[k] for k in counts.index]
    bars = ax.bar(labels, counts.values, color=colors, width=0.58, edgecolor="#222222", linewidth=0.6)
    for b in bars:
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.5, f"{int(b.get_height())}",
                ha="center", va="bottom", fontsize=10, fontweight="bold")
    ax.set_ylabel("Number of Autosomal Loci")
    ax.set_title("a. Mechanistic Classification (n = 44)")
    ax.set_ylim(0, max(counts.values) + 4)
    sns.despine(ax=ax)

    # 1b: DM-eGFR vs Non-DM eGFR effect size
    ax = axes[1]
    sub = df.dropna(subset=["dm_egfr_beta", "nondm_egfr_beta"]).copy()
    for cls, grp in sub.groupby("locus_class"):
        ax.scatter(grp["nondm_egfr_beta"], grp["dm_egfr_beta"],
                   color=CLASS_PALETTE.get(cls, "#7f7f7f"), label=cls.replace("Class_", "C"),
                   s=52, alpha=0.88, edgecolors="white", linewidth=0.5)
    lim = max(abs(sub["nondm_egfr_beta"]).max(), abs(sub["dm_egfr_beta"]).max()) * 1.15
    ax.plot([-lim, lim], [-lim, lim], "--", color="#666666", lw=1, label="y = x (equal effect)")
    ax.axhline(0, color="#cccccc", lw=0.6)
    ax.axvline(0, color="#cccccc", lw=0.6)
    # Annotate top DM-enhanced loci
    top_dm = sub[sub["locus_class"] == "Class_III_DMEnhanced"].nsmallest(4, "p_het_dm_vs_nondm")
    for _, r in top_dm.iterrows():
        ax.annotate(r["lead_snp"], (r["nondm_egfr_beta"], r["dm_egfr_beta"]),
                    xytext=(4, 4), textcoords="offset points", fontsize=7.5, color="#990000")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("Non-DM eGFR Beta (CKDGen)")
    ax.set_ylabel("DM eGFR Beta (CKDGen)")
    ax.set_title("b. DM vs. Non-DM eGFR Effect Sizes")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    sns.despine(ax=ax)

    # 1c: Pre- vs Post-mtCOJO -log10(P)
    ax = axes[2]
    mt = df.dropna(subset=["eur_dkd_p", "p_mtcojo_cond_t2d"]).copy()
    mt["logp_pre"] = -np.log10(np.clip(mt["eur_dkd_p"], 1e-300, 1.0))
    mt["logp_post"] = -np.log10(np.clip(mt["p_mtcojo_cond_t2d"], 1e-300, 1.0))
    for cls, grp in mt.groupby("locus_class"):
        ax.scatter(grp["logp_pre"], grp["logp_post"],
                   color=CLASS_PALETTE.get(cls, "#7f7f7f"), s=50, alpha=0.88, edgecolors="white", linewidth=0.5)
    mx = max(mt["logp_pre"].max(), mt["logp_post"].max()) * 1.1
    ax.plot([0, mx], [0, mx], "--", color="#666666", lw=1)
    for _, r in mt.nlargest(3, "logp_pre").iterrows():
        ax.annotate(r["lead_snp"], (r["logp_pre"], r["logp_post"]),
                    xytext=(4, -6), textcoords="offset points", fontsize=7.5)
    ax.set_xlabel("Unconditioned EUR DKD -log10(P)")
    ax.set_ylabel("T2D-Conditioned mtCOJO -log10(P)")
    ax.set_title("c. GCTA-mtCOJO T2D Conditioning")
    sns.despine(ax=ax)

    fig.tight_layout()
    save_fig(fig, "Fig1_DKD_Loci_Architecture")


def make_fig2():
    tracks = [
        ("Single-EUR\n(DKD)", "results/tables/finemapping_summary_trackA.tsv", "single"),
        ("Track A\n(DKD EUR+EAS)", "results/tables/finemapping_summary_trackA.tsv", "multi"),
        ("Track B\n(DKD+eGFR)", "results/tables/finemapping_summary_trackB.tsv", "multi"),
        ("Track B-UACR\n(UACR+eGFR)", "results/tables/finemapping_summary_trackB_uacr.tsv", "multi"),
        ("Track C\n(DM-eGFR)", "results/tables/finemapping_summary_dm_egfr.tsv", "multi"),
    ]
    rows = []
    for label, path, mode in tracks:
        d = pd.read_csv(PROJECT_ROOT / path, sep="\t")
        if mode == "single":
            n_loci = int((d["single_n_cs"] > 0).sum())
            n_p05 = int((d["single_max_pip"] >= 0.5).sum())
        else:
            n_loci = int((d["susiex_n_cs"] > 0).sum())
            n_p05 = int(d["susiex_pip_ge_05"].sum())
        rows.append({"Track": label, "Loci_with_CS": n_loci, "Variants_PIP_05": n_p05})
    tdf = pd.DataFrame(rows)

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.0, 1.3]})

    # 2a: Track comparison
    ax = axes[0]
    x = np.arange(len(tdf))
    w = 0.36
    b1 = ax.bar(x - w / 2, tdf["Loci_with_CS"], width=w, label="Loci with >=1 95% CS", color="#2b5c8f")
    b2 = ax.bar(x + w / 2, tdf["Variants_PIP_05"], width=w, label="Variants with PIP >= 0.5", color="#e07b39")
    for b in list(b1) + list(b2):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.4, f"{int(b.get_height())}",
                ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(tdf["Track"], fontsize=8.5)
    ax.set_ylabel("Count")
    ax.set_title("a. Fine-Mapping Yield Across Tracks")
    ax.legend(frameon=False, fontsize=8.5)
    sns.despine(ax=ax)

    # 2b: Top 15 high-PIP variants colored by snATAC overlap
    ax = axes[1]
    hp_b = pd.read_csv(TABLES_DIR / "high_pip_variants_trackB.tsv", sep="\t")
    hp_b["Track"] = "TrackB"
    hp_c = pd.read_csv(TABLES_DIR / "high_pip_variants_dm_egfr.tsv", sep="\t")
    hp_c["Track"] = "TrackC"
    hp = pd.concat([hp_b[["SNP", "locus_id", "MAX_PIP", "Track"]], hp_c[["SNP", "locus_id", "MAX_PIP", "Track"]]], ignore_index=True)
    hp = hp.sort_values("MAX_PIP", ascending=False).drop_duplicates(subset=["SNP"]).head(15)

    atac = pd.read_csv(TABLES_DIR / "gse195460_snatac_snp_overlaps.tsv", sep="\t")
    atac_map = atac.set_index("SNP")["overlap_type"].to_dict()
    hp["snatac"] = hp["SNP"].map(lambda s: atac_map.get(s, "none"))
    hp = hp.iloc[::-1]

    atac_colors = {"exact_peak": "#d62728", "flank_250bp": "#ff7f0e", "none": "#7f7f7f"}
    bar_cols = [atac_colors[v] for v in hp["snatac"]]
    y = np.arange(len(hp))
    ax.barh(y, hp["MAX_PIP"], color=bar_cols, height=0.65, edgecolor="#222222", linewidth=0.5)
    ax.axvline(0.5, ls="--", color="#444444", lw=0.8)
    ax.axvline(0.8, ls=":", color="#444444", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['SNP']} ({r['Track']})" for _, r in hp.iterrows()], fontsize=8)
    ax.set_xlabel("Posterior Inclusion Probability (MAX_PIP)")
    ax.set_xlim(0, 1.08)
    ax.set_title("b. Top 15 Causal Candidates & Kidney snATAC Overlap", pad=28)
    from matplotlib.patches import Patch
    handles = [Patch(facecolor=atac_colors[k], label=k) for k in ["exact_peak", "flank_250bp", "none"]]
    ax.legend(handles=handles, frameon=False, fontsize=8.5,
              bbox_to_anchor=(0.5, 1.01), loc="lower center", ncol=3)
    sns.despine(ax=ax)

    fig.tight_layout()
    save_fig(fig, "Fig2_SuSiEx_Finemapping")


def make_fig3():
    gs = pd.read_csv(TABLES_DIR / "susztak_target_gene_summary.tsv", sep="\t")
    ct = pd.read_csv(TABLES_DIR / "gse195460_celltype_counts.tsv", sep="\t")
    de = pd.read_csv(TABLES_DIR / "gse195460_dkd_celltype_de.tsv", sep="\t")

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.2), gridspec_kw={"width_ratios": [1.05, 1.15]})

    # 3a: Susztak compartment eQTL specificity
    ax = axes[0]
    gs["neglog10p"] = -np.log10(np.clip(gs["min_qtl_p"], 1e-300, 1.0))
    spec_pal = {
        "Tubule_specific": "#1f77b4",
        "Glomerulus_specific": "#2ca02c",
        "Shared_Tubule_Glomerulus": "#9467bd",
    }
    for sp, grp in gs.groupby("specificity"):
        ax.scatter(grp["max_pip"], grp["neglog10p"], color=spec_pal.get(sp, "#555555"),
                   label=f"{sp} (n={len(grp)})", s=65, alpha=0.9, edgecolors="white", linewidth=0.6)
    top10 = gs.nlargest(10, "max_pip").sort_values("neglog10p", ascending=False).reset_index(drop=True)
    y_offsets = [4, 14, 2, 12, -2, -10, 6, -14, 10, -6]
    for idx, r in top10.iterrows():
        dy = y_offsets[idx % len(y_offsets)]
        ax.annotate(r["Gene_Symbol"], (r["max_pip"], r["neglog10p"]),
                    xytext=(10, dy), textcoords="offset points", fontsize=7.8,
                    arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6, shrinkA=0, shrinkB=2))
    ax.set_xlim(0.05, 1.18)
    ax.set_xlabel("Max SuSiEx PIP at Locus")
    ax.set_ylabel("Kidney eQTL -log10(min P)")
    ax.set_title("a. Susztak Compartment eQTL Target Genes (n = 30)")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    sns.despine(ax=ax)

    # 3b: GSE195460 DN vs Control DE heatmap for top FDR < 0.05 genes
    ax = axes[1]
    sig_de = de[de["fdr"] < 0.05].copy()
    top_genes = sig_de.groupby("gene")["fdr"].min().nsmallest(10).index.tolist()
    sub_de = de[de["gene"].isin(top_genes)].pivot_table(index="gene", columns="cell_type", values="log2FC", fill_value=0.0)
    sns.heatmap(sub_de, cmap="RdBu_r", center=0, annot=True, fmt=".2f", annot_kws={"size": 7.5},
                linewidths=0.4, cbar_kws={"label": "log2FC (DN / Control)"}, ax=ax)
    ax.set_title("b. GSE195460 Human DKD snRNA-seq DE (Top Genes)")
    ax.set_xlabel("Kidney Cell Type")
    ax.set_ylabel("")
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right", fontsize=8)

    fig.tight_layout()
    save_fig(fig, "Fig3_Compartment_QTL_and_SingleCell")


def make_fig4():
    sc = pd.read_csv(TABLES_DIR / "dkd_target_scorecard.tsv", sep="\t").head(20)
    mr = pd.read_csv(TABLES_DIR / "kidney_compartment_cismr.tsv", sep="\t")

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 6.2), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # 4a: 6-dimension scorecard heatmap
    ax = axes[0]
    dims = [
        "dim1_susiex_pip_ge_05",
        "dim2_kidney_meqtl",
        "dim3_compartment_eqtl",
        "dim4_snatac_open_chromatin",
        "dim5_dkd_scrna_de",
        "dim6_kidney_cismr",
    ]
    dim_labels = ["PIP>=0.5", "meQTL", "Comp_eQTL", "snATAC", "snRNA_DE", "cis-MR"]
    mat = sc[dims].astype(int).values
    sns.heatmap(mat, cmap=["#f0f0f0", "#2b5c8f"], cbar=False, linewidths=0.6, linecolor="white",
                xticklabels=dim_labels, yticklabels=[f"{r['gene']} ({r['total_score_max6']}/6)" for _, r in sc.iterrows()],
                ax=ax)
    ax.set_title("a. 6-Dimension DKD Target Scorecard (Top 20 Tier-1)")
    plt.setp(ax.get_xticklabels(), rotation=25, ha="right", fontsize=8.5)
    plt.setp(ax.get_yticklabels(), fontsize=8.5)

    # 4b: Top cis-MR forest plot
    ax = axes[1]
    mr_sig = mr[(mr["mr_fdr"] < 0.05) & (mr["steiger_correct_dir"] == True)].copy()
    mr_top = mr_sig.nsmallest(14, "mr_fdr").iloc[::-1]
    y = np.arange(len(mr_top))
    ax.errorbar(mr_top["mr_beta"], y, xerr=1.96 * mr_top["mr_se"], fmt="o",
                color="#1f77b4", ecolor="#555555", elinewidth=1.2, capsize=3, markersize=5.5)
    ax.axvline(0, ls="--", color="#888888", lw=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r['gene']} ({r['compartment'].replace('_eQTL','')}, {r['outcome'].replace('_CKDGen','').replace('_FinnGen','')})"
                        for _, r in mr_top.iterrows()], fontsize=8)
    ax.set_xlabel("Wald-Ratio cis-MR Effect (Beta +/- 95% CI)")
    ax.set_title("b. Top Kidney Compartment cis-MR Hits (FDR < 0.05)")
    sns.despine(ax=ax)

    fig.tight_layout()
    save_fig(fig, "Fig4_Target_Scorecard_and_cisMR")


def main():
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("=== All Main Figures 1-4 generated! ===")


if __name__ == "__main__":
    main()
