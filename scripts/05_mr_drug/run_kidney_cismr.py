#!/usr/bin/env python3
"""
Stage 5a: Kidney-Compartment cis-MR using Susztak Lab Tubule (N=356) & Glomerulus (N=303)
cis-eQTL instruments against 3 GRCh38 renal outcomes:
  1. DKD_EUR_FinnGenR13 (Clinical DKD)
  2. eGFR_DM_CKDGen (DM-eGFR)
  3. UACR_DM_CKDGen (DM-UACR)
Runs Wald-ratio MR + Steiger directionality test (R2_exp > R2_out) + BH-FDR.
"""

import csv
import gzip
import math
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
MUNGED_DIR = PROJECT_ROOT / "data" / "processed" / "munged"
QTL_DIR = PROJECT_ROOT / "data" / "raw" / "qtl_susztak"
TABLES_DIR = PROJECT_ROOT / "results" / "tables"


def norm_p(z: float) -> float:
    return max(math.erfc(abs(z) / math.sqrt(2.0)), 1e-300)


def bh_fdr(pvals):
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    out = [1.0] * n
    prev = 1.0
    for rank in range(n - 1, -1, -1):
        idx = order[rank]
        val = min(prev, pvals[idx] * n / (rank + 1))
        out[idx] = val
        prev = val
    return out


def select_best_instruments(qtl_path: Path, target_genes: set, compartment_label: str, n_qtl: int):
    """Select strongest cis-eQTL SNP (min P, F > 10) per target gene."""
    best = {}
    with gzip.open(qtl_path, "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().strip().split("\t")
        idx = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            try:
                gsym = p[idx["Gene_Symbol"]]
                if gsym not in target_genes:
                    continue
                rsid = p[idx["rsID"]].strip()
                if not rsid.startswith("rs"):
                    continue
                beta = float(p[idx["Beta"]])
                se = float(p[idx["Std"]])
                pval = float(p[idx["Pvalue"]])
                if se <= 0:
                    continue
                f_stat = (beta / se) ** 2
                if f_stat < 10.0:
                    continue
                prev = best.get(gsym)
                if prev is None or pval < prev["qtl_p"]:
                    best[gsym] = {
                        "gene": gsym,
                        "gene_id": p[idx["GeneID"]],
                        "compartment": compartment_label,
                        "snp": rsid,
                        "qtl_a1": p[idx["Alt"]].upper(),
                        "qtl_a2": p[idx["Ref"]].upper(),
                        "qtl_beta": beta,
                        "qtl_se": se,
                        "qtl_p": pval,
                        "f_stat": f_stat,
                        "n_qtl": n_qtl,
                    }
            except (ValueError, IndexError):
                continue
    return list(best.values())


def load_outcome_subset(gz_path: Path, snp_set: set):
    out = {}
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        next(fh, None)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            snp = p[1]
            if snp in snp_set:
                out[snp] = {
                    "a1": p[3].upper(),
                    "a2": p[4].upper(),
                    "eaf": float(p[5]),
                    "beta": float(p[6]),
                    "se": float(p[7]),
                    "p": float(p[8]),
                    "n": float(p[9]),
                }
    return out


def main():
    target_genes = set()
    with open(TABLES_DIR / "susztak_target_gene_summary.tsv", "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            target_genes.add(row["Gene_Symbol"])

    ivs = []
    ivs.extend(select_best_instruments(QTL_DIR / "Kidney_eQTL.TubsigeQTLsFormated.txt.gz", target_genes, "Tubule_eQTL", 356))
    ivs.extend(select_best_instruments(QTL_DIR / "Kidney_eQTL.GlomsigeQTLsFormated.txt.gz", target_genes, "Glomerulus_eQTL", 303))
    snp_set = {iv["snp"] for iv in ivs}
    print(f"[cis-MR] Selected {len(ivs)} compartment instruments ({len(snp_set)} unique SNPs) across {len(target_genes)} target genes.", flush=True)

    outcomes = [
        ("Clinical_DKD_FinnGen", MUNGED_DIR / "DKD_EUR_FinnGenR13.tsv.gz"),
        ("DM_eGFR_CKDGen", MUNGED_DIR / "eGFR_DM_CKDGen.tsv.gz"),
        ("DM_UACR_CKDGen", MUNGED_DIR / "UACR_DM_CKDGen.tsv.gz"),
    ]

    all_rows = []
    for out_name, out_path in outcomes:
        out_map = load_outcome_subset(out_path, snp_set)
        sub_rows = []
        for iv in ivs:
            o = out_map.get(iv["snp"])
            if o is None:
                continue
            # Allele harmonization
            if iv["qtl_a1"] == o["a1"] and iv["qtl_a2"] == o["a2"]:
                b_out = o["beta"]
            elif iv["qtl_a1"] == o["a2"] and iv["qtl_a2"] == o["a1"]:
                b_out = -o["beta"]
            else:
                continue

            # Wald ratio MR estimate
            b_mr = b_out / iv["qtl_beta"]
            se_mr = abs(o["se"] / iv["qtl_beta"])
            z_mr = b_mr / se_mr
            p_mr = norm_p(z_mr)

            # Steiger directionality check via approx Z^2 / (Z^2 + N)
            z_exp = iv["qtl_beta"] / iv["qtl_se"]
            z_out = b_out / o["se"]
            r2_exp = (z_exp ** 2) / (z_exp ** 2 + iv["n_qtl"])
            r2_out = (z_out ** 2) / (z_out ** 2 + o["n"])
            steiger_ok = r2_exp > r2_out

            sub_rows.append({
                "gene": iv["gene"],
                "gene_id": iv["gene_id"],
                "compartment": iv["compartment"],
                "outcome": out_name,
                "iv_snp": iv["snp"],
                "f_stat": round(iv["f_stat"], 2),
                "qtl_beta": round(iv["qtl_beta"], 4),
                "qtl_p": iv["qtl_p"],
                "out_beta": round(b_out, 5),
                "out_p": o["p"],
                "mr_beta": round(b_mr, 4),
                "mr_se": round(se_mr, 4),
                "mr_pval": p_mr,
                "steiger_correct_dir": steiger_ok,
            })

        fdrs = bh_fdr([r["mr_pval"] for r in sub_rows])
        for r, q in zip(sub_rows, fdrs):
            r["mr_fdr"] = q
        all_rows.extend(sub_rows)

    all_rows.sort(key=lambda x: (x["mr_fdr"], x["mr_pval"]))
    out_file = TABLES_DIR / "kidney_compartment_cismr.tsv"
    cols = [
        "gene", "gene_id", "compartment", "outcome", "iv_snp", "f_stat",
        "qtl_beta", "qtl_p", "out_beta", "out_p", "mr_beta", "mr_se", "mr_pval", "mr_fdr", "steiger_correct_dir"
    ]
    with open(out_file, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(all_rows)
    n_sig = sum(1 for r in all_rows if r["mr_fdr"] < 0.05 and r["steiger_correct_dir"])
    print(f"[cis-MR] Tested {len(all_rows)} gene-compartment-outcome pairs; FDR<0.05 & Steiger=TRUE: {n_sig} -> {out_file.name}", flush=True)


if __name__ == "__main__":
    main()
