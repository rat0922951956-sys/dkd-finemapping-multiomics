#!/usr/bin/env python3
"""
Build unified, non-overlapping autosomal DKD & DM-Renal Loci Catalog (excluding MHC chr6:25-34 Mb)
by clumping and merging independent loci across:
  - Clinical DKD (IVW_DKD_CROSS.tsv.gz): P < 1e-6 (tagged Clinical_DKD_GWS if <5e-8, else Suggestive)
  - DM-stratified eGFR (eGFR_DM_CKDGen.tsv.gz, Winkler 2022): P < 5e-8 (tagged DM_eGFR_GWS)
  - DM-stratified UACR (UACR_DM_CKDGen.tsv.gz, Teumer 2019): P < 5e-8 (tagged DM_UACR_GWS)
"""

import gzip
import subprocess
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
MUNGED_DIR = PROJECT_ROOT / "data" / "processed" / "munged"
META_DIR = PROJECT_ROOT / "data" / "processed" / "mtcojo"
LOCI_DIR = PROJECT_ROOT / "data" / "processed" / "loci"
LOCI_DIR.mkdir(parents=True, exist_ok=True)

HALF_WIN = 500_000
MHC_CHR = 6
MHC_START = 25_000_000
MHC_END = 34_000_000


def clump_stream(gz_path: Path, p_thresh: float, source_tag_fn):
    hits = []
    proc = subprocess.Popen(["gzip", "-dc", str(gz_path)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    next(proc.stdout, None)
    for line in proc.stdout:
        p = line.rstrip("\n").split("\t")
        try:
            c = int(p[0])
            snp = p[1]
            bp = int(p[2])
            pval = float(p[8])
        except (ValueError, IndexError):
            continue
        if not (1 <= c <= 22):
            continue
        if c == MHC_CHR and MHC_START <= bp <= MHC_END:
            continue
        if pval < p_thresh:
            hits.append((pval, c, bp, snp, source_tag_fn(pval)))
    proc.wait()

    hits.sort(key=lambda x: x[0])
    loci = []
    used = [False] * len(hits)
    for i, (p_i, c_i, bp_i, snp_i, tag_i) in enumerate(hits):
        if used[i]:
            continue
        for j, (_, c_j, bp_j, _, _) in enumerate(hits):
            if not used[j] and c_j == c_i and abs(bp_j - bp_i) <= HALF_WIN:
                used[j] = True
        s_bp = max(1, bp_i - HALF_WIN)
        e_bp = bp_i + HALF_WIN
        if c_i == MHC_CHR and not (e_bp < MHC_START or s_bp > MHC_END):
            continue
        loci.append({
            "chr": c_i,
            "start": s_bp,
            "end": e_bp,
            "lead_snp": snp_i,
            "lead_bp": bp_i,
            "lead_p": p_i,
            "source": tag_i,
        })
    return loci


def main():
    dkd_loci = clump_stream(
        META_DIR / "IVW_DKD_CROSS.tsv.gz",
        1e-6,
        lambda pv: "Clinical_DKD_GWS" if pv < 5e-8 else "Clinical_DKD_Suggestive",
    )
    egfr_loci = clump_stream(
        MUNGED_DIR / "eGFR_DM_CKDGen.tsv.gz",
        5e-8,
        lambda pv: "DM_eGFR_GWS",
    )
    uacr_loci = clump_stream(
        MUNGED_DIR / "UACR_DM_CKDGen.tsv.gz",
        5e-8,
        lambda pv: "DM_UACR_GWS",
    )

    print(
        f"[build_multi_axis_loci] Raw autosomal loci: Clinical_DKD(P<1e-6)={len(dkd_loci)}, "
        f"DM_eGFR(P<5e-8)={len(egfr_loci)}, DM_UACR(P<5e-8)={len(uacr_loci)}",
        flush=True,
    )

    # Merge overlapping intervals across axes (prioritize Clinical_DKD lead when overlapping, or smallest P)
    all_raw = dkd_loci + egfr_loci + uacr_loci
    # Sort so Clinical_DKD_GWS comes first, then smallest P
    priority = {"Clinical_DKD_GWS": 0, "DM_eGFR_GWS": 1, "DM_UACR_GWS": 1, "Clinical_DKD_Suggestive": 2}
    all_raw.sort(key=lambda x: (priority.get(x["source"], 9), x["lead_p"]))

    merged = []
    for item in all_raw:
        matched = False
        for m in merged:
            if m["chr"] == item["chr"] and not (item["end"] < m["start"] or item["start"] > m["end"]):
                m["start"] = min(m["start"], item["start"])
                m["end"] = max(m["end"], item["end"])
                if item["source"] not in m["sources"]:
                    m["sources"].append(item["source"])
                matched = True
                break
        if not matched:
            merged.append({
                "chr": item["chr"],
                "start": item["start"],
                "end": item["end"],
                "lead_snp": item["lead_snp"],
                "lead_bp": item["lead_bp"],
                "lead_p": item["lead_p"],
                "sources": [item["source"]],
            })

    merged.sort(key=lambda x: (x["chr"], x["start"]))
    out_path = LOCI_DIR / "raw_multi_axis_loci.tsv"
    with open(out_path, "wt", encoding="utf-8") as fh:
        fh.write("locus_id\tchr\tstart\tend\tlead_snp\tlead_bp\tlead_p\tregion_type\tdiscovery_sources\n")
        for m in merged:
            lid = f"chr{m['chr']}_{m['start']}_{m['end']}"
            srcs = ",".join(m["sources"])
            fh.write(
                f"{lid}\t{m['chr']}\t{m['start']}\t{m['end']}\t"
                f"{m['lead_snp']}\t{m['lead_bp']}\t{m['lead_p']:.6g}\tAUTOSOMAL\t{srcs}\n"
            )
    print(f"[build_multi_axis_loci] Merged unique non-MHC autosomal loci: {len(merged)} -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
