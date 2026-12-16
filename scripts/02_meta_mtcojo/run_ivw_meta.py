#!/usr/bin/env python3
"""
Fast, low-RAM chromosome-by-chromosome Inverse-Variance Weighted (IVW) fixed-effects
meta-analysis with Cochran's Q heterogeneity test across EUR (FinnGen R13) & EAS (BBJ).
Outputs:
  - data/processed/mtcojo/IVW_DKD_CROSS.tsv.gz
  - data/processed/loci/raw_meta_loci.tsv   (autosomal, non-MHC, P < 5e-8, +/-500 kb)
  - data/processed/loci/mhc_loci.tsv        (chr6:25000000-34000000 excluded from SuSiEx)
"""

import gzip
import math
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
MUNGED_DIR = PROJECT_ROOT / "data" / "processed" / "munged"
META_DIR = PROJECT_ROOT / "data" / "processed" / "mtcojo"
LOCI_DIR = PROJECT_ROOT / "data" / "processed" / "loci"
META_DIR.mkdir(parents=True, exist_ok=True)
LOCI_DIR.mkdir(parents=True, exist_ok=True)

EUR_PATH = MUNGED_DIR / "DKD_EUR_FinnGenR13.tsv.gz"
EAS_PATH = MUNGED_DIR / "DKD_EAS_BBJ.tsv.gz"

P_THRESH = 5e-8
HALF_WIN = 500_000
MHC_CHR = 6
MHC_START = 25_000_000
MHC_END = 34_000_000


def norm_sf_two_sided_p(z: float) -> float:
    """Accurate two-sided normal p-value using math.erfc (handles extreme Z without underflow to 0 until ~1e-308)."""
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return max(p, 1e-300)


def split_by_chr(gz_path: Path, out_dir: str, tag: str):
    fhs = {}
    for c in range(1, 23):
        fhs[c] = open(os.path.join(out_dir, f"{tag}_chr{c}.tsv"), "wt", encoding="utf-8", buffering=1 << 19)
    proc = subprocess.Popen(["gzip", "-dc", str(gz_path)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    next(proc.stdout, None)
    for line in proc.stdout:
        tab = line.find("\t")
        if tab <= 0:
            continue
        try:
            c = int(line[:tab])
            if 1 <= c <= 22:
                fhs[c].write(line)
        except ValueError:
            continue
    proc.wait()
    for fh in fhs.values():
        fh.close()


def main():
    if not EUR_PATH.exists() or not EAS_PATH.exists():
        raise FileNotFoundError(f"Missing munged files: {EUR_PATH} or {EAS_PATH}")

    tmpdir = tempfile.mkdtemp(prefix="ivw_meta_")
    try:
        print("[IVW-Meta] Splitting EUR & EAS munged files by chromosome...", flush=True)
        split_by_chr(EUR_PATH, tmpdir, "eur")
        split_by_chr(EAS_PATH, tmpdir, "eas")

        meta_tmp = os.path.join(tmpdir, "IVW_DKD_CROSS.tsv")
        f_out = open(meta_tmp, "wt", encoding="utf-8", buffering=1 << 20)
        f_out.write("CHR\tSNP\tBP\tA1\tA2\tEAF\tBETA\tSE\tP\tN\tN_STUDIES\tP_HET\n")

        sig_hits = []
        total_snps = 0

        for c in range(1, 23):
            eur_map = {}
            with open(os.path.join(tmpdir, f"eur_chr{c}.tsv"), "rt", encoding="utf-8") as fe:
                for line in fe:
                    p = line.rstrip("\n").split("\t")
                    # CHR SNP BP A1 A2 EAF BETA SE P N
                    eur_map[p[1]] = (int(p[2]), p[3], p[4], float(p[5]), float(p[6]), float(p[7]), float(p[8]), float(p[9]))

            eas_seen = set()
            with open(os.path.join(tmpdir, f"eas_chr{c}.tsv"), "rt", encoding="utf-8") as fa:
                for line in fa:
                    p = line.rstrip("\n").split("\t")
                    snp = p[1]
                    bp_a = int(p[2])
                    a1_a, a2_a = p[3], p[4]
                    eaf_a, b_a, se_a, p_a, n_a = float(p[5]), float(p[6]), float(p[7]), float(p[8]), float(p[9])

                    if snp in eur_map:
                        bp_e, a1_e, a2_e, eaf_e, b_e, se_e, p_e, n_e = eur_map[snp]
                        if a1_a == a1_e and a2_a == a2_e:
                            b_a_aln = b_a
                        elif a1_a == a2_e and a2_a == a1_e:
                            b_a_aln = -b_a
                            eaf_a = 1.0 - eaf_a
                        else:
                            # Incompatible alleles: emit EUR only
                            continue

                        eas_seen.add(snp)
                        w_e = 1.0 / (se_e * se_e)
                        w_a = 1.0 / (se_a * se_a)
                        w_sum = w_e + w_a
                        b_meta = (w_e * b_e + w_a * b_a_aln) / w_sum
                        se_meta = math.sqrt(1.0 / w_sum)
                        z_meta = b_meta / se_meta
                        p_meta = norm_sf_two_sided_p(z_meta)
                        q_stat = w_e * (b_e - b_meta) ** 2 + w_a * (b_a_aln - b_meta) ** 2
                        p_het = math.erfc(math.sqrt(q_stat) / math.sqrt(2.0))
                        n_tot = n_e + n_a
                        eaf_meta = (n_e * eaf_e + n_a * eaf_a) / n_tot
                        f_out.write(f"{c}\t{snp}\t{bp_e}\t{a1_e}\t{a2_e}\t{eaf_meta:.6g}\t{b_meta:.6g}\t{se_meta:.6g}\t{p_meta:.6g}\t{n_tot:.2f}\t2\t{p_het:.6g}\n")
                        total_snps += 1
                        if p_meta < P_THRESH:
                            sig_hits.append((p_meta, c, bp_e, snp))
                    else:
                        f_out.write(f"{c}\t{snp}\t{bp_a}\t{a1_a}\t{a2_a}\t{eaf_a:.6g}\t{b_a:.6g}\t{se_a:.6g}\t{p_a:.6g}\t{n_a:.2f}\t1\t1.0\n")
                        total_snps += 1
                        if p_a < P_THRESH:
                            sig_hits.append((p_a, c, bp_a, snp))

            # Emit EUR-only SNPs
            for snp, (bp_e, a1_e, a2_e, eaf_e, b_e, se_e, p_e, n_e) in eur_map.items():
                if snp not in eas_seen:
                    f_out.write(f"{c}\t{snp}\t{bp_e}\t{a1_e}\t{a2_e}\t{eaf_e:.6g}\t{b_e:.6g}\t{se_e:.6g}\t{p_e:.6g}\t{n_e:.2f}\t1\t1.0\n")
                    total_snps += 1
                    if p_e < P_THRESH:
                        sig_hits.append((p_e, c, bp_e, snp))

        f_out.close()
        subprocess.run(["gzip", "-1", "-f", meta_tmp], check=True)
        shutil.move(meta_tmp + ".gz", str(META_DIR / "IVW_DKD_CROSS.tsv.gz"))
        print(f"[IVW-Meta] Total meta SNPs: {total_snps:,} | Genome-wide sig SNPs (P<5e-8): {len(sig_hits):,}", flush=True)

        # Greedy +/-500 kb clumping
        sig_hits.sort(key=lambda x: x[0])
        loci = []
        used = [False] * len(sig_hits)
        for i, (p_i, c_i, bp_i, snp_i) in enumerate(sig_hits):
            if used[i]:
                continue
            for j, (_, c_j, bp_j, _) in enumerate(sig_hits):
                if not used[j] and c_j == c_i and abs(bp_j - bp_i) <= HALF_WIN:
                    used[j] = True
            s_bp = max(1, bp_i - HALF_WIN)
            e_bp = bp_i + HALF_WIN
            is_mhc = (c_i == MHC_CHR) and not (e_bp < MHC_START or s_bp > MHC_END)
            loci.append((
                c_i, s_bp, e_bp,
                f"chr{c_i}_{s_bp}_{e_bp}",
                snp_i, bp_i, p_i,
                "MHC_EXCLUDE" if is_mhc else "AUTOSOMAL",
            ))

        loci.sort(key=lambda x: (x[0], x[1]))
        auto_path = LOCI_DIR / "raw_meta_loci.tsv"
        mhc_path = LOCI_DIR / "mhc_loci.tsv"
        hdr_loci = "locus_id\tchr\tstart\tend\tlead_snp\tlead_bp\tlead_p\tregion_type\n"
        with open(auto_path, "wt", encoding="utf-8") as fa, open(mhc_path, "wt", encoding="utf-8") as fm:
            fa.write(hdr_loci)
            fm.write(hdr_loci)
            n_auto = 0
            n_mhc = 0
            for c_i, s_bp, e_bp, lid, snp_i, bp_i, p_i, rtype in loci:
                line = f"{lid}\t{c_i}\t{s_bp}\t{e_bp}\t{snp_i}\t{bp_i}\t{p_i:.6g}\t{rtype}\n"
                if rtype == "MHC_EXCLUDE":
                    fm.write(line)
                    n_mhc += 1
                else:
                    fa.write(line)
                    n_auto += 1

        print(f"[IVW-Meta] Extracted {n_auto} autosomal loci -> {auto_path.name}; {n_mhc} MHC loci -> {mhc_path.name}", flush=True)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


if __name__ == "__main__":
    main()
