#!/usr/bin/env python3
"""
Fast, low-RAM (<2.5 GB), streaming GRCh38 standardization for all downloaded DKD/renal/T2D datasets.
Runs inside WSL2 using native gzip/unzip pipes, local /tmp staging, and env/bin/liftOver.

Standardized 10-column output (.tsv.gz):
  1:CHR  2:SNP  3:BP  4:A1  5:A2  6:EAF  7:BETA  8:SE  9:P  10:N
Also writes GCTA .ma files (SNP A1 A2 freq b se p N) for FinnGen R13, BBJ DN, and T2DGGI EUR/EAS.
"""

import gc
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
LIFTOVER_BIN = str(PROJECT_ROOT / "env" / "bin" / "liftOver")
CHAIN_FILE = str(PROJECT_ROOT / "data" / "ref" / "chain_files" / "hg19ToHg38.over.chain.gz")
MUNGED_DIR = PROJECT_ROOT / "data" / "processed" / "munged"
MUNGED_DIR.mkdir(parents=True, exist_ok=True)

MAF_MIN = 0.005
PAL_MAF_MAX = 0.42
VALID_ALLELES = {"A", "C", "G", "T"}


def is_palindromic_drop(a1: str, a2: str, eaf: float) -> bool:
    if (a1 == "A" and a2 == "T") or (a1 == "T" and a2 == "A") or \
       (a1 == "C" and a2 == "G") or (a1 == "G" and a2 == "C"):
        return min(eaf, 1.0 - eaf) > PAL_MAF_MAX
    return False


def encode_chr_bp(c: int, bp: int) -> int:
    return (c << 32) | bp


def load_rsid_map() -> dict:
    """Compact uint64 -> rsid lookup from 1KG EUR & EAS GRCh38 .bim files."""
    rs_map = {}
    for bim_name in ["1KG_EUR_GRCh38.bim", "1KG_EAS_GRCh38.bim"]:
        bim_path = PROJECT_ROOT / "data" / "ref" / "1kg_grch38" / bim_name
        if not bim_path.exists():
            continue
        print(f"[rsid_map] Loading {bim_path.name}...", flush=True)
        with open(bim_path, "rt", encoding="utf-8") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                try:
                    c = int(parts[0])
                    bp = int(parts[3])
                except ValueError:
                    continue
                if 1 <= c <= 22:
                    snp = parts[1]
                    if snp.startswith("rs"):
                        k = (c << 32) | bp
                        if k not in rs_map:
                            rs_map[k] = snp
    print(f"[rsid_map] Loaded {len(rs_map):,} (chr,bp)->rsID entries.", flush=True)
    return rs_map


def open_text_stream(path: Path, is_zip: bool = False, zip_member: str = ""):
    """Use native gzip/unzip pipe for 4-5x faster decompression than Python gzip/zipfile."""
    if is_zip:
        proc = subprocess.Popen(
            ["unzip", "-p", str(path), zip_member],
            stdout=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1 << 20,
        )
    else:
        proc = subprocess.Popen(
            ["gzip", "-dc", str(path)],
            stdout=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1 << 20,
        )
    return proc


def liftover_packed_coords(coords_packed: set) -> dict:
    """
    Lift over packed uint64 ((c19 << 32) | bp19) to packed uint64 ((c38 << 32) | bp38).
    Frees coords_packed after writing BED to minimize peak RAM.
    """
    with tempfile.TemporaryDirectory() as tmpdir:
        in_bed = os.path.join(tmpdir, "hg19.bed")
        out_bed = os.path.join(tmpdir, "hg38.bed")
        unmap_bed = os.path.join(tmpdir, "unmapped.bed")
        with open(in_bed, "wt", encoding="utf-8", buffering=1 << 20) as fh:
            for k in coords_packed:
                c = k >> 32
                bp = k & 0xFFFFFFFF
                fh.write(f"chr{c}\t{bp - 1}\t{bp}\t{k}\n")
        coords_packed.clear()
        gc.collect()

        subprocess.run(
            [LIFTOVER_BIN, in_bed, CHAIN_FILE, out_bed, unmap_bed],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        lifted = {}
        with open(out_bed, "rt", encoding="utf-8", buffering=1 << 20) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                chrom_str = p[0]
                if not chrom_str.startswith("chr"):
                    continue
                c38_s = chrom_str[3:]
                if not c38_s.isdigit():
                    continue
                c38 = int(c38_s)
                if not (1 <= c38 <= 22):
                    continue
                orig_k = int(p[3])
                c19 = orig_k >> 32
                if c38 == c19:
                    lifted[orig_k] = (c38 << 32) | int(p[2])
    return lifted


def collect_hg19_packed(path: Path, is_zip: bool, zip_member: str, chr_col: int, bp_col: int,
                        sep: str = "\t", cpaid_col: int = -1) -> set:
    coords = set()
    proc = open_text_stream(path, is_zip=is_zip, zip_member=zip_member)
    assert proc.stdout is not None
    next(proc.stdout, None)  # header
    for line in proc.stdout:
        parts = line.strip().split(sep) if sep != "WS" else line.strip().split()
        try:
            if cpaid_col >= 0:
                cp = parts[cpaid_col].split(":")
                c = int(cp[0])
                bp = int(cp[1])
            else:
                c = int(parts[chr_col])
                bp = int(parts[bp_col])
            if 1 <= c <= 22 and bp > 0:
                coords.add((c << 32) | bp)
        except (ValueError, IndexError):
            continue
    proc.wait()
    return coords


class FastWriters:
    """Write uncompressed TSV to /tmp then compress cleanly with gzip -1 and move to MUNGED_DIR."""
    def __init__(self, out_name: str, write_ma: bool = False):
        self.out_name = out_name
        self.write_ma = write_ma
        self.tmpdir = tempfile.mkdtemp(prefix=f"munge_{out_name}_")
        self.tsv_tmp = os.path.join(self.tmpdir, f"{out_name}.tsv")
        self.f_tsv = open(self.tsv_tmp, "wt", encoding="utf-8", buffering=1 << 20)
        self.f_tsv.write("CHR\tSNP\tBP\tA1\tA2\tEAF\tBETA\tSE\tP\tN\n")
        self.f_ma = None
        if write_ma:
            self.ma_tmp = os.path.join(self.tmpdir, f"{out_name}.ma")
            self.f_ma = open(self.ma_tmp, "wt", encoding="utf-8", buffering=1 << 20)
            self.f_ma.write("SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n")

    def write(self, c: int, snp: str, bp: int, a1: str, a2: str, eaf: float,
              beta: float, se: float, p: float, n_val: float):
        self.f_tsv.write(f"{c}\t{snp}\t{bp}\t{a1}\t{a2}\t{eaf:.6g}\t{beta:.6g}\t{se:.6g}\t{p:.6g}\t{n_val:.2f}\n")
        if self.f_ma is not None:
            self.f_ma.write(f"{snp}\t{a1}\t{a2}\t{eaf:.6g}\t{beta:.6g}\t{se:.6g}\t{p:.6g}\t{n_val:.2f}\n")

    def close_and_publish(self):
        self.f_tsv.close()
        subprocess.run(["gzip", "-1", "-f", self.tsv_tmp], check=True)
        shutil.move(self.tsv_tmp + ".gz", str(MUNGED_DIR / f"{self.out_name}.tsv.gz"))
        if self.f_ma is not None:
            self.f_ma.close()
            shutil.move(self.ma_tmp, str(MUNGED_DIR / f"{self.out_name}.ma"))
        shutil.rmtree(self.tmpdir, ignore_errors=True)


def already_done(out_name: str, need_ma: bool = False) -> bool:
    p_gz = MUNGED_DIR / f"{out_name}.tsv.gz"
    if not p_gz.exists() or p_gz.stat().st_size < 1000000:
        return False
    if need_ma:
        p_ma = MUNGED_DIR / f"{out_name}.ma"
        if not p_ma.exists() or p_ma.stat().st_size < 1000000:
            return False
    return True


def munge_finngen(rs_map: dict):
    if already_done("DKD_EUR_FinnGenR13", need_ma=True):
        print("[SKIP] DKD_EUR_FinnGenR13 already exists.", flush=True)
        return
    src = PROJECT_ROOT / "data" / "raw" / "finngen" / "finngen_R13_DM_NEPHROPATHY_EXMORE.gz"
    n_eff = 4.0 / (1.0 / 6043.0 + 1.0 / 62519.0)
    w = FastWriters("DKD_EUR_FinnGenR13", write_ma=True)
    seen = set()
    kept = 0
    proc = open_text_stream(src)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    idx = {h: i for i, h in enumerate(hdr)}
    for line in proc.stdout:
        p = line.rstrip("\n").split("\t")
        try:
            c = int(p[idx["#chrom"]])
            if not (1 <= c <= 22):
                continue
            bp = int(p[idx["pos"]])
            a2 = p[idx["ref"]].upper()
            a1 = p[idx["alt"]].upper()
            if a1 not in VALID_ALLELES or a2 not in VALID_ALLELES or a1 == a2:
                continue
            eaf = float(p[idx["af_alt"]])
            if min(eaf, 1.0 - eaf) < MAF_MIN or is_palindromic_drop(a1, a2, eaf):
                continue
            beta = float(p[idx["beta"]])
            se = float(p[idx["sebeta"]])
            pval = float(p[idx["pval"]])
            if se <= 0 or pval <= 0 or math.isnan(beta):
                continue
            raw_rs = p[idx["rsids"]].split(",")[0].strip()
            snp = raw_rs if raw_rs.startswith("rs") else rs_map.get((c << 32) | bp, f"{c}:{bp}:{a1}:{a2}")
            hkey = hash(snp)
            if hkey in seen:
                continue
            seen.add(hkey)
            w.write(c, snp, bp, a1, a2, eaf, beta, se, pval, n_eff)
            kept += 1
        except (ValueError, IndexError):
            continue
    proc.wait()
    w.close_and_publish()
    print(f"[FinnGen R13] Kept {kept:,} SNPs (N_eff={n_eff:.2f})", flush=True)


def munge_bbj_gwas_catalog(src_rel: str, out_name: str, n_eff: float, write_ma: bool = False,
                           also_flipped_name: str = None, rs_map: dict = None):
    if already_done(out_name, need_ma=write_ma) and (also_flipped_name is None or already_done(also_flipped_name)):
        print(f"[SKIP] {out_name} already exists.", flush=True)
        return
    src = PROJECT_ROOT / src_rel
    print(f"[{out_name}] Collecting hg19 coords & lifting over...", flush=True)
    coords = collect_hg19_packed(src, False, "", 0, 1, sep="\t")
    lifted = liftover_packed_coords(coords)
    print(f"[{out_name}] Lifted {len(lifted):,} coordinates to GRCh38.", flush=True)

    w = FastWriters(out_name, write_ma=write_ma)
    w_flip = FastWriters(also_flipped_name, write_ma=False) if also_flipped_name else None
    seen = set()
    kept = 0
    proc = open_text_stream(src)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    idx = {h: i for i, h in enumerate(hdr)}
    for line in proc.stdout:
        p = line.rstrip("\n").split("\t")
        try:
            k19 = (int(p[idx["chromosome"]]) << 32) | int(p[idx["base_pair_location"]])
            k38 = lifted.get(k19)
            if k38 is None:
                continue
            c = k38 >> 32
            bp = k38 & 0xFFFFFFFF
            a1 = p[idx["effect_allele"]].upper()
            a2 = p[idx["other_allele"]].upper()
            if a1 not in VALID_ALLELES or a2 not in VALID_ALLELES or a1 == a2:
                continue
            eaf = float(p[idx["effect_allele_frequency"]])
            if min(eaf, 1.0 - eaf) < MAF_MIN or is_palindromic_drop(a1, a2, eaf):
                continue
            beta = float(p[idx["beta"]])
            se = float(p[idx["standard_error"]])
            pval = float(p[idx["p_value"]])
            if se <= 0 or pval <= 0 or math.isnan(beta):
                continue
            vid = p[idx["variant_id"]].strip()
            snp = vid if vid.startswith("rs") else rs_map.get(k38, f"{c}:{bp}:{a1}:{a2}")
            hkey = hash(snp)
            if hkey in seen:
                continue
            seen.add(hkey)
            w.write(c, snp, bp, a1, a2, eaf, beta, se, pval, n_eff)
            if w_flip is not None:
                w_flip.write(c, snp, bp, a1, a2, eaf, -beta, se, pval, n_eff)
            kept += 1
        except (ValueError, IndexError):
            continue
    proc.wait()
    lifted.clear()
    seen.clear()
    gc.collect()
    w.close_and_publish()
    if w_flip is not None:
        w_flip.close_and_publish()
    print(f"[{out_name}] Kept {kept:,} SNPs (N={n_eff:.2f})", flush=True)


def munge_t2dggi(zip_rel: str, member: str, out_name: str, rs_map: dict):
    if already_done(out_name, need_ma=True):
        print(f"[SKIP] {out_name} already exists.", flush=True)
        return
    src = PROJECT_ROOT / zip_rel
    print(f"[{out_name}] Collecting hg19 coords & lifting over...", flush=True)
    coords = collect_hg19_packed(src, True, member, 0, 1, sep="\t")
    lifted = liftover_packed_coords(coords)
    print(f"[{out_name}] Lifted {len(lifted):,} coordinates to GRCh38.", flush=True)

    w = FastWriters(out_name, write_ma=True)
    seen = set()
    kept = 0
    proc = open_text_stream(src, is_zip=True, zip_member=member)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\r\n").split("\t")
    idx = {h: i for i, h in enumerate(hdr)}
    chr_col = "Chromsome" if "Chromsome" in idx else "Chromosome"
    for line in proc.stdout:
        p = line.rstrip("\r\n").split("\t")
        try:
            k19 = (int(p[idx[chr_col]]) << 32) | int(p[idx["Position"]])
            k38 = lifted.get(k19)
            if k38 is None:
                continue
            c = k38 >> 32
            bp = k38 & 0xFFFFFFFF
            a1 = p[idx["EffectAllele"]].upper()
            a2 = p[idx["NonEffectAllele"]].upper()
            if a1 not in VALID_ALLELES or a2 not in VALID_ALLELES or a1 == a2:
                continue
            eaf = float(p[idx["EAF"]])
            if min(eaf, 1.0 - eaf) < MAF_MIN or is_palindromic_drop(a1, a2, eaf):
                continue
            beta = float(p[idx["Beta"]])
            se = float(p[idx["SE"]])
            pval = float(p[idx["Pval"]])
            neff = float(p[idx["Neff"]])
            if se <= 0 or pval <= 0 or neff <= 0 or math.isnan(beta):
                continue
            snp = rs_map.get(k38, f"{c}:{bp}:{a1}:{a2}")
            hkey = hash(snp)
            if hkey in seen:
                continue
            seen.add(hkey)
            w.write(c, snp, bp, a1, a2, eaf, beta, se, pval, neff)
            kept += 1
        except (ValueError, IndexError):
            continue
    proc.wait()
    lifted.clear()
    seen.clear()
    gc.collect()
    w.close_and_publish()
    print(f"[{out_name}] Kept {kept:,} SNPs", flush=True)


def munge_ckdgen_winkler(rs_map: dict):
    if already_done("eGFR_DM_CKDGen") and already_done("eGFR_NonDM_CKDGen"):
        print("[SKIP] Winkler 2022 already exists.", flush=True)
        return
    src = PROJECT_ROOT / "data" / "raw" / "ckdgen" / "meta_egfr_dmstrat_stage1plus2.txt.gz"
    print("[Winkler2022] Collecting hg19 coords from cpaid & lifting over...", flush=True)
    coords = collect_hg19_packed(src, False, "", -1, -1, sep="\t", cpaid_col=0)
    lifted = liftover_packed_coords(coords)
    print(f"[Winkler2022] Lifted {len(lifted):,} coords.", flush=True)

    w_dm = FastWriters("eGFR_DM_CKDGen")
    w_ndm = FastWriters("eGFR_NonDM_CKDGen")
    tmpdir = tempfile.mkdtemp(prefix="munge_winkler_het_")
    het_tmp = os.path.join(tmpdir, "Winkler2022_dm_nondm_pdiff.tsv")
    f_het = open(het_tmp, "wt", encoding="utf-8", buffering=1 << 20)
    f_het.write("CHR\tSNP\tBP\tA1\tA2\tBETA_DM\tSE_DM\tP_DM\tBETA_NONDM\tSE_NONDM\tP_NONDM\tPDIFF\n")
    seen = set()
    kept = 0
    proc = open_text_stream(src)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    idx = {h: i for i, h in enumerate(hdr)}
    for line in proc.stdout:
        p = line.rstrip("\n").split("\t")
        try:
            cp = p[idx["cpaid"]].split(":")
            k19 = (int(cp[0]) << 32) | int(cp[1])
            k38 = lifted.get(k19)
            if k38 is None:
                continue
            c = k38 >> 32
            bp = k38 & 0xFFFFFFFF
            a1 = p[idx["Allele1"]].upper()
            a2 = p[idx["Allele2"]].upper()
            if a1 not in VALID_ALLELES or a2 not in VALID_ALLELES or a1 == a2:
                continue
            eaf_dm = float(p[idx["Freq1.dm"]])
            b_dm = float(p[idx["Effect.dm"]])
            se_dm = float(p[idx["StdErr.dm"]])
            p_dm = float(p[idx["P.value.dm"]])
            n_dm = float(p[idx["n.dm"]])
            eaf_ndm = float(p[idx["Freq1.nodm"]])
            b_ndm = float(p[idx["Effect.nodm"]])
            se_ndm = float(p[idx["StdErr.nodm"]])
            p_ndm = float(p[idx["P.value.nodm"]])
            n_ndm = float(p[idx["n.nodm"]])
            pdiff = float(p[idx["pdiff"]])
            if min(eaf_dm, 1.0 - eaf_dm) < MAF_MIN or is_palindromic_drop(a1, a2, eaf_dm):
                continue
            if se_dm <= 0 or se_ndm <= 0 or p_dm <= 0 or p_ndm <= 0:
                continue
            raw_rs = p[idx["rsid"]].strip()
            snp = raw_rs if raw_rs.startswith("rs") else rs_map.get(k38, f"{c}:{bp}:{a1}:{a2}")
            hkey = hash(snp)
            if hkey in seen:
                continue
            seen.add(hkey)
            w_dm.write(c, snp, bp, a1, a2, eaf_dm, b_dm, se_dm, p_dm, n_dm)
            w_ndm.write(c, snp, bp, a1, a2, eaf_ndm, b_ndm, se_ndm, p_ndm, n_ndm)
            f_het.write(f"{c}\t{snp}\t{bp}\t{a1}\t{a2}\t{b_dm:.6g}\t{se_dm:.6g}\t{p_dm:.6g}\t{b_ndm:.6g}\t{se_ndm:.6g}\t{p_ndm:.6g}\t{pdiff:.6g}\n")
            kept += 1
        except (ValueError, IndexError):
            continue
    proc.wait()
    lifted.clear()
    seen.clear()
    gc.collect()
    w_dm.close_and_publish()
    w_ndm.close_and_publish()
    f_het.close()
    subprocess.run(["gzip", "-1", "-f", het_tmp], check=True)
    shutil.move(het_tmp + ".gz", str(MUNGED_DIR / "Winkler2022_dm_nondm_pdiff.tsv.gz"))
    shutil.rmtree(tmpdir, ignore_errors=True)
    print(f"[Winkler2022] Kept {kept:,} SNPs for DM & Non-DM eGFR.", flush=True)


def munge_teumer_uacr(src_rel: str, out_name: str, rs_map: dict):
    if already_done(out_name):
        print(f"[SKIP] {out_name} already exists.", flush=True)
        return
    src = PROJECT_ROOT / src_rel
    print(f"[{out_name}] Collecting hg19 coords & lifting over...", flush=True)
    coords = collect_hg19_packed(src, False, "", 0, 1, sep="WS")
    lifted = liftover_packed_coords(coords)
    print(f"[{out_name}] Lifted {len(lifted):,} coords.", flush=True)

    w = FastWriters(out_name)
    seen = set()
    kept = 0
    proc = open_text_stream(src)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().strip().split()
    idx = {h: i for i, h in enumerate(hdr)}
    for line in proc.stdout:
        p = line.strip().split()
        try:
            k19 = (int(p[idx["Chr"]]) << 32) | int(p[idx["Pos_b37"]])
            k38 = lifted.get(k19)
            if k38 is None:
                continue
            c = k38 >> 32
            bp = k38 & 0xFFFFFFFF
            a1 = p[idx["Allele1"]].upper()
            a2 = p[idx["Allele2"]].upper()
            if a1 not in VALID_ALLELES or a2 not in VALID_ALLELES or a1 == a2:
                continue
            eaf = float(p[idx["Freq1"]])
            if min(eaf, 1.0 - eaf) < MAF_MIN or is_palindromic_drop(a1, a2, eaf):
                continue
            beta = float(p[idx["Effect"]])
            se = float(p[idx["StdErr"]])
            pval = float(p[idx["P-value"]])
            n_val = float(p[idx["n_total_sum"]])
            if se <= 0 or pval <= 0 or n_val <= 0:
                continue
            raw_rs = p[idx["RSID"]].strip()
            snp = raw_rs if raw_rs.startswith("rs") else rs_map.get(k38, f"{c}:{bp}:{a1}:{a2}")
            hkey = hash(snp)
            if hkey in seen:
                continue
            seen.add(hkey)
            w.write(c, snp, bp, a1, a2, eaf, beta, se, pval, n_val)
            kept += 1
        except (ValueError, IndexError):
            continue
    proc.wait()
    lifted.clear()
    seen.clear()
    gc.collect()
    w.close_and_publish()
    print(f"[{out_name}] Kept {kept:,} SNPs", flush=True)


def main():
    rs_map = load_rsid_map()
    munge_finngen(rs_map)
    munge_bbj_gwas_catalog(
        "data/raw/bbj/BBJ_Diabetic_nephropathy.txt.gz",
        "DKD_EAS_BBJ",
        n_eff=4.0 / (1.0 / 220.0 + 1.0 / 132764.0),
        write_ma=True,
        rs_map=rs_map,
    )
    munge_bbj_gwas_catalog(
        "data/raw/bbj/BBJ_SerumCreatinine_EAS_GCST90018759.tsv.gz",
        "SCr_EAS_BBJ",
        n_eff=150266.0,
        write_ma=False,
        also_flipped_name="eGFRproxy_EAS_BBJ",
        rs_map=rs_map,
    )
    munge_ckdgen_winkler(rs_map)
    munge_teumer_uacr("data/raw/ckdgen/Teumer2019_UACR_DM.txt.gz", "UACR_DM_CKDGen", rs_map)
    munge_teumer_uacr("data/raw/ckdgen/Teumer2019_UACR_Overall.txt.gz", "UACR_Overall_CKDGen", rs_map)
    munge_t2dggi(
        "data/raw/t2dggi/Suzuki.Nature2024.T2DGGI.EUR.sumstats.zip",
        "EUR_Metal_LDSC-CORR_Neff.v2.txt",
        "T2D_EUR",
        rs_map,
    )
    munge_t2dggi(
        "data/raw/t2dggi/Suzuki.Nature2024.T2DGGI.EAS.sumstats.zip",
        "EAS_Metal_LDSC-CORR_Neff.v2.txt",
        "T2D_EAS",
        rs_map,
    )
    print("=== Stage 1 fast GRCh38 munging complete! ===", flush=True)


if __name__ == "__main__":
    main()
