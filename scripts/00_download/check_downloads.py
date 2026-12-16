#!/usr/bin/env python3
"""
Validate downloaded datasets against config/data_manifest.tsv.
Uses Python standard library only (runs on Windows Python 3.8+ and WSL2/Linux).
"""

import csv
import gzip
import os
import sys
from pathlib import Path


def inspect_header(path: Path) -> str:
    """Return a compact preview of the first line (supports .gz/.bgz and plain text)."""
    try:
        if path.suffix in {".gz", ".bgz"}:
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
                line = fh.readline().strip()
        elif path.suffix in {".bed", ".rds", ".bcor"}:
            return f"binary ({path.suffix})"
        else:
            with open(path, "rt", encoding="utf-8", errors="replace") as fh:
                line = fh.readline().strip()
        cols = line.split("\t") if "\t" in line else line.split()
        preview = ", ".join(cols[:6]) + (" ..." if len(cols) > 6 else "")
        return f"{len(cols)} cols [{preview}]"
    except Exception as exc:
        return f"header-check-warn: {exc}"


def human_size(num_bytes: int) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if num_bytes < 1024.0:
            return f"{num_bytes:.1f} {unit}"
        num_bytes /= 1024.0
    return f"{num_bytes:.1f} TB"


def main() -> int:
    script_dir = Path(__file__).resolve().parent
    project_root = script_dir.parent.parent
    manifest_path = project_root / "config" / "data_manifest.tsv"

    if not manifest_path.exists():
        print(f"[ERROR] Manifest not found: {manifest_path}", file=sys.stderr)
        return 1

    with open(manifest_path, "rt", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)

    ready_count = 0
    print(f"Checking {len(rows)} datasets listed in {manifest_path.relative_to(project_root)}\n")
    header = f"{'STAGE':<8} | {'DATASET_ID':<22} | {'STATUS':<10} | {'SIZE':<10} | {'DETAIL / ACTION'}"
    print(header)
    print("-" * len(header) + "-" * 30)

    for row in rows:
        rel_path = row["local_relpath"].strip()
        full_path = project_root / rel_path
        stage = row["stage"].strip()
        ds_id = row["dataset_id"].strip()

        if full_path.exists() and full_path.stat().st_size > 0:
            size_str = human_size(full_path.stat().st_size)
            # For PLINK .bed also verify .bim and .fam exist
            if full_path.suffix == ".bed":
                bim = full_path.with_suffix(".bim")
                fam = full_path.with_suffix(".fam")
                if not (bim.exists() and fam.exists()):
                    status = "INCOMPLETE"
                    detail = f"Missing .bim/.fam beside {rel_path}"
                else:
                    status = "READY"
                    ready_count += 1
                    detail = f"PLINK triplet ready ({rel_path})"
            else:
                status = "READY"
                ready_count += 1
                detail = inspect_header(full_path)
        else:
            status = "MISSING"
            size_str = "-"
            detail = f"Get via {row['portal_url']} ({row['direct_or_endpoint']}) -> {rel_path}"

        print(f"{stage:<8} | {ds_id:<22} | {status:<10} | {size_str:<10} | {detail}")

    print("\n" + "=" * 72)
    print(f"Summary: {ready_count}/{len(rows)} datasets ready on disk.")
    if ready_count < len(rows):
        print("See docs/DATA_DOWNLOAD_GUIDE.md for retrieval instructions for MISSING items.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
