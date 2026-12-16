#!/usr/bin/env bash
# EUR-only reconstruction of the logged GCTA 1.95.4 command.
# Use numeric file stems for --ref-ld-chr and --w-ld-chr.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
root="$PWD"
out="$root/data/processed/mtcojo"
munged="$root/data/processed/munged"
scores="$root/data/ref/ld_scores"
panel="$root/data/ref/1kg_grch38/1KG_EUR_GRCh38"
bin="$root/env/bin/gcta64"
mkdir -p "$out" logs
work="$(mktemp -d)"
trap 'find "$work" -type l -delete; rm -f "$work/traits.txt"; rmdir "$work/ref_ld" "$work/w_ld" "$work"' EXIT
mkdir "$work/ref_ld" "$work/w_ld"

require_file() {
  if [[ ! -s "$1" ]]; then
    printf 'Missing input: %s\n' "$1" >&2
    exit 1
  fi
}
require_file "$bin"
for ext in bed bim fam; do require_file "$panel.$ext"; done
for trait in DKD_EUR_FinnGenR13 T2D_EUR; do
  require_file "$munged/$trait.ma"
  ln -s "$munged/$trait.ma" "$work/$trait.ma"
done
printf 'DKD_EUR %s\nT2D_EUR %s\n' "$work/DKD_EUR_FinnGenR13.ma" "$work/T2D_EUR.ma" > "$work/traits.txt"
for chr in {1..22}; do
  for suffix in l2.ldscore.gz l2.M l2.M_5_50; do
    file="$scores/LDscore/LDscore.$chr.$suffix"
    require_file "$file"
    ln -s "$file" "$work/ref_ld/$chr.$suffix"
  done
  file="$scores/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.$chr.l2.ldscore.gz"
  require_file "$file"
  ln -s "$file" "$work/w_ld/$chr.l2.ldscore.gz"
done
"$bin" --bfile "$panel" --mtcojo-file "$work/traits.txt" \
  --ref-ld-chr "$work/ref_ld/" --w-ld-chr "$work/w_ld/" \
  --thread-num 8 --out "$out/DKD_EUR_cond_T2D" | tee logs/mtcojo_EUR.log
require_file "$out/DKD_EUR_cond_T2D.mtcojo.cma"
