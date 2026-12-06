#!/usr/bin/env bash
set -u
DIR="$(cd "$(dirname "$0")" && pwd)"
VCFTOOLS="${VCFTOOLS:-vcftools}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

"$VCFTOOLS" --vcf "$DIR/in.vcf" --recode-bcf --out "$TMP/out" >"$TMP/run.log" 2>&1
rc=$?
echo "vcftools exit=$rc"

if [ -n "${NUVCFTOOLS:-}" ]; then
  "$NUVCFTOOLS" --vcf "$DIR/in.vcf" --recode-bcf --out "$TMP/nu_out" >"$TMP/nu.log" 2>&1
  echo "nuvcftools exit=$?"
fi
