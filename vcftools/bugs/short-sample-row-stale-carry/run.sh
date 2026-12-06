#!/usr/bin/env bash
set -u
DIR="$(cd "$(dirname "$0")" && pwd)"
VCFTOOLS="${VCFTOOLS:-vcftools}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

"$VCFTOOLS" --vcf "$DIR/in.vcf" --recode --out "$TMP/out" >"$TMP/run.log" 2>&1
rc=$?
echo "vcftools exit=$rc"
if [ -f "$TMP/out.recode.vcf" ]; then
  grep -v '^##' "$TMP/out.recode.vcf"
fi
