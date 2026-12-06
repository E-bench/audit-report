#!/usr/bin/env bash
# Run rustar-aligner's own test suite without and with a patch set:  PATCHES="ALL-rustar2" scripts/patch_test.sh
#   -> $SRF/runs/patch_test/{base,patched}.txt (one line per test: name and result)
source "$(dirname "$0")/env.sh"
T=${TMPDIR:-/tmp}/srf_ptest_$$; O=$SRF/runs/patch_test; mkdir -p $T $O; trap 'rm -rf $T' EXIT
for v in base patched; do
  cp -r $SRF/src/rustar-aligner $T/$v && cd $T/$v
  if [ $v = patched ]; then for p in $PATCHES; do patch -p1 -s --no-backup-if-mismatch < $FZ/patches/$p.diff || { echo "PATCH FAILED: $p"; exit 1; }; done; fi
  cargo test --release --locked --offline --no-fail-fast > $T/$v.log 2>&1; echo "$v: cargo test rc=$?"
  grep -E '^test .* \.\.\. ' $T/$v.log | sed 's/ \.\.\. /\t/' | sort > $O/$v.txt
  grep -E '^test result|^error' $T/$v.log | head -40
done
cd $O; echo "tests: base $(wc -l < base.txt) patched $(wc -l < patched.txt)"
echo "failed in base:    $(grep -c FAILED base.txt)"; echo "failed in patched: $(grep -c FAILED patched.txt)"
echo "changed result:"; diff base.txt patched.txt | head -80
