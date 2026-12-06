#!/usr/bin/env bash
# Build rustar-aligner 32fbbc1 with patches applied:   NAME=<suffix> PATCHES="ALL-rustar2" scripts/patch_build.sh
#   -> $SRF/bin/rustar_<NAME> (same release profile as rustar_ref)
# Build STAR 2.7.11b with patches applied:             NAME=<suffix> STAR_PATCHES="ALL-STAR2" scripts/patch_build.sh
#   -> $SRF/bin/STAR_<NAME> (same build as STAR_ref)
# A patch name P means patches/P.diff; a path ending in .diff is used as given (e.g. ALN-04/fix.diff).
source "$(dirname "$0")/env.sh"
T=${TMPDIR:-/tmp}/srf_patch_$$; mkdir -p $T; trap 'rm -rf $T' EXIT
pf() { case $1 in *.diff) realpath "$1";; *) echo $FZ/patches/$1.diff;; esac; }
# resolve patch names to absolute paths before changing directory
P=(); for p in $PATCHES; do P+=("$(pf $p)"); done; SP_=(); for p in $STAR_PATCHES; do SP_+=("$(pf $p)"); done
if [ -n "$STAR_PATCHES" ]; then
  cp -r $SRF/src/STAR $T/star && cd $T/star
  for p in "${SP_[@]}"; do patch -p1 --no-backup-if-mismatch < "$p" || { echo "PATCH FAILED: $p"; exit 1; }; done
  cd source && make -j$NPROC STAR CXX=g++ CC=gcc > $T/star.log 2>&1; rc=$?; tail -3 $T/star.log
  [ $rc = 0 ] && cp STAR $SRF/bin/STAR_${NAME:?} && echo "built STAR_$NAME with: $STAR_PATCHES"
  exit $rc
fi
cp -r $SRF/src/rustar-aligner $T/src && cd $T/src
for p in "${P[@]}"; do patch -p1 --no-backup-if-mismatch < "$p" || { echo "PATCH FAILED: $p"; exit 1; }; done
cargo build --release --locked --offline > $T/build.log 2>&1; rc=$?; tail -3 $T/build.log
[ $rc = 0 ] && cp target/release/rustar-aligner $SRF/bin/rustar_${NAME:?} && echo "built rustar_$NAME with: $PATCHES"
exit $rc
