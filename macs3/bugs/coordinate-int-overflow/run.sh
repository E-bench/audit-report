#!/usr/bin/env bash
# usage: PRE=/path/to/pre PR756=/path/to/pr756 MAIN=/path/to/main ./run.sh   (any of the three; the reference builds
# show the outputs, the builds with sanitizers stop at the overflow and print where)
# in/tsize.bed: callpeak --nomodel; in/midpoint.bed and its control: callpeak with the fragment-length model;
# bam-read-end/ and bampe-fragment-end/: the two inputs on which only pre overflows (their own run.sh compares pre and
# pr756 on the reference builds)
cd "$(dirname "$0")"; [ -s in/midpoint.bed ] || python3 gen.py; rm -rf out; mkdir -p out
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 ASAN_OPTIONS=detect_leaks=0
for p in PRE PR756 MAIN; do
  [ -n "${!p}" ] || continue
  for c in "tsize --nomodel" "midpoint" "midpoint_control"; do
    set -- $c; d=out/${p,,}.$1; mkdir -p $d
    timeout 300 "${!p}" callpeak -t in/$1.bed -f BED -g 1e6 -n r --outdir $d "${@:2}" > $d.log 2>&1
    echo "${p,,} $1: exit=$? $(grep -m1 -o 'tag size is determined as [-0-9]* bps' $d.log) $(grep -m1 -o 'predicted fragment length is [0-9]* bps\|No proper d can be found' $d.log) $(grep -m1 -o 'runtime error: .* cannot' $d.log) $(grep -m1 -o 'MACS3/[A-Za-z0-9/]*\.c:[0-9]*' $d.log)"
  done
done
