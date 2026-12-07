#!/usr/bin/env bash
# usage: PRE_SAN=/path/to/pre_san PR756_SAN=/path/to/pr756_san ./run.sh   (the builds with sanitizers)
# callpeak --nomodel on a FRAG file with one fragment of 1,000,000 bp seen 2,200 times (in/t.tsv, line 22)
cd "$(dirname "$0")"; rm -rf out; mkdir -p out
for p in PRE_SAN PR756_SAN; do
  d=out/${p,,}; mkdir -p $d
  UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 ASAN_OPTIONS=detect_leaks=0 timeout 120 "${!p}" callpeak -t in/t.tsv -f FRAG -g 1e6 -n r --outdir $d --nomodel > $d.log 2>&1
  echo "${p,,} exit=$? $(grep -o 'runtime error.*' $d.log | head -1)"
done
