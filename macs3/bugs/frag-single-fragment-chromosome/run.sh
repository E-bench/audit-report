#!/usr/bin/env bash
# usage: PRE=/path/to/pre PR756=/path/to/pr756 [MAIN=/path/to/main] ./run.sh   (the reference builds)
# callpeak --nomodel on a FRAG file whose chr2 has one fragment (in/chr2_one.tsv) and, the control, two (chr2_two.tsv)
cd "$(dirname "$0")"; rm -rf out; mkdir -p out
for p in PRE PR756 MAIN; do
  [ -n "${!p}" ] || continue
  for f in chr2_one chr2_two; do
    d=out/${p,,}.$f; mkdir -p $d
    timeout 60 "${!p}" callpeak -t in/$f.tsv -f FRAG -g 1e6 -n r --outdir $d --nomodel > $d.log 2>&1
    echo "${p,,} $f: exit=$? $(grep -v '^INFO' $d.log | tail -1)"
  done
done
