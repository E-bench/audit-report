#!/usr/bin/env bash
# usage: PRE=/path/to/pre_ref PR756=/path/to/pr756_ref [MAIN=/path/to/main_ref] ./run.sh
# callpeak -f BAMPE on 151 pairs one of which has TLEN -2^31 (in/t.bam), and on the same file with that TLEN set to
# the pair's span (in/t_fixed.bam, the control); 60 s per run
cd "$(dirname "$0")"; rm -rf out; mkdir -p out
for c in t t_fixed; do
  echo "$c.bam:"
  for p in PRE PR756 MAIN; do
    [ -n "${!p}" ] || continue
    d=out/$c.${p,,}; mkdir -p $d
    timeout 60 "${!p}" callpeak -t in/$c.bam -f BAMPE -g 1e6 -n r --outdir $d --tempdir $d > $d.log 2>&1
    rc=$?; echo "  ${p,,} $([ $rc = 124 ] && echo "still running after 60 s" || echo "exit=$rc"); $(grep -o "mean fragment size is determined as [^ ]* bp" $d.log)"
  done
done
