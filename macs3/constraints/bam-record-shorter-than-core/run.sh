#!/usr/bin/env bash
# usage: PRE=/path/to/pre_ref PR756=/path/to/pr756_ref [MAIN=/path/to/main_ref] ./run.sh
# callpeak -f BAMPE on a BAM whose last 6 records have block_size 0 (in/t.bam), and on the same BAM without them
# (in/t_whole.bam, the control)
cd "$(dirname "$0")"; rm -rf out; mkdir -p out
for c in t t_whole; do
  echo "$c.bam:"
  for p in PRE PR756 MAIN; do
    [ -n "${!p}" ] || continue
    d=out/$c.${p,,}; mkdir -p $d
    "${!p}" callpeak -t in/$c.bam -f BAMPE -g 1e6 -n r --outdir $d --tempdir $d > $d.log 2>&1
    echo "  ${p,,} exit=$? $(grep -E '^[A-Za-z]*(Error|Exception)' $d.log | tail -1)"
  done
done
