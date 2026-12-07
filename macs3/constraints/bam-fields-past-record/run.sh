#!/usr/bin/env bash
# usage: PRE=/path/to/pre_ref PR756=/path/to/pr756_ref [MAIN=/path/to/main_ref] ./run.sh
# callpeak --nomodel on a BAM in which two records (113th, 117th) give a read name and CIGAR longer than their
# block_size (in/t.bam), and on the same BAM without those two records (in/t_whole.bam, the control).
cd "$(dirname "$0")"; rm -rf out; mkdir -p out
for c in t t_whole; do
  echo "$c.bam:"
  for p in PRE PR756 MAIN; do
    [ -n "${!p}" ] || continue
    d=out/$c.${p,,}; mkdir -p $d
    "${!p}" callpeak -t in/$c.bam -f BAM -g 1e6 -n r --outdir $d --tempdir $d --nomodel > $d.log 2>&1
    echo "  ${p,,} exit=$? $(grep -E '^[A-Za-z]*(Error|Exception)' $d.log | tail -1)"
  done
  for f in r_peaks.narrowPeak r_peaks.xls r_summits.bed; do
    [ -e out/$c.pre/$f ] && [ -e out/$c.pr756/$f ] && { cmp -s <(grep -v '^# Command\|^# outputs' out/$c.pre/$f) <(grep -v '^# Command\|^# outputs' out/$c.pr756/$f) && echo "  $f: pre = pr756" || echo "  $f: pre != pr756"; }
  done
done
