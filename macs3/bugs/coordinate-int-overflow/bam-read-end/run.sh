#!/usr/bin/env bash
# usage: PRE=/path/to/pre PR756=/path/to/pr756 ./run.sh   (writes out/pre/ and out/pr756/)
cd "$(dirname "$0")"; rm -rf out; mkdir -p out/pre out/pr756
"$PRE" 'callpeak' '-t' 'in/t.bam' '-f' 'BAM' '-g' '1e6' '-n' 'r' '--outdir' 'out/pre' '--tempdir' 'out/pre' '--nomodel' > out/pre.log 2>&1; echo "pre exit=$?"
"$PR756" 'callpeak' '-t' 'in/t.bam' '-f' 'BAM' '-g' '1e6' '-n' 'r' '--outdir' 'out/pr756' '--tempdir' 'out/pr756' '--nomodel' > out/pr756.log 2>&1; echo "pr756 exit=$?"
for f in r_peaks.narrowPeak r_peaks.xls r_summits.bed r_peaks.broadPeak r_peaks.gappedPeak r_treat_pileup.bdg r_control_lambda.bdg r_model.r r_cutoff_analysis.txt r.bed r.bdg r_refine.bed; do
  if [ ! -e out/pre/$f ] && [ ! -e out/pr756/$f ]; then echo "$f: written by neither"
  elif cmp -s out/pre/$f out/pr756/$f; then echo "$f: identical"; else echo "$f: DIFFERENT"; fi
done
