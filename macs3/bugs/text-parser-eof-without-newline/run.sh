#!/usr/bin/env bash
# usage: PRE=/path/to/pre_ref PR756=/path/to/pr756_ref [MAIN=/path/to/main_ref] ./run.sh
# pileup on a one-line FRAG file and a one-line BED file, neither ending with a newline; 30 s limit per run
cd "$(dirname "$0")"; rm -rf out; mkdir -p out
for p in PRE PR756 MAIN; do
  [ -n "${!p}" ] || continue
  for f in nl.tsv:FRAG nl.bed:BED; do
    d=out/${p,,}.${f#*:}; mkdir -p $d
    timeout 30 "${!p}" pileup -i in/${f%:*} -f ${f#*:} --outdir $d -o r.bdg > $d.log 2>&1
    rc=$?; echo "${p,,} ${f#*:}: $([ $rc = 124 ] && echo "still running after 30 s" || echo "exit=$rc")"
  done
done
