#!/usr/bin/env bash
# usage: PRE=/path/to/pre_ref PR756=/path/to/pr756_ref [MAIN=/path/to/main_ref] ./run.sh
# callpeak -f FRAG on a fragment file whose line 91 has the start "1203r1" (in/t.tsv), and on the same file with that
# start written 1203 (in/t_fixed.tsv, the control); 60 s per run
cd "$(dirname "$0")"; rm -rf out; mkdir -p out
for c in t t_fixed; do
  echo "$c.tsv:"
  for p in PRE PR756 MAIN; do
    [ -n "${!p}" ] || continue
    d=out/$c.${p,,}; mkdir -p $d
    timeout 60 "${!p}" callpeak -t in/$c.tsv -f FRAG -g 1e6 -n r --outdir $d --nomodel > $d.log 2>&1
    rc=$?; echo "  ${p,,} $([ $rc = 124 ] && echo "still running after 60 s" || echo "exit=$rc") $(grep -oE '(Error|CRITICAL)[^@]*$' $d.log | tail -1 | cut -c1-110)"
  done
done
