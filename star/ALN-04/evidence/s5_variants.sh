#!/bin/bash
# c004488 with the poly-A tail shortened: 14 (original), 13, 12, 10 trailing A
RC=$HOME/scratch/star_rustar_fuzz/rc_stitch
d=$RC/repro/c004488; mkdir -p $RC/tmp/s5
seq=$(sed -n 2p $d/reads_1.fq); echo "read length ${#seq}, tail: ${seq: -20}"
for cut in 0 1 2 4; do
  n=$(( ${#seq} - cut )); s=${seq:0:$n}; q=$(printf 'I%.0s' $(seq 1 $n))
  printf "@r0\n%s\n+\n%s\n" $s $q > $RC/tmp/s5/tail_minus$cut.fq
  echo "=== poly-A tail shortened by $cut"
  READS=$RC/tmp/s5/tail_minus$cut.fq WITHSTAR=1 HEADN=0 bash $RC/dbg.sh c004488 $HOME/scratch/star_rustar_fuzz/bin/rustar_ref 2>&1 | grep -v "^\[DEBUG\|^  "
done
rm -rf $RC/tmp/s5
