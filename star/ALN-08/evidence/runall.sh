#!/bin/bash
# usage: runall.sh <rustar binary> <outtag> [cell list file]
# runs every reproducer with STAR_ref and the given rustar; per-cell verdicts in results_<tag>.tsv
source $HOME/scratch/star_rustar_fuzz/code/cluster/env.sh
RC=$SRF/rc_stitch
BIN=$1; TAG=$2; LIST=${3:-$RC/mycells.txt}
OUT=$RC/results_$TAG.tsv; : > $OUT
mkdir -p $RC/outs_$TAG
for c in $(cat $LIST); do
  d=$RC/repro/$c
  STAR=$SRF/bin/STAR_ref RUSTAR=$BIN bash $d/run.sh > $RC/outs_$TAG/$c.diff 2>&1
  for t in star rustar; do
    grep -v '^@' $d/out/$t/Aligned.out.sam > $RC/outs_$TAG/$c.$t.sam 2>/dev/null
    if [ -e $d/out/$t/SJ.out.tab ]; then cp $d/out/$t/SJ.out.tab $RC/outs_$TAG/$c.$t.sj; else : > $RC/outs_$TAG/$c.$t.sj; fi
    grep -E "Uniquely mapped reads number|mapped to multiple loci|too many loci|too short|unmapped: other|too many mismatches" $d/out/$t/Log.final.out 2>/dev/null | grep Number | sed 's/ *|//;s/^ *//' > $RC/outs_$TAG/$c.$t.log
  done
  sam=same; sams=same; sj=same; lg=same
  cmp -s $RC/outs_$TAG/$c.star.sam $RC/outs_$TAG/$c.rustar.sam || sam=DIFF
  cmp -s <(sort $RC/outs_$TAG/$c.star.sam) <(sort $RC/outs_$TAG/$c.rustar.sam) || sams=DIFF
  # mapped records only, sorted, without the unmapped-mate record rustar writes
  samm=same
  cmp -s <(awk -F'\t' '!and($2,4)' $RC/outs_$TAG/$c.star.sam | sort) <(awk -F'\t' '!and($2,4)' $RC/outs_$TAG/$c.rustar.sam | sort) || samm=DIFF
  cmp -s $RC/outs_$TAG/$c.star.sj $RC/outs_$TAG/$c.rustar.sj || sj=DIFF
  cmp -s $RC/outs_$TAG/$c.star.log $RC/outs_$TAG/$c.rustar.log || lg=DIFF
  printf "%s\tsam=%s\tsam_sorted=%s\tsam_mapped=%s\tsj=%s\tlog=%s\n" $c $sam $sams $samm $sj $lg >> $OUT
  rm -rf $d/out
done
echo "== summary $TAG"; cut -f2- $OUT | sort | uniq -c
