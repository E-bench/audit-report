#!/bin/bash
# For every paired-end reproducer: run each mate alone as a single-end read with both reference tools.
source $HOME/scratch/star_rustar_fuzz/code/cluster/env.sh
RC=$SRF/rc_stitch
RUSTAR_BIN=${1:-$SRF/bin/rustar_ref}; TAG=${2:-ref}
mkdir -p $RC/repro_se $RC/outs_se_$TAG
: > $RC/results_se_$TAG.tsv
for c in $(cat $RC/mycells.txt); do
  d=$RC/repro/$c
  [ -e $d/reads_2.fq ] || continue
  for m in 1 2; do
    e=$RC/repro_se/${c}_m$m
    rm -rf $e; mkdir -p $e
    cp $d/genome.fa $d/annotation.gtf $e/
    cp $d/reads_$m.fq $e/reads_1.fq
    sed 's/--readFilesIn reads_1.fq reads_2.fq/--readFilesIn reads_1.fq/' $d/run.sh > $e/run.sh
    STAR=$SRF/bin/STAR_ref RUSTAR=$RUSTAR_BIN bash $e/run.sh > $RC/outs_se_$TAG/${c}_m$m.diff 2>&1
    for t in star rustar; do grep -v '^@' $e/out/$t/Aligned.out.sam | cut -f1-9,12- > $RC/outs_se_$TAG/${c}_m$m.$t.sam 2>/dev/null; if [ -e $e/out/$t/SJ.out.tab ]; then cp $e/out/$t/SJ.out.tab $RC/outs_se_$TAG/${c}_m$m.$t.sj; else : > $RC/outs_se_$TAG/${c}_m$m.$t.sj; fi; 
      grep -E "Uniquely mapped reads number|mapped to multiple loci|too many loci|too short|unmapped: other|too many mismatches" $e/out/$t/Log.final.out 2>/dev/null | grep Number | sed 's/ *|//;s/^ *//' > $RC/outs_se_$TAG/${c}_m$m.$t.log; done
    sam=same; sj=same; lg=same
    cmp -s $RC/outs_se_$TAG/${c}_m$m.star.sam $RC/outs_se_$TAG/${c}_m$m.rustar.sam || sam=DIFF
    cmp -s $RC/outs_se_$TAG/${c}_m$m.star.sj $RC/outs_se_$TAG/${c}_m$m.rustar.sj || sj=DIFF
    cmp -s $RC/outs_se_$TAG/${c}_m$m.star.log $RC/outs_se_$TAG/${c}_m$m.rustar.log || lg=DIFF
    printf "%s\tm%s\tlen=%s\tnrecS=%s\tnrecR=%s\tsam=%s\tsj=%s\tlog=%s\n" $c $m $(sed -n 2p $e/reads_1.fq | tr -d '\n' | wc -c) $(wc -l < $RC/outs_se_$TAG/${c}_m$m.star.sam) $(wc -l < $RC/outs_se_$TAG/${c}_m$m.rustar.sam) $sam $sj $lg >> $RC/results_se_$TAG.tsv
    rm -rf $e
  done
done
cat $RC/results_se_$TAG.tsv
