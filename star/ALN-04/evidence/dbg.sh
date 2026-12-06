#!/bin/bash
# usage: dbg.sh <cell> <rustar bin> [read name]  -- one reproducer, rustar debug output for one read
# env: READS="file1 [file2]" to override reads; EXTRA= extra align args; HEADN= max debug lines; WITHSTAR=1 also run STAR
source $HOME/scratch/star_rustar_fuzz/code/cluster/env.sh >/dev/null 2>&1
RC=$SRF/rc_stitch
c=$1; BIN=${2:-$SRF/bin/rustar_ref}; RN=${3:-r0}
d=$RC/repro/$c; t=$RC/tmp/dbg_${c}_$$; rm -rf $t; mkdir -p $t/idx $t/sidx
reads="$d/reads_1.fq"; [ -e $d/reads_2.fq ] && reads="$reads $d/reads_2.fq"
[ -n "$READS" ] && reads="$READS"
GG=$(grep -m1 'RUSTAR --runMode genomeGenerate' $d/run.sh | sed 's/.*--genomeFastaFiles genome.fa//; s/--genomeDir.*//; s/--sjdbGTFfile annotation.gtf/--sjdbGTFfile '$(echo $d | sed 's/\//\\\//g')'\/annotation.gtf/')
$BIN --runMode genomeGenerate --runThreadN 1 --genomeFastaFiles $d/genome.fa $GG --genomeDir $t/idx --outFileNamePrefix $t/idx_ > $t/gen.log 2>&1 || tail -3 $t/gen.log
$BIN --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn $reads --genomeDir $t/idx --outFileNamePrefix $t/ --readNameFilter $RN $EXTRA 2>&1 | grep -v "INFO \|^$" | cut -c1-${CUTN:-400} | head -${HEADN:-200}
echo "--- rustar SAM"; grep -v '^@' $t/Aligned.out.sam | cut -f1-9,12-
if [ -n "$WITHSTAR" ]; then
  $SRF/bin/STAR_ref --runMode genomeGenerate --runThreadN 1 --genomeFastaFiles $d/genome.fa $GG --genomeDir $t/sidx --outFileNamePrefix $t/sidx_ > $t/sgen.log 2>&1
  mkdir -p $t/s; $SRF/bin/STAR_ref --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn $reads --genomeDir $t/sidx --outFileNamePrefix $t/s/ $EXTRA > $t/s.log 2>&1
  echo "--- STAR SAM"; grep -v '^@' $t/s/Aligned.out.sam | cut -f1-9,12-
  grep -E "Uniquely mapped reads number|mapped to multiple loci|too many loci|too short|unmapped: other|too many mismatches" $t/s/Log.final.out | grep Number | sed 's/ *|//;s/^ *//' | awk -F'\t' '$2>0'
fi
rm -rf $t
