#!/usr/bin/env bash
# Turn minimised cases into stand-alone reproducer directories (inputs + run.sh + observed outputs):
#   scripts/export_cases.sh <run tag> <list.tsv: cell surface ...> <out dir> [rustar build, default ref]
# Cases come from $SRF/runs/<tag>/min_cases.tgz (written by triage.sh). observed/ holds the outputs of STAR_ref and
# rustar_<build>.
source "$(dirname "$0")/env.sh"
RUN=$SRF/runs/${1:?}; LIST=${2:?}; OUT=${3:?}; RB=${4:-ref}
export SRF_WORLDS=${WORLDS:-$SRF/worlds} SRF_STAR=$SRF/bin/STAR_ref SRF_RUSTAR=$SRF/bin/rustar_$RB SRF_WORK=${TMPDIR:-/tmp}/srf_exp_$$
D=${TMPDIR:-/tmp}/srf_expd_$$; mkdir -p $D/cases $OUT; trap 'rm -rf $D $SRF_WORK' EXIT
tar xzf $RUN/min_cases.tgz -C $D/cases
while IFS=$'\t' read -r cell surf rest; do
  SRF_SURFACE=$surf $SRF/bin/srf_tool export $D/cases/$cell.bin $OUT/$cell > /dev/null 2>&1
  ( cd $OUT/$cell && STAR=$SRF_STAR RUSTAR=$SRF_RUSTAR timeout 120 ./run.sh > observed_run.log 2>&1; mkdir -p observed
    for s in star rustar; do mkdir -p observed/$s; cp out/$s/Aligned.out.sam out/$s/SJ.out.tab out/$s/Log.final.out out/$s/run.log out/$s/Chimeric.out.junction out/$s/ReadsPerGene.out.tab out/$s/Unmapped.out.mate* observed/$s/ 2>/dev/null; cp -r out/$s/Solo.out observed/$s/ 2>/dev/null; done; rm -rf out )
done < $LIST
cp $LIST $OUT/INDEX.tsv; echo "$(ls $OUT | wc -l) entries in $OUT"
