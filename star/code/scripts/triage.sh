#!/usr/bin/env bash
# Aggregate a campaign's findings, confirm them on the reference binaries, minimise and group:  TAG=<campaign> scripts/triage.sh
#   STEP=all (default) | aggregate | minimize | classes
#   STEP=patch PATCH_BINS="O1 ALLRS ALL2 ALL2@fix2": replay every class on patched builds (bin/rustar_<X>, and
#        bin/STAR_<Y> for a name X@Y) -> $SRF/runs/$TAG/patch_matrix.tsv (summary: tools/matrix_summary.py)
source "$(dirname "$0")/env.sh"
RUN=$SRF/runs/${TAG:?}; T=${TMPDIR:-/tmp}/srf_tri_$$; mkdir -p $T; trap 'rm -rf $T' EXIT
# private copies: a rebuild or a new set of worlds must not change a running triage
cp -r ${WORLDS:-$SRF/worlds} $T/worlds; cp $SRF/bin/STAR_ref $SRF/bin/rustar_ref $SRF/bin/srf_tool $T/
export SRF_WORLDS=$T/worlds SRF_STAR=$T/STAR_ref SRF_RUSTAR=$T/rustar_ref SRF_TOOL=$T/srf_tool
STEP=${STEP:-all}
if [ $STEP = all ] || [ $STEP = aggregate ]; then python3 -I $CODE/tools/triage.py $RUN; fi
if [ $STEP = all ] || [ $STEP = minimize ]; then python3 -I $CODE/tools/minimize.py $RUN $T/min $NPROC; fi
if [ $STEP = all ] || [ $STEP = classes ]; then python3 -I $CODE/tools/classes.py $RUN; fi
if [ $STEP = patch ]; then cp $SRF/bin/rustar_* $SRF/bin/STAR_* $T/; SRF_BINDIR=$T python3 -I $CODE/tools/patch_matrix.py $RUN $T/pm "${PATCH_BINS:?}" $NPROC; fi
