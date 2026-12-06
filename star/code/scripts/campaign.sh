#!/usr/bin/env bash
# One fuzzing instance group on one machine:  ENGINE=<e> SURFACE=<s> TAG=<campaign> DUR=<seconds> scripts/campaign.sh
#   ENGINE   afl | afl-blind | libafl | libfuzzer | hfuzz      SURFACE  align | solo | fastq | fasta | gtf
#   TAG      campaign name (results go to $SRF/runs/$TAG/)      DUR      seconds of fuzzing
#   NCPU     fuzzing processes (default: all CPUs; the campaigns used 16)
#   optional: WORLDS (directory of worlds), SRF_NOPARAMS=1 (default parameters only)
# The fuzzers write to a private temporary directory; only archives go to $SRF/runs/$TAG/:
#   find_<engine>_<surface>_<id>.tgz   findings stored by the harness   stats_*.txt  progress every 5 minutes
#   corpus_<engine>_<surface>_<id>.tgz main corpus and fuzzer logs
source "$(dirname "$0")/env.sh"
ENGINE=${ENGINE:-afl}; SURFACE=${SURFACE:-align}; TAG=${TAG:-pilot}; DUR=${DUR:-3000}
N=${NCPU:-$NPROC}; ID=${RUN_ID:-$(date +%s)$(printf %05d $(($$ % 100000)))}   # numeric: tools/triage.py parses it
T=${TMPDIR:-/tmp}/srf_$ID; RUN=$SRF/runs/$TAG; mkdir -p $T/bin $T/work $T/find $T/out $RUN
trap 'rm -rf $T' EXIT
trap 'pkill -f "$T/"; exit 143' TERM INT   # stop the fuzzers, then the EXIT trap cleans up
cp -r ${WORLDS:-$SRF/worlds} $T/worlds; cp -r $SRF/seeds/$SURFACE $T/seeds
cp $SRF/bin/STAR_afl $SRF/bin/rustar_afl $SRF/bin/srf_afl $SRF/bin/srf_libfuzzer $T/bin/
[ -x $SRF/bin/libafl-fuzz ] && cp $SRF/bin/libafl-fuzz $T/bin/
SMAP=$(AFL_DUMP_MAP_SIZE=1 $T/bin/STAR_afl); RMAP=$(AFL_DUMP_MAP_SIZE=1 $T/bin/rustar_afl)
SMAP=$(( (SMAP + 63) / 64 * 64 )); RMAP=$(( (RMAP + 63) / 64 * 64 ))
export SRF_SURFACE=$SURFACE SRF_WORLDS=$T/worlds SRF_STAR=$T/bin/STAR_afl SRF_RUSTAR=$T/bin/rustar_afl
export SRF_WORK=$T/work SRF_FIND=$T/find SRF_STAR_MAP=$SMAP SRF_RUSTAR_MAP=$RMAP SRF_TIMEOUT_MS=20000
[ "$ENGINE" = afl-blind ] && export SRF_NOFEEDBACK=1
export AFL_MAP_SIZE=$(( 65536 + (1 << 19) ))   # the harness registers 2^19 feedback guards besides its own edges
export AFL_SKIP_CPUFREQ=1 AFL_NO_AFFINITY=1 AFL_I_DONT_CARE_ABOUT_MISSING_CRASHES=1 AFL_NO_UI=1 AFL_FAST_CAL=1
export AFL_IGNORE_SEED_PROBLEMS=1 AFL_SKIP_CRASHES=1 AFL_FORKSRV_INIT_TMOUT=60000 AFL_NO_STARTUP_CALIBRATION=1
echo "engine=$ENGINE surface=$SURFACE tag=$TAG dur=$DUR host=$(hostname -s) cpus=$N star_map=$SMAP rustar_map=$RMAP afl_map=$AFL_MAP_SIZE start=$(date +%s)"
# structured surfaces: header (16) + 1..12 records of 32 bytes; shorter inputs are rejected by the decoder
MAXLEN=400; MINLEN="-g 48"
case $SURFACE in fastq|fasta|gtf) MAXLEN=4096; MINLEN="";; esac
collect() {  # archive findings and statistics (atomic rename, one file each)
  tar czf $RUN/.find_${ENGINE}_${SURFACE}_$ID.tgz -C $T find 2>/dev/null && mv $RUN/.find_${ENGINE}_${SURFACE}_$ID.tgz $RUN/find_${ENGINE}_${SURFACE}_$ID.tgz
  { echo "time=$(date +%s) elapsed=$(( $(date +%s) - T0 )) buckets=$(ls $T/find | wc -l)"
    cat $T/out/*/fuzzer_stats 2>/dev/null | grep -E "^(execs_done|execs_per_sec|corpus_count|edges_found|stability|saved_crashes|saved_hangs)" | awk '{k[$1]+=$3} END{for(i in k) printf "%s=%s ", i, k[i]; print ""}'
  } >> $RUN/stats_${ENGINE}_${SURFACE}_$ID.txt
}
T0=$(date +%s); echo $T0 > $T/find/START
case $ENGINE in
libafl)
  # libafl-fuzz starts its own clients, one per core of AFL_CORES (no -M/-S)
  export AFL_CORES=$(taskset -cp $$ | sed 's/.*: //') AFL_BROKER_PORT=$((20000 + $$ % 20000))
  # libafl-fuzz takes its execution timeout from AFL_HANG_TMOUT (default 100 ms, about one test case here), not from -t
  export AFL_HANG_TMOUT=120000 AFL_IGNORE_SEED_ISSUES=1
  ( $T/bin/libafl-fuzz -i $T/seeds -o $T/out -t 120000 -G $MAXLEN $MINLEN -V $DUR -- $T/bin/srf_afl > $T/out_0.log 2>&1; echo "libafl-fuzz ended rc=$?" ) & ;;
afl|afl-blind)
  SCHED=(explore fast coe lin quad exploit rare explore fast coe lin quad exploit rare explore fast)
  for i in $(seq 0 $((N - 1))); do
    role="-S s$i"; [ $i = 0 ] && role="-M m0"
    extra="-p ${SCHED[$((i % 16))]}"
    [ $((i % 4)) = 3 ] && extra="$extra -L 0"   # MOpt mutator on a quarter of the instances
    ( $AFL_ROOT/afl-fuzz -i $T/seeds -o $T/out $role -t 120000 -m none -G $MAXLEN $MINLEN -V $DUR $extra -- $T/bin/srf_afl > $T/out_$i.log 2>&1; echo "instance $i ended rc=$?" ) &
    sleep 1
  done ;;
hfuzz)
  mkdir -p $T/corpus $T/hfw; cp $SRF/bin/srf_hfuzz $T/bin/
  ( $SRF/src/honggfuzz/honggfuzz -i $T/seeds -o $T/corpus -W $T/hfw -n $N -t 300 -F $MAXLEN --run_time $DUR -q -- $T/bin/srf_hfuzz > $T/out_0.log 2>&1; echo "honggfuzz ended rc=$?" ) & ;;
libfuzzer)
  mkdir -p $T/corpus
  ( cd $T && $T/bin/srf_libfuzzer $T/corpus $T/seeds -fork=$N -ignore_crashes=1 -ignore_timeouts=1 -ignore_ooms=1 -max_len=$MAXLEN -len_control=0 \
      -timeout=300 -rss_limit_mb=0 -max_total_time=$DUR -print_final_stats=1 > $T/out_0.log 2>&1; echo "libfuzzer ended rc=$?" ) & ;;
*) echo "unknown ENGINE $ENGINE"; exit 2;;
esac
while true; do
  sleep ${POLL:-300} & wait $!
  pgrep -u $USER -f "$T/" > /dev/null || break
  collect
  [ $(( $(date +%s) - T0 )) -gt $((DUR + 600)) ] && break
done
pkill -u $USER -f "$T/" 2>/dev/null; wait
collect
tail -3 $T/out_0.log | cut -c1-300
tar czf $RUN/corpus_${ENGINE}_${SURFACE}_$ID.tgz -C $T $( [ -d $T/out/m0/queue ] && echo out/m0/queue || echo corpus ) $(cd $T && ls out_*.log out/*/fuzzer_stats out/*/plot_data 2>/dev/null) 2>/dev/null
echo "done buckets=$(ls $T/find | wc -l) end=$(date +%s)"
