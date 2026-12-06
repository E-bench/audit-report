#!/usr/bin/env bash
ulimit -c 0   # QEMU writes a 0.5 GB core file per crashing guest otherwise
# One machine of one HYBRID campaign: AFL++ on the differential harness + concolic execution (SymQEMU) of the two real
# programs on AFL++'s queue.  Derived from scripts/campaign.sh (engine `afl`); same conventions and outputs.
#   ENGINE   concolic                               SURFACE  fastq | fasta | gtf   (raw-file surfaces only)
#   TAG      campaign name (results go to $SRF/runs/$TAG/)      DUR  seconds of fuzzing
#   CONC     concolic workers (default 4); one more CPU runs the importer (see below); the remaining CPUs run AFL++
#            instances exactly as in scripts/campaign.sh (m0, s1, ...: 11 of them on 16 CPUs)
#   CONC_TIMEOUT  wall-clock limit of one concolic execution in seconds (default 90)
#   CONC_TARGETS  star,rustar (default) | star | rustar : programs executed concolically (workers alternate)
# Everything the fuzzers write stays in a temporary directory; only archives go to $SRF/runs/$TAG/:
#   find_concolic_<surface>_<job>.tgz    findings stored by the harness (find/START = start time)
#   stats_concolic_<surface>_<job>.txt   every 10 min: buckets, AFL++ totals, concolic counters (one JSON line)
#   corpus_concolic_<surface>_<job>.tgz  m0's queue, the importer's queue, inputs the concolic executor delivered, logs
#   conc_concolic_<surface>_<job>.json   final counters of the concolic executor
source "$(dirname "$0")/../scripts/env.sh"
ENGINE=${ENGINE:-concolic}; SURFACE=${SURFACE:-fastq}; TAG=${TAG:-pilot}; DUR=${DUR:-3000}
CONC=${CONC:-4}; CONC_TIMEOUT=${CONC_TIMEOUT:-90}; CONC_TARGETS=${CONC_TARGETS:-star,rustar}
CC_DIR=$CODE/concolic; C=$SRF/concolic
case $SURFACE in fastq|fasta|gtf) ;; *) echo "concolic: SURFACE must be fastq, fasta or gtf (raw input file)"; exit 2;; esac
[ "$ENGINE" = concolic ] || { echo "concolic/campaign.sh runs ENGINE=concolic only"; exit 2; }
N=${NCPU:-$NPROC}; ID=${RUN_ID:-$(date +%s)$(printf %05d $(($$ % 100000)))}; HOSTN=$(hostname -s)
NAFL=$((N - CONC - 1)); [ $NAFL -ge 1 ] || { echo "CONC must be smaller than the CPU count - 1"; exit 2; }
T=${TMPDIR:-/tmp}/srf_$ID; RUN=${RUN_DIR:-$SRF/runs/$TAG}; mkdir -p $T/bin $T/work $T/find $T/out $T/outc $T/conc/bin $T/conc/lib $T/conc/work $RUN
trap 'rm -rf $T' EXIT
cp -r $SRF/worlds $T/worlds; cp -r $SRF/seeds/$SURFACE $T/seeds
cp $SRF/bin/STAR_afl $SRF/bin/rustar_afl $SRF/bin/srf_afl $T/bin/
cp $SRF/bin/STAR_ref $SRF/bin/rustar_ref $T/bin/                       # the programs the concolic executor runs
cp $C/bin/symqemu-x86_64 $T/conc/bin/ && cp $C/lib/* $T/conc/lib/ && [ -e $T/conc/lib/srf_import_only.so ] || { echo "SymQEMU not built (run concolic/build.sh)"; exit 2; }
SMAP=$(AFL_DUMP_MAP_SIZE=1 $T/bin/STAR_afl); RMAP=$(AFL_DUMP_MAP_SIZE=1 $T/bin/rustar_afl)
SMAP=$(( (SMAP + 63) / 64 * 64 )); RMAP=$(( (RMAP + 63) / 64 * 64 ))
export SRF_SURFACE=$SURFACE SRF_WORLDS=$T/worlds SRF_STAR=$T/bin/STAR_afl SRF_RUSTAR=$T/bin/rustar_afl
export SRF_WORK=$T/work SRF_FIND=$T/find SRF_STAR_MAP=$SMAP SRF_RUSTAR_MAP=$RMAP SRF_TIMEOUT_MS=20000
export AFL_MAP_SIZE=$(( 32768 + SMAP + RMAP ))
export AFL_SKIP_CPUFREQ=1 AFL_NO_AFFINITY=1 AFL_I_DONT_CARE_ABOUT_MISSING_CRASHES=1 AFL_NO_UI=1 AFL_FAST_CAL=1
export AFL_IGNORE_SEED_PROBLEMS=1 AFL_SKIP_CRASHES=1 AFL_FORKSRV_INIT_TMOUT=60000 AFL_NO_STARTUP_CALIBRATION=1
echo "engine=$ENGINE surface=$SURFACE tag=$TAG dur=$DUR node=$HOSTN cpus=$N afl_instances=$NAFL importer=1 concolic_workers=$CONC conc_timeout=$CONC_TIMEOUT conc_targets=$CONC_TARGETS star_map=$SMAP rustar_map=$RMAP afl_map=$AFL_MAP_SIZE start=$(date +%s)"
cat $C/VERSIONS.txt
MAXLEN=4096
collect() {  # archive findings and statistics to scratch (atomic rename, one file each)
  tar czf $RUN/.find_${ENGINE}_${SURFACE}_$ID.tgz -C $T find 2>/dev/null && mv $RUN/.find_${ENGINE}_${SURFACE}_$ID.tgz $RUN/find_${ENGINE}_${SURFACE}_$ID.tgz
  { echo "time=$(date +%s) elapsed=$(( $(date +%s) - T0 )) buckets=$(ls $T/find | wc -l)"
    cat $T/out/*/fuzzer_stats 2>/dev/null | grep -E "^(execs_done|execs_per_sec|corpus_count|edges_found|stability|saved_crashes|saved_hangs)" | awk '{k[$1]+=$3} END{for(i in k) printf "%s=%s ", i, k[i]; print ""}'
    echo "concolic=$(tr -d ' \n' < $T/conc/stats.json 2>/dev/null) imported_now=$(ls $T/outc/cimp/queue 2>/dev/null | grep -c ',sync:concolic,')"
  } >> $RUN/stats_${ENGINE}_${SURFACE}_$ID.txt
}
T0=$(date +%s); echo $T0 > $T/find/START
FUZZ=$AFL_ROOT/afl-fuzz
SCHED=(explore fast coe lin quad exploit rare explore fast coe lin quad exploit rare explore fast)
for i in $(seq 0 $((NAFL - 1))); do
  role="-S s$i"; [ $i = 0 ] && role="-M m0"
  extra="-p ${SCHED[$i]}"
  [ $((i % 4)) = 3 ] && extra="$extra -L 0"   # MOpt mutator on a quarter of the instances
  ( $FUZZ -i $T/seeds -o $T/out $role -t 120000 -m none -G $MAXLEN -V $DUR $extra -- $T/bin/srf_afl > $T/out_$i.log 2>&1; echo "instance $i ended rc=$?" ) &
  sleep 1
done
# The importer: one more afl-fuzz on the same harness, main instance of its own sync directory $T/outc, whose job is to
# execute what the concolic executor generates (differential check + findings by the harness, as for every execution)
# and to keep the inputs that are interesting.  It is linked into the campaign's sync directory once the campaign runs,
# so m0 and the secondaries import what it kept, like from any other instance.  (m0 itself is too busy for this job:
# it has to import the finds of all secondaries at ~13 executions/s.)  The importer does not mutate: a no-op custom
# mutator (import_only_mutator.c) makes it finish a queue entry in 100 ms, so that it serves the helper's sync
# requests at once - afl-fuzz looks at other instances only between two queue entries.  The helper stops it at the
# end (-V counts fuzzing time only, importing extends the deadline, so an importer never reaches it).
( AFL_CUSTOM_MUTATOR_LIBRARY=$T/conc/lib/srf_import_only.so AFL_CUSTOM_MUTATOR_ONLY=1 AFL_DISABLE_TRIM=1 AFL_FRAMESHIFT_DISABLE=1 \
  $FUZZ -i $T/seeds -o $T/outc -M cimp -t 120000 -m none -G $MAXLEN -V $DUR -p explore -- $T/bin/srf_afl > $T/out_cimp.log 2>&1; echo "importer ended rc=$?" ) &
sleep 5; ln -s $T/outc/cimp $T/out/cimp
# The concolic executor: takes inputs from every instance's queue, runs STAR_ref / rustar_ref under SymQEMU on them and
# publishes the generated inputs as instance "concolic" of the importer's sync directory.
( python3 $CC_DIR/conc_helper.py --afl-out $T/out --pub-out $T/outc --main cimp --campaign-main m0 --name concolic --surface $SURFACE --worlds $T/worlds \
    --star $T/bin/STAR_ref --rustar $T/bin/rustar_ref --targets $CONC_TARGETS --symqemu $T/conc/bin/symqemu-x86_64 --libdir $T/conc/lib \
    --work $T/conc/work --workers $CONC --timeout $CONC_TIMEOUT --dur $DUR --stop-main --stats $T/conc/stats.json > $T/conc_helper.log 2>&1
  echo "concolic helper ended rc=$?" ) &
while sleep ${POLL:-600}; do [ -z "$(jobs -r)" ] && break; collect; [ $(( $(date +%s) - T0 )) -gt $((DUR + 900)) ] && break; done
kill $(jobs -p) 2>/dev/null; wait
collect
tail -3 $T/out_0.log | cut -c1-300
tail -4 $T/conc_helper.log | cut -c1-2000
cp $T/conc/stats.json $RUN/conc_${ENGINE}_${SURFACE}_$ID.json 2>/dev/null
# keep the main instance's corpus, what the concolic executor delivered, and the logs (small) for later analysis
tar czf $RUN/corpus_${ENGINE}_${SURFACE}_$ID.tgz -C $T out/m0/queue outc/cimp/queue outc/concolic/queue conc_helper.log conc/stats.json \
   $(cd $T && ls out_*.log out/*/fuzzer_stats out/*/plot_data conc/work/sample_*.log 2>/dev/null) 2>/dev/null
echo "concolic summary: generated_files=$(python3 -c "import json;s=json.load(open('$T/conc/stats.json'));print(s['gen_files'],'unique_new='+str(s['gen_unique']),'delivered='+str(s['delivered']),'executed_by_afl='+str(s['executed_by_afl']),'imported_by_afl='+str(s['imported_by_afl']),'imported_by_campaign='+str(s['imported_by_campaign']),'runs='+str(s['runs']),'execs_per_sec='+str(s['execs_per_sec']))")"
echo "done buckets=$(ls $T/find | wc -l) end=$(date +%s)"
