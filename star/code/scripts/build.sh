#!/usr/bin/env bash
# Build steps (default: all, in this order):
#   afl star_ref star_afl rustar_ref rustar_afl libafl hfuzz harness worlds seeds
# STEPS="..." selects steps. Outputs go to $SRF/bin (binaries), $SRF/worlds, $SRF/seeds; logs to $SRF/logs.
#   afl         AFL++ (afl-fuzz, afl-clang-fast++, runtime)
#   star_ref    STAR, default Makefile with g++                         -> bin/STAR_ref
#   star_afl    STAR with afl-clang-fast++ (edge coverage)              -> bin/STAR_afl
#   rustar_ref  rustar, cargo build --release                           -> bin/rustar_ref
#   rustar_afl  rustar, release profile + SanitizerCoverage + AFL++ rt  -> bin/rustar_afl
#   libafl      LibAFL's libafl-fuzz (needs a recent stable rustc via rustup)
#   hfuzz       honggfuzz (and libunwind with ptrace support if missing)
#   harness     srf_afl (AFL++ / LibAFL), srf_libfuzzer, srf_hfuzz, srf_tool
#   worlds      the five synthetic genomes, indexed by both programs (index files must be identical)
#   seeds       seed corpora for every surface
source "$(dirname "$0")/env.sh"
STEPS=${STEPS:-afl star_ref star_afl rustar_ref rustar_afl libafl hfuzz harness worlds seeds}
J=$NPROC
echo "host=$(hostname) cpus=$J"; for t in clang clang++ llvm-config gcc g++ cargo rustc; do printf '%s: ' $t; command -v $t || echo missing; done
clang --version | head -1; rustc --version; gcc --version | head -1
for s in $STEPS; do echo "=== $s"; case $s in
afl)
  cd $AFL_ROOT && make -j$J source-only NO_NYX=1 NO_PYTHON=1 > $SRF/logs/afl-make.log 2>&1; echo "afl make rc=$?"; tail -5 $SRF/logs/afl-make.log
  ls -la afl-fuzz afl-clang-fast++ afl-compiler-rt.o
  ;;
star_ref)
  rm -rf $SRF/build/star_ref && cp -r $SRF/src/STAR/source $SRF/build/star_ref && cd $SRF/build/star_ref && make -j$J STAR CXX=g++ CC=gcc > $SRF/logs/star_ref.log 2>&1; echo "star_ref rc=$?"
  cp -f STAR $SRF/bin/STAR_ref && $SRF/bin/STAR_ref --version; rm -rf $SRF/build/star_ref
  ;;
star_afl)
  rm -rf $SRF/build/star_afl && cp -r $SRF/src/STAR/source $SRF/build/star_afl && cd $SRF/build/star_afl
  export AFL_PATH=$AFL_ROOT AFL_QUIET=1
  OMPDIR=$(dirname $(find $(llvm-config --prefix)/lib -name libomp.so | head -1))
  make -j$J STAR CXX=$AFL_ROOT/afl-clang-fast++ CC=$AFL_ROOT/afl-clang-fast LDFLAGSextra="-Wl,-rpath,$OMPDIR" > $SRF/logs/star_afl.log 2>&1; echo "star_afl rc=$?"
  cp -f STAR $SRF/bin/STAR_afl && echo "edges: $(AFL_DUMP_MAP_SIZE=1 $SRF/bin/STAR_afl)"; rm -rf $SRF/build/star_afl
  ;;
rustar_ref)
  rm -rf $SRF/build/rustar_ref && cp -r $SRF/src/rustar-aligner $SRF/build/rustar_ref && cd $SRF/build/rustar_ref
  cargo build --release --locked --offline > $SRF/logs/rustar_ref.log 2>&1; echo "rustar_ref rc=$?"
  cp -f target/release/rustar-aligner $SRF/bin/rustar_ref && $SRF/bin/rustar_ref --version; rm -rf $SRF/build/rustar_ref
  ;;
rustar_afl)
  rm -rf $SRF/build/rustar_afl && cp -r $SRF/src/rustar-aligner $SRF/build/rustar_afl && cd $SRF/build/rustar_afl
  # same optimisation profile as the release build (no debug assertions), plus SanitizerCoverage pc-guard edges
  # reported to the AFL++ runtime that is linked in
  RUSTFLAGS="-C passes=sancov-module -C llvm-args=-sanitizer-coverage-level=3 -C llvm-args=-sanitizer-coverage-trace-pc-guard -C link-arg=$AFL_ROOT/afl-compiler-rt.o" \
    cargo build --release --locked --offline --config 'profile.release.strip=false' > $SRF/logs/rustar_afl.log 2>&1; echo "rustar_afl rc=$?"
  cp -f target/release/rustar-aligner $SRF/bin/rustar_afl && echo "edges: $(AFL_DUMP_MAP_SIZE=1 $SRF/bin/rustar_afl)"; rm -rf $SRF/build/rustar_afl
  ;;
libafl)
  # libafl-fuzz (LibAFL's afl-fuzz replacement) needs a newer rustc than the one used for rustar: rustup stable
  cd $SRF/src/LibAFL/fuzzers/forkserver/libafl-fuzz && cargo +stable build --release > $SRF/logs/libafl.log 2>&1; echo "libafl-fuzz rc=$?"
  f=$(ls $SRF/src/LibAFL/fuzzers/forkserver/libafl-fuzz/target/release/libafl-fuzz $SRF/src/LibAFL/target/release/libafl-fuzz 2>/dev/null | head -1)
  [ -n "$f" ] && cp -f $f $SRF/bin/libafl-fuzz
  ;;
hfuzz)
  # honggfuzz needs libunwind with ptrace support (libunwind-ptrace.h); built privately if the system has none
  U=$SRF/build/libunwind
  if ! echo '#include <libunwind-ptrace.h>' | gcc -E - >/dev/null 2>&1 && [ ! -f $U/include/libunwind-ptrace.h ]; then
    B=$SRF/build/unw_src; rm -rf $B; mkdir -p $B && cd $B && curl -sL https://github.com/libunwind/libunwind/releases/download/v1.8.1/libunwind-1.8.1.tar.gz | tar xz && cd libunwind-1.8.1 \
      && CC=gcc CXX=g++ ./configure --prefix=$U --disable-tests --disable-documentation --disable-minidebuginfo --disable-zlibdebuginfo > $SRF/logs/libunwind.log 2>&1 \
      && make -j$J >> $SRF/logs/libunwind.log 2>&1 && make install >> $SRF/logs/libunwind.log 2>&1; echo "libunwind rc=$?"; rm -rf $B
  fi
  cd $SRF/src/honggfuzz && make clean >/dev/null 2>&1
  CC=gcc CFLAGS="-O3 -I$U/include" LDFLAGS="-L$U/lib -Wl,-rpath,$U/lib" make -j$J CC=gcc > $SRF/logs/hfuzz.log 2>&1 \
    || CC=gcc CFLAGS="-O3 -I$U/include" LDFLAGS="-L$U/lib -Wl,-rpath,$U/lib" make CC=gcc >> $SRF/logs/hfuzz.log 2>&1   # serial retry: the parallel build can race
  rc=$?; echo "honggfuzz rc=$rc"; [ $rc = 0 ] || grep -m5 -B2 -A5 'rror' $SRF/logs/hfuzz.log
  ls -la honggfuzz hfuzz_cc/hfuzz-clang++
  ;;
harness)
  cd $CODE/harness
  $AFL_ROOT/afl-clang-fast++ -std=c++17 -O2 -DSRF_ENGINE_AFL -fsanitize=fuzzer fuzz_entry.cpp -o $SRF/bin/srf_afl; echo "srf_afl rc=$?"
  clang++ -std=c++17 -O2 -DSRF_ENGINE_LIBFUZZER -fsanitize=fuzzer fuzz_entry.cpp -o $SRF/bin/srf_libfuzzer; echo "srf_libfuzzer rc=$?"
  g++ -std=c++17 -O2 srf_tool.cpp -o $SRF/bin/srf_tool; echo "srf_tool rc=$?"
  if [ -x $SRF/src/honggfuzz/hfuzz_cc/hfuzz-clang++ ]; then
    $SRF/src/honggfuzz/hfuzz_cc/hfuzz-clang++ -std=c++17 -O2 -DSRF_ENGINE_PCGUARD fuzz_entry.cpp -o $SRF/bin/srf_hfuzz; echo "srf_hfuzz rc=$?"
  fi
  ;;
worlds)
  # WORLDS_OUT: where to write (default $SRF/worlds)
  WOUT=${WORLDS_OUT:-$SRF/worlds}
  rm -rf $WOUT && python3 -I $CODE/tools/make_worlds.py $WOUT
  for w in $WOUT/w[0-9]*; do ( cd $w; mkdir -p star_idx rustar_idx
     $SRF/bin/STAR_ref --runMode genomeGenerate --runThreadN 1 --genomeDir star_idx --genomeFastaFiles genome.fa $(cat genomeGenerate.args) --outFileNamePrefix star_idx/gen_ > star_gen.log 2>&1; echo "$(basename $w) STAR rc=$?"
     $SRF/bin/rustar_ref --runMode genomeGenerate --runThreadN 1 --genomeDir rustar_idx --genomeFastaFiles genome.fa $(cat genomeGenerate.args) --outFileNamePrefix rustar_idx/gen_ > rustar_gen.log 2>&1; echo "$(basename $w) rustar rc=$?"
     for f in star_idx/*; do b=$(basename $f); case $b in gen_*|genomeParameters.txt|Log.out) continue;; esac; cmp -s $f rustar_idx/$b || echo "  $(basename $w) index file differs: $b"; done
     rm -rf star_idx/gen__STARtmp ) ; done
  ;;
seeds)
  python3 -I $CODE/tools/make_seeds.py $SRF/worlds $SRF/seeds
  for s in align solo fastq fasta gtf; do echo "seeds/$s: $(ls $SRF/seeds/$s | wc -l)"; done
  ;;
*) echo "unknown step $s"; exit 2;;
esac; done
ls -la $SRF/bin
