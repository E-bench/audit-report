# Common environment of every script (source it).
#   FZ    star-rustar/fuzzing        CODE  star-rustar/fuzzing/code        SRF  work directory: sources, builds, binaries, runs
# Default work directory: $FZ/work (git-ignored). Override with SRF=/path before sourcing.
CODE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); FZ=$(cd "$CODE/.." && pwd)
export CODE FZ SRF=${SRF:-$FZ/work}
export AFL_ROOT=${AFL_ROOT:-$SRF/src/AFLplusplus}
export NPROC=${NPROC:-$(nproc)}
export PATH=$SRF/bin:$PATH
mkdir -p $SRF/bin $SRF/logs $SRF/runs $SRF/src $SRF/build
# no core dumps: crashing children (fuzzed STAR / rustar, also under QEMU) would fill the disk
ulimit -c 0
