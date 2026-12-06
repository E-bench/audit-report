#!/usr/bin/env bash
# Builds the concolic executor: SymQEMU (QEMU user-mode emulation + SymCC runtime with the QSYM backend + Z3).
# The build tree lives in a temporary directory and is removed at exit; the result is these files:
#   $SRF/concolic/bin/symqemu-x86_64   $SRF/concolic/lib/{libSymCCRtShared.so,libz3.so.4.13}
#   $SRF/concolic/src/symqemu-<commit>-srf.tar.gz (patched sources incl. symcc-rt and qsym)   $SRF/concolic/VERSIONS.txt
# plus $SRF/concolic/lib/srf_import_only.so (the importer's no-op AFL++ custom mutator, import_only_mutator.c).
# Environment:  STEPS="symqemu smoke mutator"   BUILD_DIR=<dir> (default /tmp/srfc_build_<job>)   KEEP=1 (keep BUILD_DIR)
source "$(dirname "$0")/../scripts/env.sh"
CC_DIR=$CODE/concolic; C=$SRF/concolic
SYMQEMU_URL=https://github.com/eurecom-s3/symqemu
SYMQEMU_SHA=${SYMQEMU_SHA:-6e37dd2c3bace02997f358a7fb5d2b23bf4a5b59}   # master of 2025-05-05, QEMU 9.1.1
# needs llvm-config of LLVM 19 on PATH (only llvm::APInt from libLLVMSupport.a is used, by the QSYM backend), ninja, python3
Z3_PIP=${Z3_PIP:-z3-solver==4.13.4.0}
STEPS=${STEPS:-symqemu smoke mutator}
B=${BUILD_DIR:-${TMPDIR:-/tmp}/srfc_build_$$}
[ -z "$KEEP" ] && trap 'rm -rf $B' EXIT
mkdir -p $B $C/bin $C/lib $C/src
set -x
echo "host=$(hostname -s) build_dir=$B steps=$STEPS"; gcc --version | head -1; llvm-config --version; python3 --version; ninja --version; cmake --version | head -1
for s in $STEPS; do case $s in
symqemu)
  cd $B || exit 1
  # Z3 (library + headers) from the z3-solver wheel
  [ -d $B/venv ] || { python3 -m venv $B/venv && $B/venv/bin/pip -q install "$Z3_PIP" || exit 1; }
  Z3=$(dirname $($B/venv/bin/python -c 'import z3; print(z3.__file__)')); ls $Z3/lib $Z3/include | head -20
  # sources at a pinned commit, plus the runtime submodule (symcc-rt -> qsym)
  if [ ! -d $B/symqemu ]; then
    mkdir $B/symqemu && cd $B/symqemu && git init -q && git remote add origin $SYMQEMU_URL \
      && git fetch -q --depth 1 origin $SYMQEMU_SHA && git checkout -q FETCH_HEAD \
      && git submodule update -q --init --recursive --depth 1 subprojects/symcc-rt || exit 1
    git rev-parse HEAD; git submodule status --recursive | grep -v "^-"
    python3 $CC_DIR/patches/apply_patches.py $B/symqemu || exit 1
  fi
  cd $B/symqemu && rm -rf build && mkdir build && cd build || exit 1
  export CPATH=$Z3/include${CPATH:+:$CPATH} LIBRARY_PATH=$Z3/lib${LIBRARY_PATH:+:$LIBRARY_PATH} LD_LIBRARY_PATH=$Z3/lib:$LD_LIBRARY_PATH
  export LLVM_DIR=$(llvm-config --cmakedir) LLVM_ROOT=$(llvm-config --prefix) Z3_DIR=$Z3/lib/cmake/z3
  CONFIGURE="--cc=gcc --cxx=g++ --target-list=x86_64-linux-user --audio-drv-list= --disable-sdl --disable-gtk --disable-vte --disable-opengl --disable-virglrenderer --disable-werror --disable-docs --disable-tools --disable-guest-agent --disable-capstone --symcc-rt-backend=qsym"
  ../configure --python=$(which python3) $CONFIGURE > $B/configure.log 2>&1
  rc=$?; tail -40 $B/configure.log; [ $rc = 0 ] || { tail -60 meson-logs/meson-log.txt; exit 1; }
  make -j$NPROC > $B/make.log 2>&1; rc=$?; tail -15 $B/make.log; [ $rc = 0 ] || { grep -n -m 20 -B2 -A12 "error" $B/make.log | cut -c1-400; exit 1; }
  BIN=$(ls $B/symqemu/build/symqemu-x86_64 $B/symqemu/build/qemu-x86_64 $B/symqemu/build/x86_64-linux-user/*qemu-x86_64 2>/dev/null | head -1)
  RT=$(find $B/symqemu/build \( -name 'libSymCCRt*.so*' -o -name 'libsymcc-rt.so*' \) -type f | head -1)
  echo "binary=$BIN runtime=$RT"; ldd $BIN | grep -E "symcc|z3|LLVM|glib|not found"
  Z3SO=$(objdump -p $Z3/lib/libz3.so | awk '/SONAME/{print $2}')   # the binary asks for the soname (libz3.so.4.13)
  rm -f $C/lib/libz3.so* && cp -f $BIN $C/bin/symqemu-x86_64 && cp -fL $Z3/lib/libz3.so $C/lib/${Z3SO:-libz3.so} && { [ -z "$RT" ] || cp -fL $RT $C/lib/; } || exit 1
  # patched sources as one tarball (no .git, no build tree, no firmware blobs)
  tar czf $C/src/symqemu-${SYMQEMU_SHA:0:10}-srf.tar.gz -C $B --exclude=symqemu/.git --exclude=symqemu/build --exclude='symqemu/roms' \
     --exclude='symqemu/pc-bios' --exclude='symqemu/tests' --exclude='.git' symqemu
  { echo "built $(date -Is) on $(hostname -s) "
    echo "symqemu  $SYMQEMU_URL $SYMQEMU_SHA (QEMU $(cat $B/symqemu/VERSION)) + patches/apply_patches.py"
    ( cd $B/symqemu && git submodule status --recursive | grep -v '^-' | sed 's/^/submodule /' )
    echo "llvm     $(llvm-config --version) (static libLLVMSupport)"
    echo "z3       $($B/venv/bin/python -c 'import z3; print(z3.get_version_string())') ($Z3_PIP)"
    echo "compiler $(gcc --version | head -1)"; echo "glib     $(pkg-config --modversion glib-2.0)"
    echo "configure $CONFIGURE"
  } > $C/VERSIONS.txt; cat $C/VERSIONS.txt
  ls -la $C/bin $C/lib $C/src
  ;;
smoke)
  # the README's example: cat -t inspects every input byte; alternative inputs must appear in the output directory
  O=$B/smoke; rm -rf $O; mkdir -p $O/out; printf 'test\n' > $O/in
  ( export LD_LIBRARY_PATH=$C/lib:$LD_LIBRARY_PATH SYMCC_OUTPUT_DIR=$O/out SYMCC_INPUT_FILE=$O/in
    $C/bin/symqemu-x86_64 /bin/cat -t $O/in > $O/stdout 2> $O/stderr; echo "smoke rc=$?" )
  head -5 $O/stderr; echo "smoke: $(ls $O/out | wc -l) generated inputs"; for f in $(ls $O/out | head -5); do od -c $O/out/$f | head -2; done
  ;;
mutator)
  gcc -O2 -Wall -shared -fPIC -o $C/lib/srf_import_only.so $CC_DIR/import_only_mutator.c; echo "mutator rc=$?"; ls -la $C/lib
  ;;
esac; done
