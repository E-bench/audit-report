#!/usr/bin/env bash
# Build recipe of MACS3 (every side: the same repository at different commits).
#
#   build.sh deps    <side> <checkout> <deps dir>                     a Python environment with MACS3's build tools
#   build.sh program <side> <checkout> <deps dir> <build dir> <out>   MACS3 in one flavour -> <out>
#
# MACS3 is Python with its work done in Cython extension modules (and C files vendored next to them). The pipeline
# runs one executable per side and flavour, so <out> is a small launcher that embeds CPython and has every extension
# module of the side linked into it statically, registered as a built-in module under its dotted name. Everything
# the pipeline does with an executable then works unchanged: the AFL++ runtime and one edge map for the whole
# program, one object for llvm-cov, the sanitizers' runtime in the executable.
#
# The extension modules are compiled by MACS3's own setup.py (build_ext), with the compiler of the flavour; only the
# step that links them into shared objects is skipped, and the objects are linked into the launcher instead. The
# pure Python modules (the commands, option checks, logging) are copied next to the launcher, minus the sources of
# the compiled modules: a module that failed to register must end in an ImportError, not run as plain Python.
#
# Fixed for all sides (target README): Python 3.12 of the machine, numpy 2.3 or later (side b builds with
# no older numpy: README.md, "How the programs are built"), Cython and setuptools at pinned versions,
# hash randomisation off (PYTHONHASHSEED=0), so that a run is reproducible.
#
# Launcher option: `--dfz-cpus <n>` as the first argument restricts the process to n of the CPUs it may use (the
# rewrite sizes its worker pools and inflate threads by the CPUs in its affinity mask). It is not passed to MACS3.
set -euo pipefail
CMD=$1; SIDE=$2; SRC=$(cd "$3" && pwd); DEPS=$4
J=${NPROC:-8}
mkdir -p "$DEPS"; DEPS=$(cd "$DEPS" && pwd)
PINS=("numpy==2.3.5" "Cython==3.1.4" "setuptools==80.9.0")
case $CMD in
deps)
  [ -x "$DEPS/venv/bin/python" ] || python3 -m venv "$DEPS/venv"
  "$DEPS/venv/bin/pip" install -q "${PINS[@]}"
  "$DEPS/venv/bin/python" -c "import numpy, Cython, setuptools, sys; print(sys.version.split()[0], 'numpy', numpy.__version__, 'Cython', Cython.__version__, 'setuptools', setuptools.__version__)"
  ;;
program)
  B=$5; OUT=$6; PY=$DEPS/venv/bin/python
  rm -rf "$B"; mkdir -p "$B/src" "$(dirname "$OUT")"; B=$(cd "$B" && pwd); OUT=$(cd "$(dirname "$OUT")" && pwd)/$(basename "$OUT")
  # the checkout without its history, tests and documents
  # (fermi-lite's SIMD headers are a git submodule)
  git -C "$SRC" submodule update --init --recursive -q
  for f in MACS3 bin setup.py pyproject.toml README.md; do cp -r "$SRC/$f" "$B/src/"; done
  find "$B/src" -name .git -prune -exec rm -rf {} +
  for p in ${DFZ_PATCHES:-}; do echo "applying $p"; patch -d "$B/src" -p1 < "$p"; done
  CC=${DFZ_CC:-gcc}
  # The flavour's flags go last on every compile, after setup.py's own (-O3 -g0): -g of the sanitizer builds must win
  # over -g0, or reports carry no source places.
  printf '#!/bin/sh\nexec %q "$@" %s\n' "$CC" "${DFZ_CFLAGS:-}" > "$B/cc"
  # linking the shared objects is skipped: the launcher links the objects itself
  printf '#!/bin/sh\nwhile [ $# -gt 0 ]; do [ "$1" = -o ] && { : > "$2"; exit 0; }; shift; done\n' > "$B/ld"
  chmod +x "$B/cc" "$B/ld"
  ( cd "$B/src" && CC="$B/cc" LDSHARED="$B/ld" CFLAGS= LDFLAGS= "$PY" setup.py -q build_ext --parallel "$J" --build-temp "$B/obj" --build-lib "$B/lib" ) > "$B/setup.log" 2>&1 \
    || { tail -40 "$B/setup.log"; exit 1; }
  mapfile -t OBJS < <(find "$B/obj" -name '*.o' | sort)
  [ ${#OBJS[@]} -gt 0 ] || { echo "no objects"; exit 1; }
  # one built-in module per object that defines PyInit_<name>; its dotted name is the object's path under the
  # build directory (MACS3/Signal/Prob.o -> MACS3.Signal.Prob)
  # vendored C files that carry a test program of their own: their main() is renamed (it is unused in a module)
  for o in "${OBJS[@]}"; do
    nm -g --defined-only "$o" 2>/dev/null | awk '$3=="main"' | grep -q . && objcopy --redefine-sym main=dfz_unused_main_$(basename "$o" .o) "$o"
  done
  MODS=()
  for o in "${OBJS[@]}"; do
    rel=${o#"$B/obj/"}; rel=${rel%.o}
    f=$(nm -g --defined-only "$o" 2>/dev/null | awk '$2=="T" && $3 ~ /^PyInit_/ {print $3}')
    [ -n "$f" ] && MODS+=("${rel//\//.} $f")
  done
  echo "${#OBJS[@]} objects, ${#MODS[@]} extension modules"
  # the pure Python part, under a directory named by its content: a campaign that runs a copy of the launcher keeps
  # finding the modules it was built with, whatever is rebuilt later
  mkdir -p "$B/py"; cp -r "$B/src/MACS3" "$B/src/bin" "$B/py/"
  find "$B/py" \( -name '*.c' -o -name '*.h' -o -name '*.pxd' -o -name '*.pyx' -o -name '__pycache__' \) -prune -exec rm -rf {} +
  for m in "${MODS[@]}"; do rm -f "$B/py/$(echo "${m%% *}" | tr . /).py"; done
  H=$( cd "$B/py" && find . -type f | sort | xargs sha256sum | sha256sum | cut -c1-16 )
  PYDIR=$(dirname "$OUT")/py/$H
  [ -d "$PYDIR" ] || { mkdir -p "$PYDIR.tmp.$$" && cp -r "$B/py/." "$PYDIR.tmp.$$/" && mv "$PYDIR.tmp.$$" "$PYDIR"; }
  # module search path: the pure Python part, then the environment's (standard library, numpy)
  mapfile -t SP < <("$PY" -I -c 'import sys; [print(p) for p in sys.path if p]')
  {
    echo '#define PY_SSIZE_T_CLEAN'
    echo '#include <Python.h>'
    for m in "${MODS[@]}"; do echo "extern PyObject *${m##* }(void);"; done
    echo 'static struct { const char *name; PyObject *(*init)(void); } MODS[] = {'
    for m in "${MODS[@]}"; do echo "  {\"${m%% *}\", ${m##* }},"; done
    echo '  {0, 0}};'
    echo 'static const char *PATHS[] = {'
    echo "  \"$PYDIR\","
    for p in "${SP[@]}"; do echo "  \"$p\","; done
    echo '  0};'
    echo "static const char *SCRIPT = \"$PYDIR/bin/macs3\";"
    echo "static const char *EXE = \"$PY\";"
    cat "$(dirname "$0")/launcher.c"
  } > "$B/launcher.c"
  INC=$("$PY" -c 'import sysconfig; print(sysconfig.get_paths()["include"])')
  LIBDIR=$("$PY" -c 'import sysconfig; print(sysconfig.get_config_var("LIBDIR"))')
  LIBPY=$("$PY" -c 'import sysconfig; v=sysconfig.get_config_var; print("python" + v("LDVERSION"))')
  "$CC" ${DFZ_CFLAGS:-} -O2 -I"$INC" -c "$B/launcher.c" -o "$B/launcher.o"
  "$CC" "$B/launcher.o" "${OBJS[@]}" -L"$LIBDIR" -Wl,-rpath,"$LIBDIR" -l"$LIBPY" -lz -lm -lpthread -ldl ${DFZ_LDFLAGS:-} -o "$OUT"
  LLVM_PROFILE_FILE=/dev/null ASAN_OPTIONS=detect_leaks=0 "$OUT" --version
  ;;
*) echo "unknown command $CMD" >&2; exit 2;;
esac
