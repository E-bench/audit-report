#!/usr/bin/env bash
# usage: PRE=/path/to/pre PR756=/path/to/pr756 [MAIN=/path/to/main] ./run.sh   (the launchers of the reference builds)
cd "$(dirname "$0")"
for p in PRE PR756 MAIN; do
  [ -n "${!p}" ] || continue
  echo "== ${p,,}"; "${!p}" --dfz-script check.py 2>&1 | grep -v '^INFO\|^WARNING'
done
