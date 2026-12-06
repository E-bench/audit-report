#!/usr/bin/env bash
# Run every bug's witness. Usage: STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run_all.sh [ID ...]
# Each <ID>/run.sh writes <ID>/out/; the combined console output goes to run_all.log.
cd "$(dirname "$0")"
export STAR=${STAR:-STAR} RUSTAR=${RUSTAR:-rustar-aligner}
ids=("$@"); [ ${#ids[@]} -eq 0 ] && ids=($(cut -f1 index.tsv | tail -n +2))
for i in "${ids[@]}"; do
  [ -x "$i/run.sh" ] || continue
  echo "################ $i"; "./$i/run.sh" 2>&1
done | tee run_all.log
