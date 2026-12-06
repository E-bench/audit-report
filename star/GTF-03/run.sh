#!/usr/bin/env bash
# Usage: STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
cd "$(dirname "$0")"
STAR=${STAR:-STAR}; RUSTAR=${RUSTAR:-rustar-aligner}
rm -rf out; mkdir -p out/star out/rustar
mkdir -p out/star/idx out/rustar/idx
$STAR --runMode genomeGenerate --runThreadN 1 --genomeSAindexNbases 4 --genomeFastaFiles genome.fa --sjdbGTFfile raw.gtf --sjdbOverhang 49 --genomeDir out/star/idx --outFileNamePrefix out/star/ > out/star/run.log 2>&1; echo "star exit=$?"
$RUSTAR --runMode genomeGenerate --runThreadN 1 --genomeSAindexNbases 4 --genomeFastaFiles genome.fa --sjdbGTFfile raw.gtf --sjdbOverhang 49 --genomeDir out/rustar/idx --outFileNamePrefix out/rustar/ > out/rustar/run.log 2>&1; echo "rustar exit=$?"
for f in out/star/idx/*; do b=$(basename $f); cmp -s $f out/rustar/idx/$b || echo "differs: $b"; done
