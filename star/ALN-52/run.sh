#!/usr/bin/env bash
# Usage: STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
cd "$(dirname "$0")"
STAR=${STAR:-STAR}; RUSTAR=${RUSTAR:-rustar-aligner}
rm -rf out; mkdir -p out/star out/rustar
mkdir -p out/star/idx out/rustar/idx
$STAR --runMode genomeGenerate --runThreadN 1 --genomeFastaFiles genome.fa --genomeSAindexNbases 5 --genomeChrBinNbits 10 --sjdbGTFfile annotation.gtf --sjdbOverhang 49 --genomeDir out/star/idx --outFileNamePrefix out/star/idx_ > out/star/gen.log 2>&1; echo "star genomeGenerate exit=$?"
$RUSTAR --runMode genomeGenerate --runThreadN 1 --genomeFastaFiles genome.fa --genomeSAindexNbases 5 --genomeChrBinNbits 10 --sjdbGTFfile annotation.gtf --sjdbOverhang 49 --genomeDir out/rustar/idx --outFileNamePrefix out/rustar/idx_ > out/rustar/gen.log 2>&1; echo "rustar genomeGenerate exit=$?"
$STAR --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn reads_1.fq reads_2.fq --seedPerReadNmax 5 --seedSplitMin 2 --outSAMattributes NH HI AS nM NM MD jM jI XS MC --genomeDir out/star/idx --outFileNamePrefix out/star/ > out/star/run.log 2>&1; echo "star exit=$?"
$RUSTAR --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn reads_1.fq reads_2.fq --seedPerReadNmax 5 --seedSplitMin 2 --outSAMattributes NH HI AS nM NM MD jM jI XS MC --genomeDir out/rustar/idx --outFileNamePrefix out/rustar/ > out/rustar/run.log 2>&1; echo "rustar exit=$?"
for f in Aligned.out.sam SJ.out.tab ReadsPerGene.out.tab Chimeric.out.junction; do [ -e out/star/$f ] || [ -e out/rustar/$f ] || continue; echo "--- $f (STAR < > rustar)"; diff <(grep -v '^@' out/star/$f) <(grep -v '^@' out/rustar/$f) | head -40; done
