#!/usr/bin/env bash
# Usage: STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
cd "$(dirname "$0")"
STAR=${STAR:-STAR}; RUSTAR=${RUSTAR:-rustar-aligner}
rm -rf out; mkdir -p out/star out/rustar
mkdir -p out/star/idx out/rustar/idx
$STAR --runMode genomeGenerate --runThreadN 1 --genomeFastaFiles genome.fa --genomeSAindexNbases 6 --sjdbGTFfile annotation.gtf --sjdbOverhang 49 --genomeDir out/star/idx --outFileNamePrefix out/star/idx_ > out/star/gen.log 2>&1; echo "star genomeGenerate exit=$?"
$RUSTAR --runMode genomeGenerate --runThreadN 1 --genomeFastaFiles genome.fa --genomeSAindexNbases 6 --sjdbGTFfile annotation.gtf --sjdbOverhang 49 --genomeDir out/rustar/idx --outFileNamePrefix out/rustar/idx_ > out/rustar/gen.log 2>&1; echo "rustar genomeGenerate exit=$?"
$STAR --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn cdna.fq barcode.fq --soloType CB_UMI_Simple --soloCBwhitelist whitelist.txt --soloMultiMappers EM --soloFeatures Gene GeneFull --soloUMIdedup 1MM_CR --soloStrand Unstranded --soloCBmatchWLtype 1MM_multi_pseudocounts --soloCellFilter None --genomeDir out/star/idx --outFileNamePrefix out/star/ > out/star/run.log 2>&1; echo "star exit=$?"
$RUSTAR --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn cdna.fq barcode.fq --soloType CB_UMI_Simple --soloCBwhitelist whitelist.txt --soloMultiMappers EM --soloFeatures Gene GeneFull --soloUMIdedup 1MM_CR --soloStrand Unstranded --soloCBmatchWLtype 1MM_multi_pseudocounts --soloCellFilter None --genomeDir out/rustar/idx --outFileNamePrefix out/rustar/ > out/rustar/run.log 2>&1; echo "rustar exit=$?"
diff -r out/star/Solo.out out/rustar/Solo.out | head -60
