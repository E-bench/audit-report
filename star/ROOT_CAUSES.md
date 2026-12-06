# Root Causes Found by Differential Fuzzing: STAR 2.7.11b vs rustar-aligner 32fbbc1

Differential fuzzing isolated 107 distinct root causes between STAR `2.7.11b` and `rustar-aligner` `32fbbc1`. Fifty-four never appeared in the prior 119-witness formal verification baseline. Inside every `<ID>/` directory, standalone inputs, `run.sh`, and recorded `observed/` logs reproduce the discrepancy directly. Prototype source patches accompany 95 of those directories. To query structured metadata programmatically, load [`index.tsv`](index.tsv).

Across the tables below, **Known** cites any matching identifier from the prior 119-witness formal verification baseline. Whenever an entry shows `yes` under **Default**, the mismatch triggers without non-default mapping flags. Meanwhile, **At fault** notes which implementation carries the defect—even though `rustar` targets drop-in STAR parity regardless—and **Fix** lists whether a `rustar` patch, a STAR patch, or both ship in that directory.

## Alignment, index built with --genomeChrBinNbits below 16

| ID | Summary | Known | Default | At fault | Fix |
|---|---|---|---|---|---|
| [ALN-01](ALN-01/) | `none at mapping; index built with --genomeChrBinNbits 10; (world w3 index, --genomeChrBinNbits 10; seen under outSAMmultNmax 0, chimSegmentMin, outReadsUnmapped, alignWindowsPerReadNmax, outSAMmultNmax 2); <default> (10), outSAMunmapped (5), quantMode (6)`: winBinNbits not capped at the index genomeChrBinNbits: different alignments (alignment-level, not solo-specific), which change every Solo.out file | Y4-1 |  | rustar bug | rustar |

## Alignment, default parameters

| ID | Summary | Known | Default | At fault | Fix |
|---|---|---|---|---|---|
| [ALN-02](ALN-02/) | `(default parameters; seen under outSAMmultNmax 0); scoreGapNoncan`: Paired-end mate-2 subset dedup removes a pair whose mate 1 has another splice placement: STAR NH 2, rustar NH 1 |  | yes | rustar bug | rustar |
| [ALN-03](ALN-03/) | `<default>`: nM: STAR reports the mismatch count accumulated during stitching (2 stale mismatches after a junction shift); rustar recounts over the final blocks |  | yes | STAR bookkeeping defect; rustar differs | rustar |
| [ALN-04](ALN-04/) | Window full of anchor seeds: STAR drops the read whatever the next seed is, rustar only when the next seed is an anchor (cluster_seeds capacity branch) |  | yes | rustar bug | rustar |
| [ALN-05](ALN-05/) | Seeds with an equal read start are re-sorted by length before the stitch recursion (stitch.rs L3278); with an sjdb-split seed this changes the order of equal-score alignments (primary, HI) |  | yes | rustar bug | rustar |
| [ALN-06](ALN-06/) | Log.final.out mismatch rate is -nan% in STAR and 0.00% in rustar when no read maps uniquely (secondary cause; each cell is also in ALN-04) | Y10-2 | yes | STAR (prints 0/0) |  |
| [ALN-07](ALN-07/) | Junction/deletion position scan scores N bases differently from STAR (phase-1 stop at genome N, phase-2 skip at genome N; STAR compares raw codes, read N == genome N) | X1-6 | yes | rustar bug | rustar |
| [ALN-08](ALN-08/) | `outFilterMultimapScoreRange, alignEndsType`: Paired-end single-mate alignments: separate fallback (one locus, NH 1, score threshold only, pairs always preferred) instead of STAR's common pool with multMapSelect + mappedFilter | R1 | yes | rustar bug | rustar |
| [ALN-09](ALN-09/) | Half-mapped pair: unmapped mate's SAM record written although --outSAMunmapped is None |  | yes | rustar bug | rustar |
| [ALN-10](ALN-10/) | Read ends extended twice (stitch_recurse, then finalize_transcript with a larger Lprev): STAR's two same-locus alignments with different soft clip collapse into one (NH 1 instead of 2) |  | yes | rustar bug | rustar |

## Alignment, parameter-specific

| ID | Summary | Known | Default | At fault | Fix |
|---|---|---|---|---|---|
| [ALN-11](ALN-11/) | `alignEndsType`: Forced end extension only in finalize_transcript: candidates are scored, gated and ordered with Local scores, inner mate ends stay soft-clipped, and the AS of a pair is the Local score | R2 R3 |  | rustar bug | rustar |
| [ALN-12](ALN-12/) | `alignEndsType`: Forced extension at a chromosome end: STAR tests the genome before the mate spacer and kills the alignment; rustar tests the spacer first and keeps it | H1 |  | STAR defect (rustar plausible) | rustar |
| [ALN-13](ALN-13/) | `alignEndsType (any setting that leaves only score-0 transcripts); alignEndsType`: Best transcript score 0: STAR keeps trInit as trBest and sets nW=0 (unmapped: other, AS 0, nM 0); rustar reports too short with the mismatches of the score-0 transcript (variant b of Y9-4) | Y9-4 |  | rustar bug | rustar |
| [ALN-14](ALN-14/) | `alignIntronMax, alignIntronMin`: Intron length limits applied to annotated junctions; STAR exempts sjdb-seed junctions from both limits and looks short gaps up in the annotation | F2 |  | rustar bug | rustar, STAR |
| [ALN-15](ALN-15/) | `alignIntronMin`: Log.final.out deletion statistics: STAR counts an annotated junction shorter than --alignIntronMin (general stitching path) as a deletion although the CIGAR has N (visible once ALN-14 is fixed) |  |  | STAR defect (statistics only) | STAR |
| [ALN-16](ALN-16/) | `alignMatesGapMax`: Proper-pair flag 0x2 derived from the span of the pair (max end - min start) instead of never from the distance | F1 |  | rustar bug | rustar |
| [ALN-17](ALN-17/) | `alignWindowsPerReadNmax`: STAR parks the window that reaches the limit in slot N-1 without initializing its counters: SIGSEGV, BUG exit, or N-1 usable windows; rustar stitches the first N windows |  |  | STAR defect | rustar, STAR |
| [ALN-18](ALN-18/) | `chimSegmentMin + clip3pNbases / clip5pNbases / clip3pAdapterSeq`: Chimeric.out.junction CIGAR columns: STAR counts soft clips against the read length before clipping (unsigned, wraps for pairs); rustar against the clipped length | Y7-6 |  | rustar differs (STAR's output questionable) | rustar |
| [ALN-19](ALN-19/) | `chimSegmentMin + outSAMreadID`: --outSAMreadID Number: Chimeric.out.junction has the read number in STAR and the read name in rustar |  |  | rustar bug | rustar |
| [ALN-20](ALN-20/) | `chimSegmentMin + peOverlapNbasesMin`: STAR refuses --peOverlapNbasesMin with the old chimeric detection and Junctions output (exit 102); rustar runs |  |  | rustar (missing check) | rustar |
| [ALN-21](ALN-21/) | `clip3pAdapterMMp, clip3pAfterAdapterNbases, clip5pAfterAdapterNbases`: One value per mate rejected by the command line (options declared single-valued) | F12 |  | rustar (CLI incompatibility) | rustar |
| [ALN-22](ALN-22/) | `clip3pAdapterSeq`: polyA is a keyword in STAR (adapter of 650 A) and a literal 5-base adapter in rustar: nothing is clipped | Y8-1 |  | rustar bug | rustar |
| [ALN-23](ALN-23/) | `clip3pNbases, clip5pNbases`: A pair with one mate clipped to length 0 is not aligned (unmapped: other, AS 0); STAR aligns the remaining mate |  |  | rustar bug | rustar |
| [ALN-24](ALN-24/) | `outFilterMatchNmin`: Read (pair: both mates + 1) shorter than --outFilterMatchNmin: STAR does not stitch it (unmapped: other, AS 0, nM 0, uT 0); rustar aligns it and reports too short (variant a of Y9-4) | Y9-4 |  | rustar bug | rustar |
| [ALN-25](ALN-25/) | `outFilterMultimapNmax`: With the limit 0 a read with one locus is counted as uniquely mapped in Log.final.out instead of too many loci (match arm order in record_alignment) |  |  | rustar bug | rustar |
| [ALN-26](ALN-26/) | `outFilterMultimapScoreRange`: The final score of a pair is not clamped at 0: negative AS, and one locus fewer for ranges 138-156 on the cell |  |  | rustar bug | rustar |
| [ALN-27](ALN-27/) | `outFilterType + outQSconversionAdd`: STAR applies --outQSconversionAdd twice to reads held by BySJout (converted at load, written to the temporary file, converted again in stage 2) |  |  | STAR defect | STAR |
| [ALN-28](ALN-28/) | `outFilterType + outSJtype`: STAR refuses --outFilterType BySJout with --outSJtype None (exit 102); rustar runs |  |  | rustar (missing check) | rustar |
| [ALN-29](ALN-29/) | `outReadsUnmapped`: Unmapped.out.mate* header lacks the " <mate>:N: " suffix and the mate status | Y5-7 |  | rustar (format) | rustar |
| [ALN-30](ALN-30/) | `outSAMattributes`: STAR reads a preset in the first word only and keeps repeated tags; rustar merges all words, so "Standard XS" adds XS and switches on the intronMotif strand filter (alignments change) | Y15-1 |  | preset: rustar differs (defensible); repeat: STAR writes invalid SAM | rustar |
| [ALN-31](ALN-31/) | `outSAMattrIHstart`: HI computed in 32-bit signed arithmetic wraps from 2^31 | Y15-9 |  | rustar bug | rustar |
| [ALN-32](ALN-32/) | `outSAMflagOR + outSAMprimaryFlag`: AllBestScore clears 0x100 after --outSAMflagOR has set it; STAR applies AND/OR last | Y5-3 |  | rustar bug | rustar |
| [ALN-33](ALN-33/) | `outSAMmode NoQS + outSAMunmapped Within`: QUAL of unmapped SAM records: kept by STAR, * in rustar | F9 |  | STAR inconsistent (SAM vs BAM); rustar differs | rustar |
| [ALN-34](ALN-34/) | `outSAMmultNmax`: NH is the number of records written instead of the number of loci | F5 |  | rustar bug | rustar |
| [ALN-35](ALN-35/) | `outSAMmultNmax, outSAMunmapped`: Single-mate alignments of a pair are not written by STAR's writeSAM rules: --outSAMmultNmax is ignored (records written with value 0, all loci with value 1), the unmapped mate's record comes before the mapped one when mate 2 is mapped, and KeepPairs is treated as Within. In 32fbbc1 already; unmasked by ALN-01 / ALN-08 / ALN-11 |  |  | rustar bug | rustar |
| [ALN-36](ALN-36/) | `outSAMtlen`: outSAMtlen 2 with equal mate starts: + goes to the forward mate in STAR, to mate 1 in rustar | F6 |  | rustar bug (tie-break) | rustar |
| [ALN-37](ALN-37/) | `outSAMtlen + peOverlapNbasesMin`: --outSAMtlen 2 with SAM output: STAR's SAM writer ignores the option (mode 1 values), rustar writes mode 2; differs for protruding mates | F6 |  | STAR inconsistent (SAM vs BAM); rustar follows the documentation | rustar |
| [ALN-38](ALN-38/) | `peOverlapNbasesMin`: peOverlap: rustar applies single-end multimapper selection to the merged read before converting to pairs (order/HI, unmapped category) | Y14-3 |  | rustar bug | rustar |
| [ALN-39](ALN-39/) | `peOverlapNbasesMin`: peOverlap: score of the rebuilt pair (length term from first exon start to last exon end; per-mate clamp at 0 in rustar) |  |  | rustar bug (STAR length term looks unintended) | rustar |
| [ALN-40](ALN-40/) | `peOverlapNbasesMin`: Proper-pair flag 0x2 for protruding mates: cleared by STAR SAM writer, set by rustar | F7 |  | STAR inconsistent (SAM vs BAM); rustar follows BAM | rustar |
| [ALN-41](ALN-41/) | `peOverlapNbasesMin`: peOverlap: Log.final.out indel statistics copied from the merged single-end alignment in STAR | Y14-2 |  | STAR defect |  |
| [ALN-42](ALN-42/) | `peOverlapNbasesMin`: TLEN -0: STAR SAM writer prints sign and magnitude separately |  |  | STAR cosmetic defect |  |
| [ALN-43](ALN-43/) | `peOverlapNbasesMin`: peOverlap: a merged-read alignment inside one mate only is a single-mate alignment in STAR; rustar cannot convert it |  |  | rustar (missing case) |  |
| [ALN-44](ALN-44/) | `peOverlapNbasesMin (+ clip3pNbases)`: peOverlap: after a merge trBest is the best converted transcript also at an equal score; rustar keeps the pair-pass trBest (nM of the unmapped records). Same code as ALN-38 / ALN-39, whose patch compares with > |  |  | rustar bug | rustar |
| [ALN-45](ALN-45/) | `quantMode`: GeneCounts: single-mate alignment of a pair counted by STAR, N_unmapped in rustar | Y7-2 |  | rustar bug | rustar |
| [ALN-46](ALN-46/) | `readQualityScoreBase`: readQualityScoreBase 64: rustar shifts qualities by -31, STAR writes them unchanged | Y15-2 |  | deliberate in rustar, undocumented | rustar |
| [ALN-47](ALN-47/) | `scoreDelBase (any gap score != 0)`: Mate-stitch extension: rustar passes score + nMM as STAR's nMatch (Lprev of extendAlign); gap scores make it wrong and move the mismatch gate (AS of trBest differs by 1) |  |  | rustar bug | rustar |
| [ALN-48](ALN-48/) | `scoreGap`: scoreGap is added by STAR to every unannotated junction after the scan; rustar uses it as the GT/AG motif score inside the scan | F3 |  | rustar bug | rustar |
| [ALN-49](ALN-49/) | `scoreGapNoncan`: Non-canonical junction flushed left: rustar re-detects the motif (stitching and SJ.out.tab); STAR keeps non-canonical | Y2-1 |  | rustar bug | rustar |
| [ALN-50](ALN-50/) | `seedMapMin`: seedMapMin: rustar drops stored seeds shorter than the value | Y9-3 |  | rustar bug | rustar |
| [ALN-51](ALN-51/) | `seedPerReadNmax`: seedPerReadNmax: STAR counts the seeds of both mates together and aborts; rustar checks each mate | Y9-2 |  | rustar bug | rustar |
| [ALN-52](ALN-52/) | `seedPerReadNmax (+ outSAMattributes)`: STAR storeAligns writes PC[seedPerReadNmax] before testing the limit: heap overflow, SIGABRT / SIGSEGV instead of the error exit |  |  | STAR defect | STAR |
| [ALN-53](ALN-53/) | `seedPerWindowNmax + seedSearchLmax / seedSearchStartLmax`: Window with hundreds of seeds: STAR's include/exclude recursion is unbounded (36 s to 10 min per case, c192166 not finished after 40 min); rustar keeps the 200 longest seeds and stops after 10 million steps without notice (c192211: read lost; three cases identical once STAR finishes) |  |  | both (STAR run time; rustar silent limits) |  |
| [ALN-54](ALN-54/) | `seedSearchLmax`: seedSearchLmax: STAR adds a capped extra search per start (backward one can span a read N over a genome N); rustar truncates the found seeds | F4 |  | rustar bug | rustar |
| [ALN-55](ALN-55/) | `seedSearchLmax + seedSplitMin`: STAR's additional backward search of --seedSearchLmax is bounded by the read start: for a short piece after an N or the mate spacer the SAindex prefix is computed over that base and SAi is read out of bounds (SIGSEGV) |  |  | STAR defect | STAR |
| [ALN-56](ALN-56/) | `seedSearchStartLmaxOverLread, seedSplitMin`: STAR SIGFPE: Nstart divides by the effective seedSearchStartLmax, which is 0 |  |  | STAR defect | STAR |
| [ALN-57](ALN-57/) | `twopassMode`: twopassMode: novel junction closer than sjdbOverhang to the genome start: rustar aborts (donor underflows), STAR pads the flank | X1-2 |  | rustar bug | rustar |
| [ALN-58](ALN-58/) | `twopassMode + outSJtype`: --twopassMode Basic with --outSJtype None: STAR dereferences the unallocated chunkOutSJ in outputSJ after the first pass (SIGSEGV) |  |  | STAR defect | STAR |
| [ALN-59](ALN-59/) | `winBinNbits, alignMatesGapMax (through the window bin size)`: Identical alignments found in several windows are removed by a read-level dedup; STAR keeps one per window (NH, MAPQ, multimapper status) |  |  | rustar differs (STAR output is redundant but well defined) | rustar |

## STARsolo

| ID | Summary | Known | Default | At fault | Fix |
|---|---|---|---|---|---|
| [SOLO-01](SOLO-01/) | `default (--soloCellFilter not None)`: STARsolo Summary.csv: STAR prints uninitialized filteredCells counters when no cell barcode is detected (STAR defect, solo-specific) |  |  | STAR defect | STAR |
| [SOLO-02](SOLO-02/) | `--soloUMIlen 11 (odd), --soloUMIdedup 1MM_All`: STAR half-swap 1MM test misses 1-mismatch UMI pairs (and merges some 2-mismatch pairs) for an odd UMI length; rustar uses an exact Hamming test | Y6-2 |  | STAR defect | rustar |
| [SOLO-03](SOLO-03/) | `--soloMultiMappers + --soloUMIfiltering MultiGeneUMI`: STAR skips a multi-gene UMI that also occurs on a unique-gene read of the cell; rustar distributes it | Y13-6 |  | rustar differs (missing port) | rustar |
| [SOLO-04](SOLO-04/) | `--soloFeatures SJ + --soloUMIfiltering MultiGeneUMI`: STAR applies the multi-gene UMI filter to junctions (a read crossing two junctions loses both counts); rustar never filters the SJ matrix |  |  | rustar differs (option ignored for SJ); STAR behavior questionable | rustar |
| [SOLO-05](SOLO-05/) | `--soloFeatures SJ`: STAR binarySearch2 returns -2 for an unlisted junction whose donor is the last start in SJ.out.tab: counted under matrix row 4294967295; rustar drops it |  |  | STAR defect | STAR |
| [SOLO-06](SOLO-06/) | `--soloFeatures SJ (no Gene/GeneFull)`: rustar also writes a Gene/ output tree (internal fallback feature) |  |  | rustar bug | rustar |
| [SOLO-07](SOLO-07/) | `--soloFeatures GeneFull_Ex50pAS`: GeneFull_Ex50pAS and GeneFull_ExonOverIntron not implemented in rustar (exit 2) |  |  | rustar (missing feature) |  |
| [SOLO-08](SOLO-08/) | `--soloCBlen 15 with a 16-nt whitelist`: whitelist barcode length is not checked against --soloCBlen: STAR exits, rustar runs |  |  | rustar (missing check) | rustar |
| [SOLO-09](SOLO-09/) | `--soloMultiMappers (any method)`: One UMI on several multi-gene reads: STAR counts it for the genes common to all reads (possibly none), rustar for the union of their genes | Y13-1 |  | rustar differs from STAR | rustar |
| [SOLO-10](SOLO-10/) | `--soloMultiMappers PropUnique or EM`: UniqueAndMult matrices: STAR writes an entry for every gene of a multi-gene UMI, also with value 0; rustar drops values below 1e-9 | Y13-2 |  | rustar differs from STAR | rustar |
| [SOLO-11](SOLO-11/) | `--soloMultiMappers EM`: EM: STAR starts from unique + uniform counts, zeroes shares below 0.01 each round and stops at a change below 0.01; rustar starts from the unique counts and iterates to 1e-6 | Y13-3 |  | rustar differs from STAR | rustar |
| [SOLO-12](SOLO-12/) | `--soloMultiMappers with a 1MM_multi barcode match type (default)`: A multi-gene read whose barcode is one mismatch from several whitelist entries is resolved by the posterior in STAR and dropped by rustar (matrix entries, yesWLmatch, noTooManyWLmatches) |  |  | rustar (missing case) | rustar |
| [SOLO-13](SOLO-13/) | `--soloUMIdedup NoDedup --soloUMIfiltering MultiGeneUMI`: NoDedup: STAR counts all reads of a gene, the MultiGeneUMI filter has no effect on the count; rustar filters first (Gene, GeneFull and, with SOLO-04, SJ) | Y13-4 |  | rustar differs from STAR (STAR inconsistent) | rustar |
| [SOLO-14](SOLO-14/) | `--soloFeatures Gene Velocyto with --soloUMIfiltering MultiGeneUMI or MultiGeneUMI_CR`: readInfo: STAR sets the UMI of a read removed by the UMI filter to undefined and corrects UMIs among the kept ones; rustar keeps the raw UMI. Velocyto takes cell and UMI from readInfo, so its molecules differ | Y13-5 |  | rustar differs from STAR | rustar |
| [SOLO-15](SOLO-15/) | `--soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR with --soloMultiMappers`: MultiGeneUMI_CR: STAR skips a multi-gene UMI that is a corrected UMI of the cell unique-gene reads; the existing SOLO-03 patch covers MultiGeneUMI and MultiGeneUMI_All only | Y13-6 |  | rustar differs from STAR | rustar |
| [SOLO-16](SOLO-16/) | `--soloMultiMappers Rescue or EM (found in two constructed stress cases only)`: Last printed digit of a UniqueAndMult value: the same sums are done in another order (and x/norm instead of x*(1/norm)); for a UMI with 3 or more genes STAR sums in the iteration order of a std::unordered_map |  |  | neither (rounding); STAR output depends on the C++ library | rustar |

## Input file: gtf

| ID | Summary | Known | Default | At fault | Fix |
|---|---|---|---|---|---|
| [GTF-01](GTF-01/) | Exon line with fewer than 9 TAB-separated columns: STAR keeps it, rustar skips it | Y12-7 | yes | rustar drops lines that STAR uses (difference in strictness; STAR's leniency includes undefined behavior, GTF-16) | rustar |
| [GTF-02](GTF-02/) | Empty TAB column in an exon line: STAR's whitespace tokenizer shifts every following column |  | yes | STAR (silently shifts the columns of a line with an empty field; such a line is malformed GTF, which asks for '.'); rustar reads the columns as written | rustar |
| [GTF-03](GTF-03/) | Attribute syntax: STAR replaces ; = TAB and " by spaces and searches ' tag value'; rustar splits at ';' and at the first space |  | yes | rustar's attribute parser is narrower than STAR's (same mechanism as Y3-6, other triggers) | rustar |
| [GTF-04](GTF-04/) | Exon line without transcript_id: rustar exits, STAR generates a transcript name | Y3-5 | yes | rustar (exits where STAR continues) | rustar |
| [GTF-05](GTF-05/) | Exon line without gene_id: STAR writes MissingGeneID, rustar an empty gene | Y12-6 | yes | rustar | rustar |
| [GTF-06](GTF-06/) | Strand column that is neither '+' nor '-': STAR stores strand 0, rustar strand 1 | Y3-1 | yes | rustar | rustar |
| [GTF-07](GTF-07/) | The gene belongs to the exon line in STAR and to the transcript (its first exon line) in rustar |  | yes | difference in data model (rustar) | rustar |
| [GTF-08](GTF-08/) | Exon whose end is smaller than its start: STAR keeps it, rustar removes the transcript from the tables but still uses the exon for junctions |  | yes | both: STAR keeps an impossible exon (wrapped 64-bit values in the tables); rustar treats tables and junctions inconsistently | rustar |
| [GTF-09](GTF-09/) | Transcript whose exon lines have different strands: STAR keeps it with the strand of its first line, rustar drops it from the tables | Y3-3 | yes | rustar | rustar |
| [GTF-10](GTF-10/) | Exon that STAR drops (end past the chromosome end, chromosome not in the FASTA) is kept by rustar and yields a junction | Y3-2 Y3-4 | yes | rustar | rustar |
| [GTF-11](GTF-11/) | Two exons of one transcript with the same start: exonInfo.tab lists them by end in STAR and in file order in rustar |  | yes | rustar (order of equal keys); harmless for well-formed files | rustar |
| [GTF-12](GTF-12/) | GTF that yields no junction: STAR still writes sjdbInfo.txt and sjdbList.out.tab, rustar writes neither (and records sjdbOverhang 0) |  | yes | rustar | rustar |
| [GTF-13](GTF-13/) | Byte that is not valid UTF-8 anywhere in the GTF: rustar exits, STAR reads bytes |  | yes | rustar stricter than STAR (aborts) | rustar |
| [GTF-14](GTF-14/) | GTF without any exon line: STAR exits with 'no exon lines in the GTF file', rustar builds the index |  | yes | rustar (silently builds an index without annotation) | rustar |
| [GTF-15](GTF-15/) | Exon start outside its chromosome (end inside): junction outside the genome. STAR reads out of bounds (sig11); rustar panics at src/junction/sjdb_insert.rs:234 |  | yes | both: STAR out-of-bounds reads (SIGSEGV or a silently wrong index), rustar panic | rustar |
| [GTF-16](GTF-16/) | Exon line that ends before the start, end or strand column: STAR uses uninitialized variables, in practice the values of the previous exon line |  | yes | STAR defect (undefined behavior: uninitialized variables) | rustar |

## Input file: fastq

| ID | Summary | Known | Default | At fault | Fix |
|---|---|---|---|---|---|
| [FASTQ-01](FASTQ-01/) | Last byte of a FASTQ sequence or quality line below 33 (control byte, space) or >= 0x80: STAR drops it, rustar keeps it as a base |  | yes | difference; STAR's stripping is deliberate ('remove control char at the end'), rustar lacks it (rustar patch available) | rustar |
| [FASTQ-02](FASTQ-02/) | FASTQ whose last line has no newline: STAR overwrites the last quality character |  | yes | STAR defect (rejects a valid file, accepts an invalid one) | STAR |
| [FASTQ-03](FASTQ-03/) | rustar never compares the lengths of sequence and quality: panic at src/io/fastq.rs:472, late SAM-writer error, or no error |  | yes | rustar bug (panic; late or missing error) | rustar |
| [FASTQ-04](FASTQ-04/) | Read name that is not valid UTF-8 (or not a legal SAM QNAME): rustar exits, STAR copies the bytes |  | yes | rustar stricter than STAR (one read name aborts the whole run) |  |
| [FASTQ-05](FASTQ-05/) | Quality bytes outside '!'..'~': STAR copies them, rustar writes '!' for bytes below 33 and exits on bytes above 126 |  | yes | difference in strictness; STAR writes malformed SAM for such input |  |
| [FASTQ-06](FASTQ-06/) | SAM SEQ: STAR prints the read bytes as given, rustar prints A/C/G/T/N | Y5-4 | yes | rustar (documented difference) |  |
| [FASTQ-07](FASTQ-07/) | Third line of a FASTQ record that does not start with '+': STAR ignores the line, rustar exits |  | yes | rustar stricter than STAR (defensible) |  |
| [FASTQ-08](FASTQ-08/) | Reads in FASTA format: STAR maps them, rustar exits | Y12-11 | yes | rustar (missing feature) |  |
| [FASTQ-09](FASTQ-09/) | Empty line in a FASTQ record disappears from STAR's chunk buffer: empty sequence -> STAR exits; empty quality line -> STAR uses the next header as quality | Y12-14 | yes | STAR defect (reads before the line buffer); rustar accepts empty reads | STAR |
| [FASTQ-10](FASTQ-10/) | FASTQ header line that ends with a space or TAB: STAR reads the following line as second header field |  | yes | STAR defect (rejects a valid FASTQ) |  |

## Input file: fasta

| ID | Summary | Known | Default | At fault | Fix |
|---|---|---|---|---|---|
| [FASTA-01](FASTA-01/) | Byte skipped inside a FASTA sequence line: STAR writes the rest of the line one slot too far | Y12-1 | yes | STAR defect (silently wrong Genome) | STAR |
| [FASTA-02](FASTA-02/) | Byte >= 0x80 in a FASTA sequence line: STAR skips it, rustar stores an N | Y12-1 | yes | difference in strictness (STAR's skip is a side effect of signed char); rustar patch available | rustar |
| [FASTA-03](FASTA-03/) | FASTA accepted by STAR and rejected by rustar: header without a name, record without sequence, byte that is not UTF-8 | Y12-2 | yes | rustar stricter than STAR (defensible, but it aborts where STAR builds an index) | rustar |
| [FASTA-04](FASTA-04/) | FASTA whose first byte is not '>' (leading blank line): STAR exits, rustar builds the index | Y12-3 | yes | rustar more permissive (defensible) | rustar |
| [FASTA-05](FASTA-05/) | Genome without any A/C/G/T base: STAR aborts with std::bad_alloc (SIGABRT) |  | yes | STAR defect (crash); rustar's behavior is defensible | STAR |
| [FASTA-06](FASTA-06/) | STAR's SAindex builder assumes that the first suffix has genomeSAindexNbases valid bases: 'BUG: next index is smaller than previous' or a stray N flag |  | yes | STAR defect (false internal error; stray flag in SAindex) | STAR |
