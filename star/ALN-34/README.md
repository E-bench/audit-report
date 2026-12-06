# ALN-34 — Truncated Multimapper Output Overwrites NH Tag with Written Record Count

When `--outSAMmultNmax K` caps the number of SAM alignments emitted for a read mapping to more than `K` genomic loci, STAR 2.7.11b still sets `NH:i:` to the total locus count, whereas `rustar-aligner` (`32fbbc1`) sets `NH:i:` to `K` (the count of written records). Matching known bug `F5` in the 119-witness formal baseline, this defect resides in `rustar`.

Real-data severity is high wherever `--outSAMmultNmax 1` is enabled to emit a single alignment per read: although `MAPQ` still reflects multimapping, downstream counters and filters that identify multimappers via `NH` (`featureCounts`, `htseq-count`, and scripts filtering on `NH:i:1`) misclassify every truncated multimapper as uniquely mapped. Tested standalone on `32fbbc1` across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) restores the true locus count.

## Locus Count vs. Emitted Count

Three reproducer cells (`cells.txt`, from `../results/analysed_reproducers.tsv`) pass `--outSAMmultNmax 1` (`c341450`) or `2` (`c324802`, `c158472`) on multimapping inputs:

| Cell ID | Mode | STAR Output | rustar Output |
|---|---|---|---|
| `c341450` | Single-end (`K = 1`) | 1 record, `NH:i:2`, `MAPQ 3` | 1 record, `NH:i:1`, `MAPQ 3` |
| `c158472` | Paired-end (`K = 2`) | 2 pairs, `NH:i:3` | 2 pairs, `NH:i:2` |
| `c324802` | Single-end, index `w3` (`K = 2`) | 2 records, `NH:i:5`, `MAPQ 0` | 2 records, `NH:i:2`, `MAPQ 1` |

On `c324802`, the `MAPQ` shift (`0` vs `1`) stems from `ALN-01` because unpatched `rustar` finds 3–4 of the 5 loci on index `w3`. Once `ALN-01` is fixed, only `NH` differs.

In STAR (`source/ReadAlign_outputAlignments.cpp` L168-177), the output loop writes `nTrOutWrite=min(P.outSAMmultNmax,nTrOutSAM)` transcripts while passing full `nTrOutSAM` into `source/ReadAlign_outputTranscriptSAM.cpp` L281 (`NH:i:` << `nTrOut`). Conversely, `src/io/sam.rs` L187-191, L336-340, and L437-441 in `rustar` compute `max_output = min(outSAMmultNmax, n_alignments)` and pass `max_output` as `NH` at L216, L366, L485, and L516 (`"NH = number of reported alignments"`).

## Truncation Sweeps & Fix

Varying `K` in `evidence/variants.log` (section ALN-34) confirms the exact formula. On `c341450`, `K = 1` gives `NH` `2` vs `1`, whereas `K = 2` and `K = -1` agree. Across `c324802` (with `ALN-01` patched), `K = 1, 2, 3` produce `NH` `5` in STAR vs `1, 2, 3` in `rustar`, while `K = 5` and `K = -1` show zero difference. Passing `n_alignments` instead of `max_output` in [`fix.diff`](fix.diff) (build `f5`) makes all three cells agree with STAR apart from `-nan%` (`Y10-2`). Zero other cells change.

## Witness Execution & Artifacts

Execute [`run.sh`](run.sh) with paths to both executables:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` receive the outputs.

| STAR Binary | rustar Binary | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: 4 records per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALLRS` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |

Reference builds carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust fixes, and `STAR_fix2` applies all 13 STAR fixes. Excluded diff fields—timings, `@PG`/`@CO`, mate record order, `Log.final.out` `-nan%`, and dual-failure outputs—follow [`../METHODS.md`](../METHODS.md).

Captured diff in `observed/run.log` (witness `c158472`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,4c1,4
< r0	99	KI270728.1	3729	1	28M8S	=	3729	28	CACGGGCGCTTATGCGGGGGCGTGATCTTTATTCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:3	HI:i:1	AS:i:55	nM:i:0
< r0	147	KI270728.1	3729	1	28M8S	=	3729	-28	CACGGGCGCTTATGCGGGGGCGTGATCTTTATTCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:3	HI:i:1	AS:i:55	nM:i:0
< r0	355	KI270728.1	3729	1	28M32N8M	=	3729	68	CACGGGCGCTTATGCGGGGGCGTGATCTTTATTCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:3	HI:i:2	AS:i:54	nM:i:0
< r0	403	KI270728.1	3729	1	28M32N8M	=	3729	-68	CACGGGCGCTTATGCGGGGGCGTGATCTTTATTCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:3	HI:i:2	AS:i:54	nM:i:0
---
> r0	99	KI270728.1	3729	1	28M8S	=	3729	28	CACGGGCGCTTATGCGGGGGCGTGATCTTTATTCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:1	AS:i:55	nM:i:0
> r0	147	KI270728.1	3729	1	28M8S	=	3729	-28	CACGGGCGCTTATGCGGGGGCGTGATCTTTATTCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:1	AS:i:55	nM:i:0
> r0	355	KI270728.1	3729	1	28M32N8M	=	3729	68	CACGGGCGCTTATGCGGGGGCGTGATCTTTATTCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:2	AS:i:54	nM:i:0
> r0	403	KI270728.1	3729	1	28M32N8M	=	3729	-68	CACGGGCGCTTATGCGGGGGCGTGATCTTTATTCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:2	AS:i:54	nM:i:0
--- SJ.out.tab (STAR < > rustar)
```

| Path | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF annotation and genome FASTA |
| `reads_1.fq`, `reads_2.fq` | Paired-end FASTQ mates |
| `run.sh` | Builds indices, runs mapping, and prints exit codes plus diffs |
| `observed/` | Unmodified `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | `NH` total-locus patch (`patch -p1` on `rustar` `32fbbc1`) |
| `case.bin`, `meta.json` | Binary fuzz input and structured metadata for `c158472` |
| `evidence/` | Parameter-sweep log (`evidence/variants.log`) |
