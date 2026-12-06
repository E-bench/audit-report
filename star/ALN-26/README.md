# ALN-26 — Unclamped Paired-End Scores Yield Negative AS Tags and Drop Candidate Loci

After subtracting the genomic-length penalty from a paired-end alignment's raw score, STAR 2.7.11b clamps the final score at `0`, whereas `rustar-aligner` (`32fbbc1`) leaves negative values unclamped. Outside the 119-witness formal baseline, this newly identified bug in `rustar` emits negative `AS` tags (`AS:i:-19` instead of `AS:i:0`) and drops a valid secondary locus whenever `--outFilterMultimapScoreRange` falls between `138` and `156` on cell `c156125`.

Notice that baseline entry `Y9-4` `(b)` addresses a separate consequence of the same floor (STAR treating a best score of `0` as no window). Real-world exposure is low because `--outFilterMultimapScoreRange` defaults to `1`, though negative `AS` tags can break downstream parsers that expect `AS >= 0` in STAR output. Standalone evaluation of [`fix.diff`](fix.diff) on `32fbbc1` across all 107 witnesses ([`../dedup/`](../dedup/)) eliminates the divergence.

## Witness Run & Build Parity

Execute [`run.sh`](run.sh) to index `genome.fa` and map paired-end reads with both aligners:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution completes in seconds and populates `out/star/` and `out/rustar/`. Below is `observed/run.log` on `c156125`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
11,12c11,12
< r0	355	ctg4	318	0	81S19M	=	342	59	CTCTTGAGGCCGAACTCAGGGCCGAGGGTCTTGCCGCCTCGAAAGATAACAAAGGTCAGTAATAGTTATAGTTGATGAATGTAACAAAGGTCAGTAATAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	403	ctg4	342	0	11M35I24M	=	318	-59	GTTGATGAATGTAACAAAGGTCAGTAATAGTTATAGTTGATGAATGCGCCTCGGGATCCCTTGGGCCTTG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:6	HI:i:6	AS:i:0	nM:i:0
---
> r0	355	ctg4	318	0	81S19M	=	342	59	CTCTTGAGGCCGAACTCAGGGCCGAGGGTCTTGCCGCCTCGAAAGATAACAAAGGTCAGTAATAGTTATAGTTGATGAATGTAACAAAGGTCAGTAATAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
> r0	403	ctg4	342	0	11M35I24M	=	318	-59	GTTGATGAATGTAACAAAGGTCAGTAATAGTTATAGTTGATGAATGCGCCTCGGGATCCCTTGGGCCTTG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:6	HI:i:6	AS:i:-19	nM:i:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

| STAR Build | rustar Build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: 2 differing records per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALLRS` | Identical except for the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` | Identical except for the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | Identical except for the `-nan%` line in `Log.final.out` (`Y10-2`) |

Unpatched upstream binaries carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` includes all 13 STAR fixes. Excluded comparison items—logs/timings, `@PG`/`@CO`, mate record order, `Log.final.out` `-nan%`, and dual-error outputs—follow [`../METHODS.md`](../METHODS.md).

## Score Clamping Mechanics

Reproducer cell `c156125` (`cells.txt`, from `../results/analysed_reproducers.tsv`) passes `--outFilterMultimapScoreRange 1000` on one read pair that aligns to 6 loci. Its sixth candidate (`81S19M` paired with `11M35I24M`) aligns `19 + 11 + 24 = 54` bases, incurs `72` penalty points for a 35-base insertion, and pays `1` point in genomic-length penalty, totaling `-19`. Under default range `1`, that candidate is never emitted.

In STAR (`source/stitchWindowAligns.cpp` L221-225), `Score += int(ceil(log2(gLength)*scoreGenomicLengthLog2scale - 0.5)); Score = max(0,Score);` floors the final value at `0`. Stored in `trA.maxScore`, that clamped score governs both `multMapSelect` (`source/ReadAlign_multMapSelect.cpp` L28) and the printed `AS` tag.

Inside `rustar`, `src/align/stitch.rs` clamps window scores via `.max(0)` in `wt_final_score` (L2352-2357) and single-end `finalize_transcript` (L2295-2297). However, paired-end scoring in `src/align/read_align.rs` L884 computes `combined_wt_score = wt.score + scorer.genomic_length_penalty(combined_span)` without `.max(0)`, and `note_best` at L894 omits the floor as well. Both the multimap range filter (L1215-1225) and `AS` tag formatting then consume `-19`.

## Score-Range Sweep & Fix

Varying `--outFilterMultimapScoreRange` against `rustar_ref` (`evidence/variants.log`, section ALN-26, where the top alignment scores `AS:i:138`) exposes two failure regimes:

| `--outFilterMultimapScoreRange` | STAR 2.7.11b | `rustar_ref` |
|---|---|---|
| `1`, `100`, `137` | Identical (sixth locus filtered out on both sides) | Identical |
| `138` through `156` | `NH:i:6` (clamped `0` lies within `138` of best `138`) | `NH:i:5` (`-19 + range < 138`) |
| `157`, `158`, `1000` | `NH:i:6`, sixth alignment `AS:i:0` | `NH:i:6`, sixth alignment `AS:i:-19` |

Adding `.max(0)` at both sites in `src/align/read_align.rs` forms [`fix.diff`](fix.diff). Tested in build `clamp0`, `c156125` agrees with STAR apart from `-nan%` (`Y10-2`), and no other cell changes.

## Bundle Files

| Path | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Gene annotation GTF and reference FASTA |
| `reads_1.fq`, `reads_2.fq` | Paired-end FASTQ mates |
| `run.sh` | Builds indices, runs alignment, and prints exit codes plus diffs |
| `observed/` | `run.log` from `_ref` binaries plus patched `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | Score-clamping patch (`patch -p1` on `rustar` `32fbbc1`) |
| `case.bin`, `meta.json` | Raw fuzz input and structured witness metadata |
| `evidence/` | Range-sweep results (`evidence/variants.log`) |
