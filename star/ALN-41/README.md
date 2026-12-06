# ALN-41 — Merged-Read Indel Counters Copied Into `Log.final.out` Under `peOverlap`

When `--peOverlapNbasesMin` reconstructs a uniquely mapped pair from an overlapping merged read containing an insertion or deletion, STAR 2.7.11b copies indel summary counters from the intermediate single-end alignment and overwrites deletion length `lDel` with deletion count `t.nDel`. Conversely, `rustar-aligner` (`32fbbc1`) tallies indels directly from each reported mate's CIGAR. Within the 119-witness formal baseline, this upstream bookkeeping defect matches **Y14-2** for deletions, while cell `c142150` exposes an insertion variant from the same code block. Neither binary was patched here. Summary statistics in `Log.final.out` diverge. Reported SAM alignments remain untouched.

## Affected Reproducer Cells & Arithmetic

Across three analyzed cells in `../results/analysed_reproducers.tsv` (`c000571` at `peOverlapNbasesMin = 10`, bundled here; `c008092` at `5`; `c142150` at `1`), SAM records agree apart from mate ordering (`Y10-5`) and [ALN-42](../ALN-42/). Summary lines in `Log.final.out` nevertheless report different indel metrics:

| Cell ID | Reported Pair CIGARs | STAR `Log.final.out` | rustar `Log.final.out` | Cause of Numbers |
|---|---|---|---|---|
| `c000571` | `313M1D7M` + `3M1D33M` (shared 1 bp deletion across 356 mapped bases) | Deletion rate `0.28%` | Deletion rate `0.56%` | Merged read counted once (`1/356 = 0.28%`) vs once per mate (`2/356 = 0.56%`) |
| `c008092` (`r1`) | `46M3D54M` + `100M` | Deletion rate `0.50%`, average length `1.00` | Deletion rate `1.50%`, average length `3.00` | Upstream sets `lDel = nDel = 1` instead of `3` |
| `c142150` | `50S270M` + `298M22S` (zero indels in reported pair, 568 mapped bases) | Insertion rate `12.50%`, average length `71.00` | Insertion rate `0.00%`, average length `0.00` | Merged alignment carried a 71 bp insertion (`71/568 = 12.50%`, inferred from `71.00`) later soft-clipped during pair splitting |

## Code Locations & Experimental Checks

Examining both implementations confirms why the summary lines diverge:
- **Upstream C++ (`source/ReadAlign_peOverlapMergeMap.cpp` L253–258, `Transcript::peOverlapSEtoPE`):** executes `nGap=t.nGap; lGap=t.lGap; nDel=t.nDel; nIns=t.nIns; lDel=t.nDel; lIns=t.lIns;`, copying counters from the merged single-end transcript `t` and overwriting `lDel` with `t.nDel`. Later, `source/Stats.cpp` L35–40 (`transcriptStats`) adds those values once per read.
- **Rust port (`src/stats.rs` L169–190, `record_transcript_stats`):** invoked for both mates at `src/lib.rs` L3153–3155 and L3804–3806, summing insertions and deletions straight from each output mate's CIGAR operations.

Running with `--peOverlapNbasesMin 0` produces identical `Log.final.out` files across all three cells (`evidence/logs/exp1.log`). Because no patch was written, every tested binary combination—including `ALL` (`evidence/results.tsv`; build conventions in [`../METHODS.md`](../METHODS.md))—retains this `Log.final.out` gap:

| STAR Build | rustar Build | Observed Diff (`c000571`) |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | `Log.final.out`: Deletion rate per base `0.28%` (STAR) vs `0.56%` (rustar) |
| `STAR_ref` | `rustar_ALLRS` (43 patches, `../patches/ALL-rustar.diff`) | `Log.final.out`: Deletion rate per base `0.28%` (STAR) vs `0.56%` (rustar) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | `Log.final.out`: Deletion rate per base `0.28%` (STAR) vs `0.56%` (rustar) |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | `Log.final.out`: Deletion rate per base `0.28%` (STAR) vs `0.56%` (rustar) |

Fixing upstream requires setting `lDel = t.lDel` and recounting indels per split mate; `rustar-aligner` should document its per-mate CIGAR accounting unless reproducing STAR's log quirk is desired.

## Reproducing Locally

Run `run.sh` to build indices and execute both aligners into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Path | Contents |
|---|---|
| `genome.fa`, `reads_1.fq`, `reads_2.fq`, `case.bin` | Reference FASTA, paired FASTQ inputs, and original fuzzing seed |
| `run.sh` | Execution script printing exit codes and output diffs |
| `observed/`, `evidence/`, `meta.json` | Captured `run.log` + patched logs, experiment tables, and JSON metadata |

From `observed/run.log` (note `Aligned.out.sam` shows only `Y10-5` mate-record ordering, which the harness ignores alongside `@PG`/`@CO`, timings, `-nan%`, and dual failures):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1d0
< r0	163	chr1	14476	255	313M1D7M	=	14786	347	ACCCCGTATCGTCGCGATTCTGGTCGAGCCGGGACAGTATCTCGGCGTACATGGTGGTTTCGCCTCGTACCAGTCGTCAGGGCGGTTTGATCGCTTCTTCCGATTGGAACACTACGTCCTTTCGGCGCTCCTGAGAAGGTGATTGCAGGTAGTAAGATCATTTAGCTATGAGTAA
2a2
> r0	163	chr1	14476	255	313M1D7M	=	14786	347	ACCCCGTATCGTCGCGATTCTGGTCGAGCCGGGACAGTATCTCGGCGTACATGGTGGTTTCGCCTCGTACCAGTCGTCAGGGCGGTTTGATCGCTTCTTCCGATTGGAACACTACGTCCTTTCGGCGCTCCTGAGAAGGTGATTGCAGGTAGTAAGATCATTTAGCTATGAGTAA
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```
