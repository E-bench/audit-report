# ALN-25 — Single-Locus Reads Counted as Uniquely Mapped Under --outFilterMultimapNmax 0

Setting `--outFilterMultimapNmax 0` discards every aligned read, yet `rustar-aligner` (`32fbbc1`) increments `"Uniquely mapped reads number"` instead of `"Number of reads mapped to too many loci"` in `Log.final.out` whenever a read hits a single genomic locus. Absent from the 119-witness formal baseline, this newly discovered accounting bug lies in `rustar`.

Both aligners make the exact same filtering decision and omit SAM records. Practical impact on real datasets is negligible since a multimap limit of `0` drops all alignments anyway, although the bug exposes a structural hazard: `"too many loci"` tallies are recomputed from raw locus counts rather than read from the filter's rejection reason. Standalone testing of [`fix.diff`](fix.diff) on `32fbbc1` across all 107 witnesses ([`../dedup/`](../dedup/)) resolves the discrepancy.

## Accounting Mismatch in Log.final.out

Two single-end reproducer cells (`c048209` and `c289675` in `cells.txt`, listed in `../results/analysed_reproducers.tsv`) pass `--outFilterMultimapNmax 0` on a single read mapping to one locus. Reads hitting two or more loci already land in `"too many loci"` on both sides. Only the single-locus case splits `Log.final.out`:

| `Log.final.out` Metric | STAR 2.7.11b | rustar `32fbbc1` |
|---|---|---|
| `Uniquely mapped reads number` | `0` | `1` |
| `Number of reads mapped to too many loci` | `1` (`100.00%`) | `0` (`0.00%`) |

Inside STAR (`source/ReadAlign_mappedFilter.cpp` L15-17), `else if (nTr > P.outFilterMultimapNmax) { statsRA.unmappedMulti++; unmapType=3; }` routes every mapped read into `unmappedMulti` when the cap is `0`. Unique and multimapper counters in `source/ReadAlign_outputAlignments.cpp` L20-36 advance strictly when `unmapType<0`.

Within `rustar`, `src/align/read_align.rs` L657-660 marks the read `TooManyLoci` and clears its transcripts, matching STAR's SAM output. However, `src/lib.rs` L2123-2128 (single-end, with paired-end L3784 behaving analogously) then calls `stats.record_alignment(n_for_stats, max_multimaps)` passing `n_for_stats = 1`. In `src/stats.rs` L134-150 (`record_alignment`), the `match` expression evaluates `1 => uniquely_mapped` ahead of `n if n <= max_multimaps`, classifying any 1-locus hit as unique regardless of the cap. Meanwhile, `record_unmapped_reason(TooManyLoci)` at `src/stats.rs` L219-222 is a no-op (`"tracked via record_alignment"`).

## Build Results & Witness Trace

| STAR Binary | rustar Binary | Comparison |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Log.final.out`: `% of reads mapped to too many loci` is `100.00%` (STAR) vs `0.00%` (`rustar`) |
| `STAR_ref` | `rustar_ALLRS` | Matches apart from the `-nan%` entry in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` | Matches apart from the `-nan%` entry in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | Matches apart from the `-nan%` entry in `Log.final.out` (`Y10-2`) |

Upstream binaries carry `_ref`; `rustar_ALLRS` applies the initial 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust fixes, and `STAR_fix2` applies all 13 C++ fixes. Excluded diff fields—timing logs, `@PG`/`@CO`, mate order, `Log.final.out` `-nan%`, and dual-failure outputs—follow [`../METHODS.md`](../METHODS.md).

Captured log in `observed/run.log` (witness `c048209`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Parameter checks in `evidence/variants.log` (section ALN-25) confirm that `--outFilterMultimapNmax 0` triggers the mismatch while `1` produces identical results. Reordering the arms in [`fix.diff`](fix.diff) so `n > max_multimaps` runs first (an alternative is counting directly from `unmapped_reason` like STAR) was verified in build `stats0`. Both `c048209` and `c289675` then differ from STAR solely by `-nan%` vs `0.00%` (`Y10-2`), and no other cell changes.

## Running the Reproducer

Launch [`run.sh`](run.sh) with paths to both executables:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, outputs appear in `out/star/` and `out/rustar/`.

| File | Contents |
|---|---|
| `genome.fa`, `reads_1.fq` | Reference FASTA and single-end FASTQ reads (mate 1) |
| `run.sh` | Builds indices, runs alignment, and prints exit codes and diffs |
| `observed/` | Unmodified `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | Match-arm reorder patch (`patch -p1` on `rustar` `32fbbc1`) |
| `case.bin`, `meta.json` | Decoded fuzz input and structured metadata for `c048209` |
| `evidence/` | Parameter-variant log (`evidence/variants.log`) |
