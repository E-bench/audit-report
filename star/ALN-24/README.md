# ALN-24 — Pre-Stitching Read-Length Cutoff for --outFilterMatchNmin Skipped

When total read length (`Lread`, defined as single-end length or `len1 + len2 + 1` for paired mates) is strictly below `--outFilterMatchNmin`, STAR 2.7.11b skips window stitching right after seed search and logs `"unmapped: other"` (`AS:i:0 nM:i:0 uT:A:0`), whereas `rustar-aligner` (`32fbbc1`) stitches candidate windows and rejects the result later as `"unmapped: too short"` (`uT:A:1`) with a nonzero alignment score. Within the 119-witness formal baseline, this reproduces known defect `Y9-4` (variant `a`) and reflects a bug in `rustar`.

Because unmodified `rustar` (`rustar_ref`) exhibits additional divergences on witness `c225372` (`Y4-1` foremost), applying the initial 43-patch bundle (`../patches/ALL-rustar.diff`) is required to isolate the unmapped-classification mismatch. Tested standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes the discrepancy.

## Divergence Overview & Build Results

| STAR Binary | rustar Binary | Observed Comparison |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: `Chimeric.out.junction` differs; `Log.final.out` `% of chimeric reads` is `50.00%` (STAR) vs `0.00%` (`rustar`) |
| `STAR_ref` | `rustar_ALLRS` | Differs: `Log.final.out` `% of reads unmapped: other` is `50.00%` (STAR) vs `0.00%` (`rustar`) |
| `STAR_ref` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |

Upstream reference binaries carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` includes all 13 STAR fixes. Comparison rules exclude logs/timings, `@PG`/`@CO`, mate record order, `Log.final.out` `-nan%`, and outputs from dual-error runs; see [`../METHODS.md`](../METHODS.md).

Output captured in `observed/run.log` on `c225372`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
--- Chimeric.out.junction (STAR < > rustar)
1d0
< ctg4	60	+	ctg10	122	+	0	0	0	r1	40	20M80S	123	20S80M
```

## Seeding vs. Post-Stitch Filtering

Six reproducer cells (`cells.txt`, from `../results/analysed_reproducers.tsv`) set `--outFilterMatchNmin` to `100` or `1000` (default `0`). Neither `--readQualityScoreBase` nor secondary options (`chimSegmentMin`, `peOverlapNbasesMin`) are required. Adding `--outSAMunmapped Within` surfaces SAM tag differences alongside `Log.final.out`.

- **First pass (4 cells)**: Single-end `c337911` (44 bp, limit `100`) and `c339951` (60 bp, limit `100`) pair with `c157253` (`27 + 27` bp, `Lread = 55`, limit `100`) and `c153409` (`100 + 100` bp, limit `1000`). On `c339951`, STAR writes `AS:i:0 nM:i:0 uT:A:0` (`"unmapped: other"`) whereas `rustar` writes `AS:i:59 nM:i:0 uT:A:1` (`"unmapped: too short"`).
- **Second pass (2 cells)**: Single-end `c225372` (`r0` of 70 bp, `Lread = 70`, limit `100`) emits `"unmapped: other"` (`uT:A:0`, AS `0`) vs `"unmapped: too short"` (`uT:A:1`). Paired-end `c008107` (`45 + 18` bp, `Lread = 64`, limit `100`) shows the same category split.

In STAR (`source/ReadAlign_mapOneRead.cpp` L100-103), right after seed search and instead of `stitchPieces`, `if (Lread<P.outFilterMatchNmin) { mapMarker=MARKER_READ_TOO_SHORT; trBest->rLength=0; nW=0; }` runs. That leaves `trBest` at `trInit` (score `0`, `0` mismatches) and suppresses chimeric detection. Downstream, `source/ReadAlign_mappedFilter.cpp` L5-7 counts `nW==0` as `"other"`. For pairs, `Lread` equals both mates plus the spacer (`source/ReadAlign_oneRead.cpp` L37). Overlap merging (`source/ReadAlign_peOverlapMergeMap.cpp` L32-33) calls `peMergeRA->mapOneRead()` and `if (peMergeRA->nW==0) return`, retaining the unmerged pair alignment whenever the merged read falls below `outFilterMatchNmin`.

Lacking that pre-stitch guard on `32fbbc1 + ALL-rustar.diff`, `rustar` (`src/align/read_align.rs`) stitches every read first. Candidate transcripts then fail `n_match < out_filter_match_nmin` inside the read-level filters (L573-594 / L582-585 single-end, L1342-1361 / L1350-1353 single-mate, and L1622-1626 `filter_paired_transcripts`), returning `TooShort` with the stitched score. Merged `--peOverlapNbasesMin` reads are mapped with that limit cleared to `0`.

## Boundary Sweeps & Overlap-Merge Patch Validation

Cutoff sweeps (`evidence/out/s05_exp.txt`) confirm that `Lread`—not matched length—drives the gate. On 60-bp `c339951`, limits `59` and `60` agree, whereas `61` and `100` diverge in `ALLRS` and match (apart from `-nan%`) when patched. Paired `c157253` (`27 + 27`, `Lread = 55`) agrees at `54`, matches apart from `-nan%` at `55`, and diverges at `56` and `100` under `ALLRS` until patched. Similarly, the `Y9-4` case `(a)` reproducer (50-bp read, `--outFilterMatchNmin 51`) diverges in `ALLRS` and matches apart from `-nan%` with all patches. Dropping `--outFilterMatchNmin` removes the discrepancy (`evidence/logs/exp.txt`, section ALN-24).

Implemented in [`fix.diff`](fix.diff) (`src/align/read_align.rs`, tested as build `c6` and retained via `../../ALN-24` in `ALL-resalignB-onA.diff`), the complete fix returns `UnmappedReason::Other` with `BestTr::default()` and skips chimeric detection whenever `len < outFilterMatchNmin` (or `len1 + len2 + 1 < outFilterMatchNmin` for pairs) after seeding. Merged `--peOverlapNbasesMin` candidates are filtered by their merged length too. An earlier partial patch from the second pass (`y94a`, `evidence/logs/all_y94a_normq.txt`) omitted the merged-read check and failed on overlap-merge probes (`evidence/logs/dup_compare.txt`, section E1). Adding `--outFilterMatchNmin 60` (`80`, `100`) to `c008073` left `r0` unmapped in STAR and `fix.diff`, whereas `y94a` emitted merged `12M2D38M` records. On `c008070` with `--outFilterMatchNmin 80`, STAR and `fix.diff` produced `75M` / `12M` (`AS:i:88`) while `y94a` produced `72M1I2M` / `6M1I5M` (`AS:i:90`); `c008107` matched apart from `ALN-41`.

## Artifact Inventory & Reproduction

Execute [`run.sh`](run.sh) to build indices and run witness `c225372`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs are written to `out/star/` and `out/rustar/` in a few seconds.

| File | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference annotation GTF and genome FASTA |
| `reads_1.fq` | Single-end FASTQ input (mate 1) |
| `run.sh` | Builds indices, runs both binaries, and prints exit codes plus diffs |
| `observed/` | Unmodified `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | Complete `src/align/read_align.rs` patch (`patch -p1` on `32fbbc1` after `../patches/ALL-rustar.diff`) |
| `case.bin`, `meta.json` | Binary fuzz input and structured witness metadata |
| `evidence/` | Experimental logs (`exp.txt`, `all_y94a_normq.txt`, `dup_compare.txt`) |
