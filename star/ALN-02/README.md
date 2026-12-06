# ALN-02 — Post-Finalization Mate-2 Subset Deduplication Collapses Distinct Mate-1 Splice Placements

In paired-end mode, `rustar-aligner` (`32fbbc1`) runs an extra post-finalization filter that discards candidate pair `i` whenever a higher-scoring pair `j` shares the same mate-1 outer span and covers mate 2's exons—without checking mate 1's internal exon coordinates. Pairs that share outer boundaries while differing in an internal mate-1 splice junction or indel placement collapse from `NH:i:2` (or `3`) in STAR 2.7.11b down to `NH:i:1` (or `2`) in `rustar`.

## Observed Divergence and Build Matrix

Witness `c000874` (world `w4`, paired-end, decoded from `case.bin`) runs with `--outSAMmultNmax 0`, suppressing SAM output so the discrepancy surfaces in `Log.final.out` (`% of reads mapped to multiple loci: 100.00%` in STAR vs. `0.00%` in `rustar`, where the read is counted as uniquely mapped with 1 splice) and `SJ.out.tab` (junction `chr1:2081-4997` recorded as multimapping in STAR vs. unique in `rustar`). Execute `./run.sh` to reproduce:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are written. Unmodified binaries produce `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
1c1
< chr1	2081	4997	1	1	0	0	1	12
---
> chr1	2081	4997	1	1	0	1	0	12
```

When `--outSAMmultNmax 0` is removed on `c000874` (default parameters), mate 1's 3' poly-A tail aligns behind two alternative introns within `1` score point:

| Aligner | Reported SAM alignments for `r0` under default parameters |
|---|---|
| STAR 2.7.11b | `NH:i:2` (MAPQ 3): mate 2 `100M` @199 + mate 1 `72M2917N12M16S` @2009 (`AS:i:166`, `nM:i:7`), and mate 2 `100M` @199 + mate 1 `69M2924N8M23S` @2009 (`AS:i:165`, `nM:i:0`) |
| `rustar-aligner` (`32fbbc1`) | `NH:i:1`, MAPQ `255`: keeps only the `AS:i:166` pair |

A second campaign uncovered the same defect on `c163099` (3 pairs, `--scoreGapNoncan 3`, which brings a non-canonical `+3` shift within 1 point of an annotated `sjdbScore` `+2` junction):

```
STAR   r0  99/147 chr1:22258 77M117N23M + 100M   NH:3 HI:1 AS:201
           355/403 chr1:22258 77M417N23M + 100M   NH:3 HI:2 AS:201   (non-canonical, +3)
           355/403 chr1:22258 78M417N22M + 100M   NH:3 HI:3 AS:200   (annotated junction 22336-22752)
rustar r0  the first two only, NH:2, MAPQ 3 instead of 1
```

Read `r2` behaves identically to `r0`, while `r1` drops from `NH:i:2` (`77M417N160M` AS 338 and `78M417N159M` AS 337) to `NH:i:1` / MAPQ `255`. Consequently, STAR's `SJ.out.tab` contains the annotated junction `chr1 22336 22752 2 2 1 0 3 78` (3 multimapping reads, filtering out non-canonical `22335-22751`), whereas `rustar` emits `chr1 22335 22751 0 0 0 1 2 77` and misses the annotated junction altogether.

Comparing reference and patched builds (build nomenclature and comparison rules—excluding timings, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate order, and dual failures—are detailed in [`../METHODS.md`](../METHODS.md)):

| STAR | rustar | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Log.final.out` (`100.00%` multi vs `0.00%`) and `SJ.out.tab` |
| `STAR_ref` | `rustar_ALLRS` (first 43 patches, `../patches/ALL-rustar.diff`) | Identical, modulo `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, modulo `-nan%` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, modulo `-nan%` (`Y10-2`) |

## Defect Classification and Code Comparison

Relative to the 119-witness formal baseline (`DATAPOINTS.md`), `ALN-02` is a **new** root cause caused by a `rustar-aligner` bug. Although `rustar`'s `README.md` and `DIVERGENCE.md` §5 list an unexplained open residual ("Same-span alignments collapsed" on 3 fusion pairs), no mechanism had been established (whether those 3 fusion pairs hit `ALN-02` was not tested; single-end `ALN-10` produces a similar symptom via double end extension). No special parameters are required to trigger the code path.

During window stitching in STAR (`source/stitchWindowAligns.cpp` L267–288 alongside `source/blocksOverlap.cpp`), `uNew = mappedLength - nOverlap` (and `uOld` symmetrically) measures bases not lying on the same diagonal at identical read coordinates across both mates combined. A lower-scoring candidate is discarded only when `uNew == 0 && Score < wTr[iTr]->maxScore`. Comparing `78M417N22M` against `77M417N23M` yields `uNew = uOld = 1` because read base 77 sits on different diagonals, so both transcripts survive (`STAR_DBG` trace on `c163099` `r0`: `FIN score=200 ... REC at=2 n=4`) and `source/ReadAlign_multMapSelect.cpp` (L26–45) retains every candidate within `--outFilterMultimapScoreRange` (`1`).

Inside `rustar`, the window-level stitcher (`src/align/stitch.rs` L2777–2800) faithfully mirrors STAR and preserves all variants. However, `src/align/read_align.rs` (L1150–1215, `"Post-finalization mate2-exon-subset dedup"`) subsequently eliminates pair `i` whenever another pair `j` matches chromosome, mate-1 `genome_start`/`genome_end`/strand, and mate-2 `genome_start`/strand (L1182–1195), carries a strictly higher `combined_wt_score` (L1196), and satisfies `exons_subset(mate2_i, mate2_j)` (L1184–1203). Because mate 1's exons are never inspected, distinct mate-1 splice or indel structures sharing outer coordinates are treated as redundant.

Instrumentation on `c000874` (`evidence/dbgpe.diff`, full log in `evidence/c000874_dbgpe.txt`, `--readNameFilter r0`) captures the exact drop:

```
[DBG-PE] window rev=true n_wt=3
[DBG-PE]   pair m1=2008:72M2917N12M16S m2=198:100M score=166 kept=true
[DBG-PE]   pair m1=2008:69M2924N8M23S  m2=198:100M score=165 kept=true
[DBG-PE]   pair m1=2008:67M2925N9M24S  m2=198:100M score=164 kept=true
[DBG-PE] after exact dedup: 3 pairs
[DBG-PE] after subset dedup: 1 pairs
[DBG-PE] after score range: 1 pairs
```

All three pairs span `2009–5009` on mate 1 with an identical `100M` mate 2; subset deduplication collapses them to 1 before the score-range filter (`1`) can retain the top two. Similarly, tracing `c163099` logs `"Recursion done: 5 working transcripts"` before post-filtering strips the annotated-junction variant.

## Verification, Practical Relevance, and Fix

Experimental checks across analyzed reproducers (`../results/analysed_reproducers.tsv`) confirm the fix:
- Running `rustar_ALL6` (which includes `ALN-10`) leaves `c000874` unchanged, while resetting `--scoreGapNoncan` to default makes `c163099` match STAR (`evidence/logs/exp1.log`).
- [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) requires `exons_subset` to hold for mate 1 as well. Tested standalone across all 107 witnesses, it eliminates `ALN-02`'s difference; see [`../dedup/`](../dedup/).
- Layered onto `ALN-01` in build `pairdedup` (`evidence/extra.log`), the patch makes `c000874` emit all four SAM records with `NH:i:2` and MAPQ `3` under defaults (leaving `Y10-5` mate order). Under `--outSAMmultNmax 0`, only `Y10-2` (`-nan%`) remains.
- Tested alone in build `SB8` (`evidence/results.tsv`), [`fix.diff`](fix.diff) brings `c163099` into agreement across all three reads (`NH`, `HI`, MAPQ, `AS`), `SJ.out.tab`, and `Log.final.out` modulo `Y10-2`. Other cells stay untouched.

Across real paired-end datasets, homopolymers, short junction repeats, or competing annotated versus shifted junctions occasionally yield two mate-1 internal placements within 1 score point under default parameters. Collapsing them inflates MAPQ from `3` to `255` (or `1` to `3`) and shifts `SJ.out.tab` reads from column 8 (multimapping) into column 7 (unique). Applying [`fix.diff`](fix.diff) restores parity. Porting STAR's combined-transcript `blocksOverlap` check and deleting the post-finalization pass is cleaner still, provided no upstream transcript-duplication issue requires it.

## Bundled Files

| File | Role |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq`, `reads_2.fq` | Witness reference, splice annotation, and paired-end FASTQ inputs (`c000874`) |
| `run.sh`, `observed/` | Reproduction script and captured logs (`run.log` plus patched-build runs) |
| `fix.diff` | `rustar-aligner` patch (`32fbbc1`) enforcing mate-1 exon subset comparison |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, instrumentation diffs/logs, and structured metadata |
