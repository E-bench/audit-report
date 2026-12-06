# ALN-43 — Overlap-Merged Alignment Confined to One Mate Rejected During Pair Splitting

When `--peOverlapNbasesMin` merges two overlapping read ends into a single sequence whose mapped bases fall entirely inside one half, STAR 2.7.11b converts that hit into a valid single-end transcript, whereas `rustar-aligner` (`32fbbc1`) aborts conversion with `None`. Absent from the 119-witness formal baseline, this newly isolated defect represents the `R1` single-mate family inside the overlap-merge pipeline. It surfaced while validating the [ALN-38](../ALN-38/) fix on `c008092`. Fault lies with `rustar-aligner` for omitting the one-sided return case, even though upstream's behavior emerges indirectly from its concatenated-read transcript representation. Neither tool was patched here.

## Trace Walkthrough on `c008092`

Within `../results/analysed_reproducers.tsv`, paired-end cell `c008092` runs with `--peOverlapNbasesMin 5` alongside companion issues [ALN-38](../ALN-38/) and [ALN-41](../ALN-41/). Read `r0` couples a 164 bp first end (`reads_1.fq`, ending in poly-A) with a 51 bp poly-T partner (`reads_2.fq`), so the merged sequence equals the first end while the second covers its final 51 bases. Triggering this path requires `--peOverlapNbasesMin > 0`, overlapping ends, and a merged alignment that misses one partner completely—typically a short or low-complexity tail buried inside a soft-clipped region.

Both aligners map the merged read identically to `chr1:10543` (`36S69M59S`, score `67`), placing aligned bases `36–104` strictly inside mate 1 (`evidence/dbg_c008092.txt`, combining `STAR_DBG` and `rustar --readNameFilter` traces from investigation build `C3`, whose merged stitching is untouched by patches):
- **STAR (`STAR_DBG`):** normal paired mapping hits `MARKER_TOO_MANY_ANCHORS_PER_WINDOW` (`nW=0`), while the merged read produces `nW=6`. Conversion yields a 1-exon transcript (`MULT 0 chr=0 g=10543 score=67 gLen=69 nEx=1`) stored as `trBest`, which `mappedFilter` marks `"too short"` (`FILTER unmapType=1`, since `67 < 0.66 * 215`). Passing `--outSAMunmapped Within` outputs `uT:A:1 AS:i:67`.
- **Unmodified `rustar_ref`:** conversion rejects the score-67 hit, leaving zero merged pairs and preserving the normal paired pass's `"other"` classification (`uT:A:0 AS:i:0` under `--outSAMunmapped Within`).
- **Patched `rustar` ([ALN-38](../ALN-38/) or full patch set, or `rustar_ref` with `--outFilterMultimapScoreRange 100`):** weaker merged transcripts survive single-end pruning and convert into pairs. Consequently, `Log.final.out` switches to `"too short"` (`uT:A:1`) like upstream, though unmapped SAM records carry `AS:i:13` rather than `67`.

## Code Comparison & Remediation

- **STAR (`source/ReadAlign_peOverlapMergeMap.cpp` L186–225, L282–284):** `Transcript::peOverlapSEtoPE` copies exons overlapping each half and contributes zero exons when a partner has none; `ReadAlign::peOverlapSEtoPE` fails only `if (nExons==0)`. Downstream `multMapSelect`, `mappedFilter`, and SAM/BAM writers treat a one-sided result like any ordinary `R1` single-mate transcript.
- **Rust port (`src/align/pe_overlap.rs` L332–334, `src/align/read_align.rs` L1086–1097):** returns `Option<(Transcript, Transcript)>` and bails out `if out_exons[i_frag].is_empty() { return None; }` on either half; `read_align.rs` discards every `None`.

Real-world exposure stays low because a merged alignment must miss one partner entirely. Resolving it cleanly belongs alongside `R1`: let overlap splitting emit a single-mate transcript into the shared candidate pool.

## Build Matrix & Local Execution

Execute `./run.sh` to index `genome.fa` with `annotation.gtf` and align `reads_1.fq` / `reads_2.fq` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Entry | Contents |
|---|---|
| `genome.fa`, `annotation.gtf`, `reads_1.fq`, `reads_2.fq` | Genome, gene annotation, and paired FASTQ files decoded from `case.bin` |
| `run.sh` | Shell runner printing exit statuses and file diffs |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched run logs, `dbg_c008092.txt` trace, and structured metadata |

| STAR Build | rustar Build | Outcome (`c008092`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | `Log.final.out`: `% of reads unmapped: other: 0.00%` (STAR) vs `50.00%` (rustar); plus [ALN-41](../ALN-41/) |
| `STAR_ref` | `rustar_ALLRS` (first 43 patches, `../patches/ALL-rustar.diff`) | `Log.final.out`: `Deletion average length: 1.00` (STAR) vs `3.00` (rustar) ([ALN-41](../ALN-41/)) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | `Log.final.out`: `Deletion average length: 1.00` (STAR) vs `3.00` (rustar) |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | `Log.final.out`: `Deletion average length: 1.00` (STAR) vs `3.00` (rustar) |

Harness comparisons omit timings, `@PG`/`@CO` lines, `-nan%`, mate ordering, and mutual failures. Stock `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```
