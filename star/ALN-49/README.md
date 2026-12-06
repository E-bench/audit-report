# ALN-49 — Left-Flushed Non-Canonical Splice Reclassified as Canonical in `rustar-aligner`

When a splice-position scan picks a non-canonical intron inside a sequence repeat and left-flushes the boundary onto a canonical genomic dinucleotide, STAR 2.7.11b retains the original non-canonical score and motif label, whereas `rustar-aligner` (`32fbbc1`) re-detects the canonical motif during both stitching and `SJ.out.tab` generation. Within the 119-witness formal baseline, the stitching half matches **Y2-1**, while the `SJ.out.tab` re-derivation in `src/lib.rs` is newly identified here. Both code paths are bugs in `rustar-aligner`.

## Trigger Conditions & Affected Cells

Under default splice scoring, a canonical site inside a repeat ties on base matches while beating non-canonical sites on motif penalty, so the scan selects it directly without flushing. Reaching this bug requires non-default penalties—such as `--scoreGapNoncan >= 0` or steep `--scoreGapGCAG`/`--scoreGapATAC` penalties—where a non-canonical offset wins the initial scan before left-flushing lands on `CT...AC` (`GT/AG` reverse-strand) bases.

Two analyzed cells in `../results/analysed_reproducers.tsv` trigger this behavior (`c156449` at `--scoreGapNoncan 1000` and witness `c339318` at `--scoreGapNoncan 2`; a third `scoreGapNoncan` cell, `c163099`, belongs to [ALN-02](../ALN-02/)). Both carry a `CT...AC` intron at the reported coordinate. Upstream classifies that splice as non-canonical (`+1000` or `+2`), logs `1` non-canonical splice, and filters it out of `SJ.out.tab` because non-canonical junctions require 3 unique supporting reads:

| Cell | Alignment | STAR Output | Stock `rustar_ref` Output |
|---|---|---|---|
| `c156449` | `147 chr1 6163 150M88N170M` | `AS:i:1638`; empty `SJ.out.tab`; `Log.final.out` non-canonical `1` | `AS:i:638`; `SJ.out.tab`: `chr1 6313 6400 2 2 0 1 0 150`; `GT/AG: 1` |
| `c339318` | `0 chr1 17216 289M220N31M` | `AS:i:320`; empty `SJ.out.tab`; `GT/AG: 0` | `AS:i:318`; `SJ.out.tab`: `chr1 17505 17724 2 2 0 1 0 31` (motif `2`, `CT/AC`); `GT/AG: 1` |

## Two Diverging Code Sites & Patch (`fix.diff`)

- **STAR (`source/stitchAlignToTranscript.cpp` L168–173, L203, L224, L233–253; `source/ReadAlign_outputTranscriptSJ.cpp` L42–44):** shifts `if (jCan<=0) { jR-=jjL; ... }` without updating `jCan` or `jPen`, scores using `jPen`, saves `canonSJ=jCan` with strand on the transcript, and copies `trOut.canonSJ[iex]` / `sjAnnot[iex]` straight into `SJ.out.tab`.
- **Rust port (`src/align/score.rs` L616–641; `src/lib.rs` L4304–4306, L4313–4318):** after left-flushing, `score.rs` recomputes `best_motif = self.detect_splice_motif(...)` and `best_motif_score = self.score_splice_junction(best_motif)`. Later, `extract_transcript_junctions` in `src/lib.rs` calls `scorer.detect_splice_motif(genome_pos, intron_len, &index.genome)` and derives strand anew instead of reading `transcript.junction_motifs`.

Default `--scoreGapNoncan` makes both cells match (`evidence/logs/exp1.log`). Fixing `score.rs` alone (investigation build `C1` combining ALN-01, B2, B4, B7, B8, and edit 1; `evidence/logs/all_C1.txt`) aligned SAM records and `Log.final.out`, yet `rustar`'s extra `SJ.out.tab` row persisted. Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) drops re-detection in `score.rs` and reads `transcript.junction_motifs` during `SJ.out.tab` extraction. Tested standalone in build `SB5` (`evidence/results.tsv`) and across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) resolves `c156449` and `c339318` completely with zero changes elsewhere.

## Witness Reproduction & Build Matrix

Execute `./run.sh` to build indices and align `reads_1.fq` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Entry | Contents |
|---|---|
| `genome.fa`, `reads_1.fq`, `case.bin` | Genome FASTA, single-end FASTQ read, and fuzzing seed |
| `run.sh`, `fix.diff` | Reproduction script and two-site `32fbbc1` Rust patch |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched comparison logs, experiment artifacts, and JSON metadata |

| STAR Build | rustar Build | Outcome (`c339318`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (stock) | `rustar_ref` (stock) | `Aligned.out.sam` (1 each), `SJ.out.tab`, and `Log.final.out` (`GT/AG: 0` vs `1`) differ |
| `STAR_ref` | `rustar_ALLRS` (43 patches, `../patches/ALL-rustar.diff`) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical |

Logs, timings, `@PG`/`@CO`, `-nan%`, mate ordering, and dual failures are ignored. Stock `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	0	chr1	17216	255	289M220N31M	*	0	0	CCAAACTAGGGGAATTCCATAAACGTATGATAAAGCTGGACGATCGTTCAGGAAGTTTGAGTCTCAAGATTGTTCGAACTCTGTTCACCCGGCGCTGTGATAGAGGTACAAACTTCCTTTTGCCATAACGGTGATCGCTATTTGGAAGAACCTCACCTGCGATCTGGGGTGTTTGGGTCC
---
> r0	0	chr1	17216	255	289M220N31M	*	0	0	CCAAACTAGGGGAATTCCATAAACGTATGATAAAGCTGGACGATCGTTCAGGAAGTTTGAGTCTCAAGATTGTTCGAACTCTGTTCACCCGGCGCTGTGATAGAGGTACAAACTTCCTTTTGCCATAACGGTGATCGCTATTTGGAAGAACCTCACCTGCGATCTGGGGTGTTTGGGTCC
--- SJ.out.tab (STAR < > rustar)
0a1
> chr1	17505	17724	2	2	0	1	0	31
```
