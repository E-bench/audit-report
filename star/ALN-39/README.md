# ALN-39 — Rebuilt-Pair Alignment Score Arithmetic After Overlap Merging

Rescoring a paired alignment reconstructed via `--peOverlapNbasesMin` produces a 1-to-3 point `AS` discrepancy between STAR 2.7.11b and `rustar-aligner` (`32fbbc1`). Entry **F7** in the 119-witness formal baseline noted in passing that alignment scores could diverge on protruding pairs, yet this root cause never appeared as an isolated baseline witness. Two arithmetic choices in `rustar-aligner` drive the mismatch. First, individual mate scores are clamped at zero. Second, the genomic-length penalty uses full combined span instead of measuring from first exon start to last exon end. For bit-level compatibility, `rustar-aligner` is at fault, though STAR's non-fragment span formula on contained or protruding mates looks unintended.

## Scoring Mechanics & Hand-Verified Cells

When `--peOverlapNbasesMin` exceeds zero (`1` across all four affected cells in `../results/analysed_reproducers.tsv`), `AS` diverges under two conditions. Either (a) the final exon of the second mate in transcript order ends upstream of the pair's rightmost base—routine whenever insert size is shorter than read length—or (b) one mate alone scores below zero across a penalized splice junction.

- **Upstream C++ (`source/ReadAlign_peOverlapMergeMap.cpp` L266–305, `source/Transcript_alignScore.cpp` L12–57):** `ReadAlign::peOverlapSEtoPE` converts each merged transcript (L282) and invokes `alignScore` (L286). Base matches/mismatches (`+1/-1`, L12–26) and gap/junction terms (L27–53) are summed across all exons of both mates without any per-mate floor. Lines 54–57 then add `int(ceil(log2((double) max(1LLU, exons[nExons-1][EX_G]+exons[nExons-1][EX_L] - exons[0][EX_G])) * scoreGenomicLengthLog2scale - 0.5))`, measuring unsigned distance from the transcript-first exon start to the transcript-last exon end.
- **Rust port (`src/align/pe_overlap.rs` L209–210, `src/align/read_align.rs` L1098–1104):** `score_mate_exons` floors each mate independently via `(score + genomic_length_penalty(mate span)).max(0)`. Subsequently, `read_align.rs` computes `combined_span = max(end1,end2) - min(start1,start2)` and sets `combined_wt_score = (m1.score - pen(m1_span)) + (m2.score - pen(m2_span)) + pen(combined_span)`.

| Analyzed Cell | Reconstructed Pair Geometry | STAR `AS` | rustar `AS` | Arithmetic Breakdown |
|---|---|---|---|---|
| `c142451` | Mate 1 `100M` at 16423 (`[g 16422, 100]`), mate 2 `1M` at 16423 (`[g 16422, 1]`) | `101` | `99` | Last end minus first start = `1` (`log2(1)=0`, penalty `0` -> `100+1=101`); rustar span `100` gives penalty `-2` -> `99` |
| `c142150` | Mate 1 `50S270M` at 11731, mate 2 `298M22S` at 11433 (protruding) | `568` | `566` | Mate 2 ends at `11730` = first start -> `max(1,0)` -> penalty `0` (`270+298=568`); rustar span `568` gives `-2` -> `566` |
| `c156393` (witness) | Secondary hit `6S69M` + `2M6310N8M` | `68` | `69` | Span `6387` gives `-3` in both; mate 2 (`10 - 8 - 3 = -1`) clamps to `0` in rustar, so refunding `3` adds `+3` instead of `+2` (`69` vs `69+2-3=68`) |
| `c142098` | `chr1` `5M5S`/`5M`; `chrM` `10M`/`1M4S` | `10; 11` | `9; 10` | STAR span `1` -> penalty `0`; rustar spans `9` and `10` -> penalty `-1` |

If the final exon ever ended upstream of the first exon's start, C++'s unsigned subtraction would wrap and apply `-16`. Since multimapper selection defaults to a 1-point window, losing 1–3 `AS` points on short-insert libraries under `--peOverlapNbasesMin` can shift `NH`, `MAPQ`, or primary choice. In these four test cells, the reported alignment sets stayed intact.

## Experimental Validation & Patch (`fix.diff`)

Disabling overlap merging (`--peOverlapNbasesMin 0`) yields identical outputs (`evidence/logs/exp1.log`). Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) drops the per-mate `.max(0)` clamp and evaluates the length penalty on `second.genome_end.wrapping_sub(first.genome_start)` with the left mate ordered first.

Tested standalone on `32fbbc1` across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) resolves `c156393` completely. Within the broader test matrix (`evidence/results.tsv`, details in [`../METHODS.md`](../METHODS.md)), build `SB7b` matches upstream `AS` across all four cells, while combined build `SB79` ([ALN-38](../ALN-38/) + ALN-39 + [ALN-40](../ALN-40/)) brings `c142451`, `c156393`, and `c141816` into full agreement and leaves only [ALN-42](../ALN-42/), `Y10-5`, `Y14-2`, and `Y10-2` on `c142150` and `c142098`. Zero cells without `peOverlapNbasesMin` change.

## Witness Files & Build Comparison

Run the bundled script to generate indices and write outputs under `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Item | Purpose |
|---|---|
| `genome.fa`, `reads_1.fq`, `reads_2.fq`, `case.bin` | Reference genome, paired reads, and source fuzzing input |
| `run.sh`, `fix.diff` | Execution wrapper and `rustar 32fbbc1` patch |
| `observed/`, `evidence/`, `meta.json` | Reference `run.log`, patched run logs, supporting tables, and JSON summary |

| STAR Build | rustar Build | Diff Status |
|---|---|---|
| `STAR_ref` (stock) | `rustar_ref` (stock) | `Aligned.out.sam` differs: 2 STAR-only lines, 2 rustar-only lines |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, 43 patches) | Identical except `Log.final.out` `-nan%` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical except `Log.final.out` `-nan%` (`Y10-2`) |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical except `Log.final.out` `-nan%` (`Y10-2`) |

Log headers, wall-clock timings, `@PG`/`@CO` lines, `-nan%` entries, mate record order, and dual-error runs are excluded from comparison. From `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
3,4c3,4
< r0	355	chr1	7047	3	6S69M	=	7114	6387	TTGCGGATGAGAGAACATAAAAACCTTGTGTTACATCTGAGCGTATAACCACCTTATGTGCACCCCCGAGACGCA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:2	AS:i:68	nM:i:0
< r0	403	chr1	7114	3	2M6310N8M	=	7047	-6387	CATCATCCCA	IIIIIIIIII	NH:i:2	HI:i:2	AS:i:68	nM:i:0
---
> r0	355	chr1	7047	3	6S69M	=	7114	6387	TTGCGGATGAGAGAACATAAAAACCTTGTGTTACATCTGAGCGTATAACCACCTTATGTGCACCCCCGAGACGCA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:2	AS:i:69	nM:i:0
> r0	403	chr1	7114	3	2M6310N8M	=	7047	-6387	CATCATCCCA	IIIIIIIIII	NH:i:2	HI:i:2	AS:i:69	nM:i:0
--- SJ.out.tab (STAR < > rustar)
```
