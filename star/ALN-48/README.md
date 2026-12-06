# ALN-48 — `--scoreGap` Treated as a `GT/AG`-Only Scan Bonus Instead of a Post-Scan Junction Term

Whenever `--scoreGap` is non-zero, STAR 2.7.11b scans candidate splice positions using motif penalties alone and then adds `P.scoreGap` to every unannotated junction regardless of motif, whereas `rustar-aligner` (`32fbbc1`) substitutes `score_gap` as the `GT/AG` motif score inside the scan and omits it from non-`GT/AG` introns. Matched to **F3** in the 119-witness formal baseline, this defect accounts for all seven `scoreGap` cells in `../results/analysed_reproducers.tsv` and confirms that the alignment shifts noted in **F3** as likely on 36 synthetic pairs and 93 `chr21` reads stem from this single cause. Fault lies with `rustar-aligner`. Fix [`fix.diff`](fix.diff) resolves all seven cases.

## Symptom Split Across Seven Cells

Default `--scoreGap 0` runs agree (`evidence/logs/exp1.log`, `"scoreGap default"`, modulo `Y10-5` mate-record order on two pairs). Non-zero `--scoreGap` stays rare in practice. When set, two failure modes emerge:
- **Identical CIGAR, shifted `AS`:** on unannotated non-`GT/AG` introns, `c156425` (`--scoreGap 1`, `13M2722N80M`, `AG/AC`) scores `183` in STAR vs `182` in `rustar`. Similarly, `c339282` (`--scoreGap 1000`, `36M36N39M`, `TG/TG`, bundled here) scores `1065` vs `65`.
- **Altered junctions, loci, `NH`, and `SJ.out.tab` (`--scoreGap 1000` in `c161200`, `c161263`, `c343448`, `c163092`, `c344704`):** receiving `+1000` per unannotated splice of any motif pushes STAR toward multi-junction transcripts (`c344704`: `92S143M24N12M450N73M`, `AS:i:2204`). Instead, `rustar-aligner` awards `+1000` exclusively to `GT/AG` and pulls splice sites onto `GT/AG` dinucleotides (`93M158N133M94S`, `AS:i:226`).

## Code Audit & Patch Verification

- **STAR (`source/stitchAlignToTranscript.cpp` L113–153, L203, L224; `source/Transcript_alignScore.cpp` L40–51):** evaluates scan positions using `jPen1` (`0` for `GT/AG`, `scoreGapGCAG`, `scoreGapATAC`, `scoreGapNoncan`). Afterward, it adds `Score += P.scoreGap + jPen;` to every unannotated junction, including during `--peOverlapNbasesMin` rescoring.
- **Rust port (`src/align/score.rs` L214–220, L538–539, L665–672; `src/align/stitch.rs` L1614–1618):** `score_splice_junction` returns `score_gap` for `GT/AG` and bare motif penalties otherwise. Inside the position scan, `motif_score` enters directly (`score2 = score1 + motif_score`), while neither `stitch.rs` nor `score_annotated_junction` (used by `pe_overlap.rs` L169–170) adds `score_gap` later.

Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) returns `0` for `GT/AG` in `score_splice_junction` and adds `score_gap` to every unannotated junction in both `stitch.rs` and `score_annotated_junction`. Compiled standalone on `32fbbc1` (build `SB4` in `evidence/results.tsv`) and run across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) clears `c339282` completely. All seven `scoreGap` cells then match STAR across SAM, `AS`, `NH`, `SJ.out.tab`, and `Log.final.out`, leaving only `Y10-5` mate order (`c156425`, `c161263`) and `Y10-2` `-nan%` (`c161200`). Zero other cells change.

## Reproducing `c339282`

Run `./run.sh` to build indices and align `reads_1.fq` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Item | Role |
|---|---|
| `genome.fa`, `reads_1.fq`, `case.bin` | Reference FASTA, single-end FASTQ input, and source fuzzing seed |
| `run.sh`, `fix.diff` | Wrapper script and standalone `32fbbc1` Rust patch |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched build logs, experiment tables, and JSON metadata |

| STAR Build | rustar Build | Comparison (`c339282`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | `Aligned.out.sam` differs: 1 STAR-only, 1 rustar-only (`AS` 1065 vs 65) |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, 43 patches) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical |

Timings, `@PG`/`@CO`, `-nan%`, mate ordering, and dual-error outputs are excluded. Stock `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	0	chr1	17216	255	36M36N39M	*	0	0	CCAAACTAGGGGAATTCCATAAACGTATGATAAAGCTTCGAACTCTGTTCACCCGGCGCTGTGATAGAGGTACAA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:1065	nM:i:0
---
> r0	0	chr1	17216	255	36M36N39M	*	0	0	CCAAACTAGGGGAATTCCATAAACGTATGATAAAGCTTCGAACTCTGTTCACCCGGCGCTGTGATAGAGGTACAA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:65	nM:i:0
--- SJ.out.tab (STAR < > rustar)
```
