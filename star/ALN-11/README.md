# ALN-11 — Deferred Forced End Extension Skews Candidate Selection, Leaves Inner Mate Ends Clipped, and Emits `Local` Pair `AS`

When `--alignEndsType` is set to a non-`Local` mode (`EndToEnd`, `Extend5pOfRead1`, or `Extend5pOfReads12`), STAR 2.7.11b forces end extension inside the stitcher—including the inner 3' boundaries of paired mates—before scoring, window gating, deduplication, and `AS` assignment. In `rustar-aligner` (`32fbbc1`), forced extension is deferred until `finalize_transcript`, leaving candidate selection governed by `Local` scores, leaving inner mate ends soft-clipped, and writing the stale `Local` score as a pair's `AS` tag.

## Quick Run and Included Files

Run witness `c156471` from this directory:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs land in `out/star/` and `out/rustar/` within seconds. Under `--alignEndsType EndToEnd`, STAR scores `6M1I93M + 25M` (`AS:i:118`, `nM:i:0`, `HI:i:1` primary) one point above `100M + 25M` (`AS:i:117`, `nM:i:3`, `HI:i:2`), whereas `rustar_ref` evaluates both at `Local` score `118`, flips primary/`HI` order, and writes `AS:i:118` on the 3-mismatch pair (`observed/run.log`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,4c1,4
< r0	99	ctg19	449	3	6M1I93M	=	576	152	GGGTCCCGGGTTCGTTATGGTTATATAGTGAATTATATGAGAGATGTCTGGGTCGTGATTGTACTACGGAATCATTGCAGACGGTTTTGATAGAGTTGGT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	147	ctg19	576	3	25M	=	449	-152	AGTTACTCGTTGGCGTTCGAGTCCC	IIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:1	AS:i:118	nM:i:0
< r0	355	ctg19	448	3	100M	=	576	153	GGGTCCCGGGTTCGTTATGGTTATATAGTGAATTATATGAGAGATGTCTGGGTCGTGATTGTACTACGGAATCATTGCAGACGGTTTTGATAGAGTTGGT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	403	ctg19	576	3	25M	=	448	-153	AGTTACTCGTTGGCGTTCGAGTCCC	IIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:2	AS:i:117	nM:i:3
---
> r0	355	ctg19	448	3	100M	=	576	153	GGGTCCCGGGTTCGTTATGGTTATATAGTGAATTATATGAGAGATGTCTGGGTCGTGATTGTACTACGGAATCATTGCAGACGGTTTTGATAGAGTTGGT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
> r0	403	ctg19	576	3	25M	=	448	-153	AGTTACTCGTTGGCGTTCGAGTCCC	IIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:1	AS:i:118	nM:i:3
> r0	99	ctg19	449	3	6M1I93M	=	576	152	GGGTCCCGGGTTCGTTATGGTTATATAGTGAATTATATGAGAGATGTCTGGGTCGTGATTGTACTACGGAATCATTGCAGACGGTTTTGATAGAGTTGGT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
> r0	147	ctg19	576	3	25M	=	449	-152	AGTTACTCGTTGGCGTTCGAGTCCC	IIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:2	AS:i:118	nM:i:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

| Path | Role |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq`, `reads_2.fq` | Annotation, reference FASTA, and paired-end inputs decoded from `case.bin` (`c156471`) |
| `run.sh`, `observed/` | Execution script and recorded `run.log` plus patched-build comparisons |
| `fix.diff` | `rustar-aligner` patch (`patch -p1` on `32fbbc1`) moving forced extension into the stitcher |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, parameter-variant logs, and structured witness metadata |

## Build Matrix and Attribution

| STAR | rustar | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Aligned.out.sam` (4 records each: swapped primary/`HI` and `AS:i:117` vs `118`) |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Identical, modulo `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, modulo `-nan%` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, modulo `-nan%` (`Y10-2`) |

Comparison conventions follow [`../METHODS.md`](../METHODS.md).

- **Defect attribution:** Bug in `rustar-aligner` (`32fbbc1`).
- **Baseline correspondence:** Matches **`R2`** (candidate selection on `Local` scores) and **`R3`** (unforced inner 3' mate boundaries) in the 119-witness formal baseline (`DATAPOINTS.md`), adding a previously undocumented symptom: even when both aligners choose the exact same paired alignment (`c154616`), `rustar` emits the pre-extension `Local` score in `AS`.
- **Standalone patch check:** Applying [`fix.diff`](fix.diff) alone on `rustar` `32fbbc1` across all 107 witnesses removes `c156471`'s discrepancy; see [`../dedup/`](../dedup/).

## Affected Cells and Source Walkthrough

Five analyzed reproducers (`../results/analysed_reproducers.tsv`, listed in `cells.txt`: `c154616 c156471 c160980 c161220 c162962`, where `c160980` `r1` belongs to [`ALN-08`](../ALN-08/) and `c162962` `r0` belongs to [`ALN-12`](../ALN-12/)) illustrate every facet under `--alignEndsType EndToEnd`:

| Cell | Read | STAR 2.7.11b | `rustar_ref` | Divergence class |
|---|---|---|---|---|
| `c154616` | `r0` | `100M` / `100M`, `AS:i:194`, `nM:i:2` | Identical CIGAR and `nM`, `AS:i:195` | Stale `Local` `AS` |
| `c156471` | `r0` | `HI:1` `6M1I93M`+`25M` (118); `HI:2` `100M`+`25M` (117, `nM:3`) | `HI` swapped; `100M` pair gets `AS:i:118` | Order + `AS` |
| `c160980` | `r0` | `8M11908N30M113N62M` + `11M417N89M` (`AS:191`, `nM:1`) | `38M113N62M` + same mate (`AS:194`, `nM:7`) | Wrong candidate (`R2`) |
| `c161220` | `r0` | `NH:2`: `38M113N62M`+`22M` (102), `25M3487N13M113N62M`+`22M` (101) | `NH:1`, `AS:i:107` | Lost locus (`R2`) |
| `c161220` | `r1` | Unmapped (`"too many mismatches"`) | `78M417N22M` + `8S70M417N159M` (`AS:323`) | Inner soft clip (`R3`) |
| `c162962` | `r1` | `19M9594N81M` + `15M` (`AS:92`, `nM:10`) | Unmapped (`"too many mismatches"`) | Wrong candidate (`R2`) |

STAR enforces `alignEndsType` during stitching:
- Within `source/stitchWindowAligns.cpp` (L38–81), outer transcript ends extend with `P.alignEndsType.ext[imate][...]` (L44–46, L64–66) via the forced `+1 / -1` loop in `source/extendAlign.cpp` (L18–56) prior to transcript scoring.
- Across mate boundaries in `source/stitchAlignToTranscript.cpp` (L374–375, L389–392), inner 3' ends extend with `alignEndsType.ext[iFrag][1]`.
- Window gating (L221–250), deduplication, sorted insertion (L260–302), and reported `AS` (`trA.maxScore`) all consume that forced score.

Conversely, `rustar-aligner` defers forced extension:
- Inside `stitch_recurse` (`src/align/stitch.rs` L2591–2690), all four base-case `extend_alignment` calls pass `false`, so window gating, deduplication, and ordering (L2758–2821) run on `Local` scores.
- Mate-boundary extensions in `stitch_align_to_transcript` (L1231–1244, L1287–1303) likewise pass `false`.
- Only `finalize_transcript` (L1905–1909, L1933–2013) forces outer mate ends (`src/align/read_align.rs` L839–863 excludes inner ends), while `src/align/read_align.rs` L884 still computes paired `AS` as `wt.score + genomic_length_penalty(...)`—updating `nM` without subtracting forced-end mismatches from `AS`.

Concrete read examples confirm each step. On `c154616`, mate 1 mismatches at bases 1 and 2: `Local` extension stops at `3S97M` for `97 + 100 - 2 = 195`, and forcing those 3 bases (`+1 - 2`) yields STAR's `194`, whereas `rustar` emits `100M` with `AS:i:195`. Within `c160980` `r0`, `Local` winner `8S30M113N62M` (`194`) accrues 7 mismatches when forced to `38M`. By then, `rustar` has already discarded STAR's 11.9-kb upstream-spliced `AS:i:191` alternative at the window gate. Across `c161220` `r1`, mate 2's trailing 8 inner bases mismatch; STAR forces them and rejects the pair via `outFilterMismatchNmax`, while `rustar` leaves `8S` soft-clipped.

## Experimental Verification and Real-Data Impact

- **Patched build `e2e` (`evidence/class_e2e.tsv`, layering [`fix.diff`](fix.diff) onto `Y4-1`):** Passing `ext[imate][iEnd]` in `stitch_recurse` and `ext[iFrag][1]` across mate boundaries drops transcripts whose forced extension crosses a chromosome boundary. Under `e2e`, `c154616` matches STAR completely and `c156471` matches modulo `Y10-2`. Cells `c161220`, `c160980` `r0`, and `c162962` `r1` match modulo `Y10-5` mate order, leaving only [`ALN-08`](../ALN-08/) on `c160980` `r1` and [`ALN-12`](../ALN-12/) on `c162962` `r0`. Zero other cells change.
- **Alternative `--alignEndsType` modes (`evidence/variants.log`, section `ALN-11`):** Both `Extend5pOfRead1` and `Extend5pOfReads12` reproduce the `AS` and selection divergences on `c154616`, `c156471`, and `c160980` in `rustar_ref`, matching STAR under `e2e` modulo `ALN-08` and `Y10-5`. Choosing `Extend3pOfRead1` agrees in both builds on `c154616` and `c156471`. Stripping `--alignEndsType` (`evidence/default_variant.txt`) leaves only `Y10-5`, `R1`, and `ALN-09`.

Pipelines relying on `--alignEndsType EndToEnd` (small-RNA, ChIP-seq, ATAC-seq, variant calling) or `Extend5pOfRead1` (CAGE, 5'-end profiling) are directly affected. Every pair with a mismatch near a forced end receives an inflated `AS`. Reads whose `Local` winner diverges from their end-to-end winner change coordinates, lose multimapper loci, or retain illegal inner soft clips. Applying [`fix.diff`](fix.diff) renders the post-hoc forced pass in `finalize_transcript` redundant.
