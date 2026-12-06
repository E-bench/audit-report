# ALN-12 — Chromosome Boundary Tested Before Mate Spacer During Forced Extension Kills Valid Edge Alignments in STAR

Inside STAR 2.7.11b's forced end-extension loop, the genome-boundary abort (`(gStart+iG)==(uint)(-1) || G[iG]==5`) executes before the paired-end mate-spacer check (`R[iS]==MARK_FRAG_SPACER_BASE`). When mate 2 begins at position `1` of the first chromosome (`chr1:1`) with its spacer-facing 3' end forced by `--alignEndsType EndToEnd`, STAR inspects genome offset `-1` opposite the spacer and destroys the alignment—whereas `rustar-aligner` (`32fbbc1`) checks the spacer first and retains the valid hit.

## Baseline Correspondence and Attribution

- **Defect attribution:** Defect in STAR 2.7.11b (`source/extendAlign.cpp`); `rustar-aligner`'s alignment is biologically sound because zero read bases cross the chromosome boundary.
- **Formal baseline status:** Matches **`H1`** in the 119-witness formal baseline (`DATAPOINTS.md`), uncovered here in mirror orientation (`H1` showed mate 1 ending on a chromosome's final base; witness `c162962` `r0` shows mate 2 starting on `chr1:1`).
- **Co-occurring bugs and standalone patch behavior:** Witness `c162962` also triggers [`ALN-09`](../ALN-09/), [`ALN-11`](../ALN-11/) (on `r1`), and [`ALN-13`](../ALN-13/). Because [`fix.diff`](fix.diff) modifies only the forced branch of `extend_alignment` (reached inside stitching only after [`ALN-11`](../ALN-11/) is applied), building [`fix.diff`](fix.diff) alone on `rustar` `32fbbc1` across all 107 witnesses does **not** clear `c162962`'s diff, whereas [`ALN-13`](../ALN-13/)'s patch on `ALL-rustar.diff` removes the residual unmapped-category mismatch (see [`../dedup/`](../dedup/)).

## Observed Behavior and `run.sh` Harness

Run the witness from this directory:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are written. On `c162962` (2 pairs: `r0` has a 1-nt mate 1 and 121-nt mate 2 starting at `chr1:1`; `r1` is governed by [`ALN-11`](../ALN-11/)), unmodified STAR leaves `r0` unmapped (`"unmapped: other"`, `50.00%`) while mapping `r1`, whereas `rustar_ref` maps `r0`'s mate 2 (`153 chr1:1 108M18344N13M`, plus `101` from [`ALN-09`](../ALN-09/)) while dropping `r1` (`observed/run.log`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r1	99	chr1	2356	255	19M9594N81M	=	12150	9809	ATCGGTAACGCTGAGAGCGGCTCACGGATAGTTTTTAGCTGATCCTAGTGAGCCTGCCCAGGTGTTATGCCCTCTACATAAAACACGGATGATGACCAGA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r1	147	chr1	12150	255	15M	=	2356	-9809	ACGTATTCCGCTTGC	IIIIIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:92	nM:i:10
---
> r0	101	*	0	0	*	chr1	1	0	C	I	NH:i:0	HI:i:0	AS:i:105	nM:i:6	uT:A:4
> r0	153	chr1	1	255	108M18344N13M	*	0	0	CTTCTGTAAATGACGCGCCCCGGTCTTGTCACATCCCCACTTCACGGGGTTAAGTGCTTGCAGCAGAACGCGGTAATCACATATCTATCATACCCAACCAAGATATTTAGACAGACACCCA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
1c1
< chr1	2375	11968	1	1	0	1	0	19
---
> chr1	109	18452	1	1	0	1	0	13
```

Across reference and patched builds ([`../METHODS.md`](../METHODS.md)):

| STAR | rustar | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Aligned.out.sam` (2 lines each), `Log.final.out` (`unmapped: other` `50.00%` vs `0.00%`), and `SJ.out.tab` |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Differs in `Log.final.out`: `% of reads unmapped: other` `50.00%` (STAR) against `0.00%` (`rustar`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical |

## Source Inspection and Experimental Checks

STAR concatenates paired-end reads internally as `mate1 | spacer | RC(mate2)`:
- Within `source/stitchWindowAligns.cpp` (L42–57), leftward transcript extension runs whenever `trA.rStart > 0`—which always holds for mate 2 in the combined buffer, making the spacer base the very first read position inspected left of mate 2.
- Inside `source/extendAlign.cpp` (L21–33), line 25 evaluates `if ((gStart+iG)==(uint)(-1) || G[iG]==5)` (`maxScore = -999999999; return;`) ahead of line 33's `if (R[iS]==MARK_FRAG_SPACER_BASE) break;`.
- Clamping `Score = max(0, Score)` at `source/stitchWindowAligns.cpp` (L221–225) leaves `trBest->maxScore == 0`, which `source/ReadAlign_stitchPieces.cpp` (L344–348) converts into `nW = 0` (`"unmapped: other"`).

In `rustar-aligner` (`src/align/stitch.rs` L249–298, forced branch of `extend_alignment`), the spacer guard at L265–268 runs ahead of the genome-boundary checks at L270–296. Extension stops cleanly at length `0`. Consequently, `rustar` retains `153 chr1:1 108M18344N13M` (`NH:i:1`, `AS:i:105`, `nM:i:6`).

Three experiments on `c162962` (`../results/analysed_reproducers.tsv`, `cells.txt`) establish each link:
1. **Build `e2e` ([`ALN-11`](../ALN-11/) patch alone):** Read `r1` now agrees with STAR, whereas `r0` continues to map only in `rustar`.
2. **Build `e2eh1` (`fix.diff` layered onto `ALN-11`):** Moving the spacer check past the genome-boundary check leaves `r0` unmapped in both aligners, making `Aligned.out.sam` and `SJ.out.tab` identical. Only `Log.final.out` still diverges (`"unmapped: other"` in STAR against `"too short"` in `rustar`). Adding `--outSAMunmapped Within` (`evidence/extra.log`, build `allb`) yields `uT:A:0 AS:i:0 nM:i:0` against `uT:A:1 AS:i:0 nM:i:87`, which is `Y9-4` variant `b` ([`ALN-13`](../ALN-13/)).
3. **Sweeping `--alignEndsType` (`evidence/variants.log`, section `ALN-11`, cell `c162962`):** Mate 2's spacer-facing boundary is its 3' end (`ext[1][1]`), which only `EndToEnd` forces. Under `Extend5pOfRead1`, `Extend5pOfReads12`, and `Extend3pOfRead1`, STAR maps `r0` as a single-mate alignment cleanly.

Real-data exposure stays low. Only `--alignEndsType EndToEnd` paired-end runs where a read lands flush against base `1` or the final base of a contig, amplicon, or transcript reference hit this path. Maintainers targeting strict STAR compatibility can apply [`fix.diff`](fix.diff) alongside [`ALN-11`](../ALN-11/).

## Witness Contents

| File | Description |
|---|---|
| `genome.fa`, `reads_1.fq`, `reads_2.fq` | Reference FASTA and paired-end inputs decoded from `case.bin` (`c162962`) |
| `run.sh`, `observed/` | Execution harness and captured `run.log` plus patched-build logs |
| `fix.diff` | Compatibility patch (`patch -p1` on `rustar` `32fbbc1`) matching STAR's boundary-before-spacer order |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, variant logs, and structured witness metadata |
