# ALN-13 — Score-Zero Window Transcripts Retained as `"too short"` Instead of Triggering STAR's `nW = 0` Reset

When every candidate transcript for a read finishes with alignment score `0`, STAR 2.7.11b leaves `trBest` pointing at `trInit`, resets `nW = 0`, and classifies the read as `"unmapped: other"` (`AS:i:0 nM:i:0 uT:A:0`). In `rustar-aligner` (`32fbbc1` + `ALL-rustar.diff`), the first score-`0` transcript becomes the best candidate, shifting the read to `"unmapped: too short"` (`uT:A:1`) with that candidate's mismatch count—or mapping it outright when filter thresholds allow score `0`. Within the 119-witness formal baseline, this bug matches **`Y9-4` variant (b)**.

- **Defect attribution:** Bug in `rustar-aligner` (`src/align/read_align.rs`).
- **Baseline correspondence:** Known mechanism **`Y9-4` variant (b)** in the 119-witness formal baseline, triggered here by `--alignEndsType EndToEnd` rather than extreme scoring penalties.
- **Visibility and standalone patch check:** On witness `c158527`, unmodified `rustar` also diverges due to earlier bugs (`Y4-1` / [`ALN-01`](../ALN-01/) foremost), so `ALN-13` emerges cleanly after applying `../patches/ALL-rustar.diff`. Built standalone on `32fbbc1 + ALL-rustar.diff` and evaluated across all 107 witnesses, [`fix.diff`](fix.diff) eliminates the discrepancy on `c158527` and also clears [`ALN-12`](../ALN-12/); see [`../dedup/`](../dedup/).

## Source-Level Mechanism

Under `--alignEndsType EndToEnd`, forcing read ends across heavy mismatch stretches drives raw alignment scores negative before clamping them at `0`. STAR handles score-`0` pools inside `source/ReadAlign_stitchPieces.cpp`:
- Line 265 initializes `trBest = trInit` (`maxScore = 0`, `gLength = 0`).
- Lines 328–330 replace `trBest` only when a window transcript achieves a strictly higher score, or ties in score with a strictly shorter `gLength`. Consequently, no score-`0` transcript ever displaces `trInit`.
- Lines 344–348 check `if (trBest->maxScore==0) { mapMarker=MARKER_NO_GOOD_WINDOW; nW=0; return; }`. Because `trBest->rLength` remains `0`, chimeric detection does not run, `source/ReadAlign_mappedFilter.cpp` (L5–7) records `"unmapped: other"` (`unmapType = 0`), and unmapped SAM records inherit `trInit`'s `AS:i:0 nM:i:0`.

Inside `rustar-aligner` (`32fbbc1` + `ALL-rustar.diff`, `src/align/read_align.rs`), score-`0` transcripts remain in the candidate pool. Both single-end selection (L511–524) and paired-end selection (L799–807) promote the first candidate regardless of score. Downstream read filters (L582–585 for single-end; L1350–1353 and L1426–1432 for pairs) then label the read `TooShort` (`uT:A:1`) and copy that candidate's mismatch total into `nM`. Worse, if filter minimums accept score `0` (`--scoreGenomicLengthLog2scale -10 --outFilterScoreMinOverLread 0 --outFilterMatchNminOverLread 0` on the `Y9-4` case `b` reproducer), `rustar_ALLRS` maps the read (`50M`, `AS:i:0`).

## Reproducing Witness `c158527` and Build Matrix

Run `./run.sh` from this directory:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution completes in seconds and writes `out/star/` and `out/rustar/`. With `--alignEndsType EndToEnd --outSAMunmapped Within`, STAR emits `nM:i:0 uT:A:0` (`100.00%` `"unmapped: other"`), whereas `rustar` emits `nM:i:37 uT:A:1` (`0.00%` `"unmapped: other"`), as recorded in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	77	*	0	0	*	*	0	0	T	I	NH:i:0	HI:i:0	AS:i:0	nM:i:0	uT:A:0
< r0	141	*	0	0	*	*	0	0	TTTTTTTTTTTTTTTTTTTTCAGGATCGAGCCAGGCTGGAAGCGTGTTGGTATCAATTGA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:0	nM:i:0	uT:A:0
---
> r0	77	*	0	0	*	*	0	0	T	I	NH:i:0	HI:i:0	AS:i:0	nM:i:37	uT:A:1
> r0	141	*	0	0	*	*	0	0	TTTTTTTTTTTTTTTTTTTTCAGGATCGAGCCAGGCTGGAAGCGTGTTGGTATCAATTGA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:0	nM:i:37	uT:A:1
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Build comparisons follow [`../METHODS.md`](../METHODS.md):

| STAR | rustar | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Aligned.out.sam` (2 lines) and `Log.final.out` (`unmapped: other` `100.00%` against `0.00%`) |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Differs in `Aligned.out.sam` (2 lines) and `Log.final.out` (`unmapped: other` `100.00%` against `0.00%`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, modulo `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, modulo `-nan%` (`Y10-2`) |

## Campaign Traces, Patch Checks, and Overlap-Merge Caveat

Two independent analyses traced and verified `ALN-13` across six analyzed reproducers (`../results/analysed_reproducers.tsv`):

1. **Five `EndToEnd` cases (`c008042 c153936 c158527 c338452 c341558`):** Four carry `--outSAMunmapped Within` (surfacing SAM tag differences directly), while `c008042` (`--outSAMmultNmax 0`) differs in `Log.final.out` unmapped counters; `--readQualityScoreBase` plays no role. Tracing `c158527` (`evidence/out/s03_trace.txt`) shows 3 windows and 6 finished transcripts, every one logging `FIN score=0` with `nMM` from `20` to `44`, followed by `FILTER unmapType=0 nW=0 nTr=0 best score=0 nMatch=0 nMM=0`. On build `c7` (`ALLRS` + [`fix.diff`](fix.diff)) and the full patch stack, `c008042` matches STAR completely, the other four match modulo `-nan%`, and the `Y9-4` case `b` reproducer matches modulo `-nan%` (`evidence/out/s05_exp.txt`).
2. **Paired boundary witness `c162962` `r0` (`evidence/logs/exp.txt`, section `ALN-13`):** Once [`ALN-11`](../ALN-11/) and [`ALN-12`](../ALN-12/) kill `r0`'s boundary alignment (`analysis parA/UNEXPLAINED.tsv`), `STAR_DBG` shows 2 windows where all transcripts finish at `FIN score=0` (`nMM` `11` to `91`), yielding `AS:i:0 nM:i:0 uT:A:0` in STAR against `AS:i:0 nM:i:87 uT:A:1` in `rustar`. Build `y94b` (`evidence/logs/all_y94b_normq.txt`) brings `c162962` into complete agreement—both with and without `--outSAMunmapped Within`—while leaving every other cell unchanged.

### Caveat on Paired-End `--peOverlapNbasesMin` Merging
[`fix.diff`](fix.diff) returns unmapped `Other` with `BestTr::default()` and skips chimeric detection whenever the maximum score does not exceed `0`. Its single-end logic is exact, but for paired-end overlap merging (`--peOverlapNbasesMin`), neither the round-1 `alignA` patch (which checked `score <= 0` *after* merging) nor this directory's `fix.diff` (which returns *before* merging) matches STAR. In STAR (`source/ReadAlign_peOverlapMergeMap.cpp` L11–71), the `maxScore == 0` guard fires only during the unmerged pair pass (`stitchPieces`), still maps the merged read afterward, and never re-applies `maxScore == 0` to converted merged transcripts.

Testing 21 synthetic pairs whose mates overlap across a mismatching stretch (`evidence/scripts/mkreads.py` on `c162962`'s genome with `--alignEndsType EndToEnd --peOverlapNbasesMin 10 --outSAMunmapped Within`; `evidence/logs/dup_compare2.txt`) confirms the distinction. STAR marks all 21 `"too short"` (6 carrying negative `AS` from `-2` down to `-42`). Round-1 `alignA` (`ALN-13 + ALN-44`) mislabels those 6 as `"other"` with `AS:i:0`, whereas [`fix.diff`](fix.diff) alone gets the category right while leaving unpatched `AS`/`nM` discrepancies on 7 pairs. Rewriting the paired test in `ALL-resalignB-onA.diff`—dropping pairs, single mates, and chimeric windows from a zero-score pair pass while returning `"other"` only if overlap-merge produces no replacement—matches STAR across all 21 pairs, so [`fix.diff`](fix.diff) here should not be used standalone when `--peOverlapNbasesMin` is active.

## Bundled Files

| Path | Description |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq`, `reads_2.fq` | Annotation, reference FASTA, and paired-end reads decoded from `case.bin` (`c158527`) |
| `run.sh`, `observed/` | Execution harness and captured `run.log` plus patched-build logs |
| `fix.diff` | `rustar-aligner` patch (`patch -p1` on `32fbbc1` after `../patches/ALL-rustar.diff`) |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, trace/merge experiment logs, and structured metadata |
