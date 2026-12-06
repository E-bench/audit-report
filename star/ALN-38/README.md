# ALN-38 — Premature Single-End Multimapper Selection on Overlap-Merged Reads

During `--peOverlapNbasesMin` processing, `rustar-aligner` (`32fbbc1`) filters and reorders single-end transcripts of the merged read before converting them back into paired alignments. Fault lies squarely with the Rust port. While the 119-witness formal baseline already recorded this `src/align/read_align.rs` mechanism under **Y14-3** for dropping secondary loci (`NH` 2 vs 1), two distinct downstream symptoms surface here. First, multimapping pairs emerge with inverted `HI` ordering. Second, interacting with [ALN-43](../ALN-43/), unmapped reads shift between `"too short"` and `"other"`.

## Trigger Conditions & Co-Occurring Defects

Whenever `--peOverlapNbasesMin` exceeds zero and mates overlap by at least that threshold, the defect activates if the merged read yields multiple window transcripts or if its top-scoring merged transcript fails pair conversion. Two analyzed cells in `../results/analysed_reproducers.tsv` demonstrate these paths (`c142098` at `peOverlapNbasesMin = 1`, bundled here as the witness, and `c008092` at `peOverlapNbasesMin = 5`):
- In `c142098` (two 5/10 bp mates mapping to `chr1` and `chrM`), upstream STAR outputs the secondary `chr1` pair first (`HI:1`, flags `353/401`) followed by the primary `chrM` pair (`HI:2`, flags `161/81`). Instead, the Rust port outputs `chrM` first (`HI:1`, primary) and `chr1` second (`HI:2`). Companion bugs [ALN-39](../ALN-39/) (`AS` 10/11 vs 9/10) and [ALN-40](../ALN-40/) (proper-pair bit `0x2`) also affect `c142098`.
- For read `r0` of `c008092` (164 bp mate 1 ending in poly-A, 51 bp poly-T mate 2), both tools leave the pair unmapped. However, C++ STAR logs it as `"too short"` (`uT:A:1`, `AS:i:67` with `--outSAMunmapped Within`), whereas `rustar-aligner` logs `"other"` (`uT:A:0`, `AS:i:0`).

On real sequencing runs using `--peOverlapNbasesMin`, multimapping merged fragments receive renumbered `HI` indices. Summary counts in `Log.final.out` likewise shift between `"too short"` and `"other"`.

## Code Comparison & Mechanism

Upstream C++ defers multimapper pruning until pair reconstruction finishes:
1. Inside `source/ReadAlign_peOverlapMergeMap.cpp` (L30–39), `peMergeRA->mapOneRead()` maps the merged sequence without invoking `multMapSelect`.
2. Next, `ReadAlign::peOverlapSEtoPE` (L266–305) walks every window and transcript in window order, converts each candidate (L282), skips unconverted entries (L283–284), recomputes paired scores (L286), assigns `trBest` to the highest-scoring converted pair (L294–297), and unconditionally overwrites the normal paired-pass result (L53).
3. Finally, `source/ReadAlign_oneRead.cpp` (L87–91) executes `multMapSelect()` and `mappedFilter()` on those rebuilt pairs.

By contrast, `src/align/read_align.rs` (L1084–1085) routes the merged read through `align_read_inner(..., mapped_filter=false)`, which still enforces the single-end score-range cutoff (L526–531) and calls `mult_map_order` (L553–559; L65–66 moves the primary hit to position zero). Lines 1086–1122 then convert only the surviving transcripts in that mutated order, retaining the normal paired alignment whenever `converted` is empty (`if !converted.is_empty()`).

Consequently, `mult_map_order` hoists `chrM` ahead of the earlier `chr1` window in `c142098`. Meanwhile, in `c008092` `r0` (`STAR_DBG`), normal paired mapping hits `MARKER_TOO_MANY_ANCHORS_PER_WINDOW` (`nW=0`, corresponding to `"other"`). Merging produces a score-67 alignment confined entirely inside mate 1; upstream converts that hit into a single-mate `trBest` that `mappedFilter` rejects as `"too short"`. Because `rustar-aligner` prunes all lower-scoring merged candidates during single-end selection and then fails to convert the sole surviving score-67 transcript ([ALN-43](../ALN-43/)), `converted` stays empty and the `"other"` fallback survives.

## Patch Verification & Experimental Evidence

Setting `--peOverlapNbasesMin 0` makes both cells match across SAM records and unmapped categories (`evidence/logs/exp1.log`). Applying [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`, matching the fix proposed in `Y14-3`) skips single-end score-range pruning and `mult_map_order` for merged reads so all window transcripts stay in window order. Because [ALN-39](../ALN-39/) and [ALN-40](../ALN-40/) still touch the same four SAM lines of `c142098`, compiling [`fix.diff`](fix.diff) alone on `32fbbc1` across the 107 witnesses ([`../dedup/`](../dedup/)) does not clear `c142098` by itself.

Detailed ablation runs (`evidence/results.tsv`, `evidence/logs/all_<build>.txt`; methodology in [`../METHODS.md`](../METHODS.md)) confirm each layer:

| Test Build | `c142098` Behavior | `c008092` Behavior |
|---|---|---|
| `SB7a` (`fix.diff` alone) | Pair order and `HI` match STAR (`chr1` `HI:1`, `chrM` `HI:2`); `AS` (`9/10`) and flags remain rustar's | Unmapped category becomes `"too short"` like STAR; `Log.final.out` differs only on deletion stats ([ALN-41](../ALN-41/)) |
| `SB7b` ([ALN-39](../ALN-39/) alone) | `AS` matches STAR (`10/11`), but `chrM` stays first | Unchanged (`"other"`) |
| `SB79` (ALN-38 + [ALN-39](../ALN-39/) + [ALN-40](../ALN-40/)) | Matches STAR apart from `chrM` mate order (`Y10-5`) and `-nan%` (`Y10-2`) | Matches STAR apart from [ALN-41](../ALN-41/) |

No other analyzed cell changes under `SB7a`. Enabling `--outSAMunmapped Within` on `c008092` `r0` still leaves `AS:i:13` vs `67` on the unmapped lines ([ALN-43](../ALN-43/)).

## Running This Witness & Observed Output

Execute `./run.sh` to index `genome.fa` with `annotation.gtf` and align `reads_1.fq` / `reads_2.fq` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Directory Entry | Role |
|---|---|
| `genome.fa`, `annotation.gtf`, `reads_1.fq`, `reads_2.fq` | Reference FASTA, GTF annotation, and paired FASTQ inputs decoded from `case.bin` |
| `run.sh`, `fix.diff` | Reproduction script and standalone `32fbbc1` Rust patch |
| `observed/`, `evidence/`, `meta.json` | Captured `run.log` / patched build logs, experiment tables, and structured metadata |

| STAR Build | rustar Build | Comparison Summary |
|---|---|---|
| `STAR_ref` | `rustar_ref` | `Aligned.out.sam` differs (4 STAR-only, 4 rustar-only) |
| `STAR_ref` | `rustar_ALLRS` (43 patches, `../patches/ALL-rustar.diff`) | Matches aside from `Log.final.out` `-nan%` (`Y10-2`) and mate order (`Y10-5`) |
| `STAR_ref` | `rustar_ALL2` (67 rustar patches) | Matches aside from `Y10-2` and `Y10-5` |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Matches aside from `Y10-2` and `Y10-5` |

Baseline `observed/run.log` (excluding timings, `@PG`/`@CO`, `-nan%`, mate order, and dual-failure outputs):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,4c1,4
< r0	353	chr1	450	3	5M5S	=	446	1	TGGGGGTATG	IIIIIIIIII	NH:i:2	HI:i:1	AS:i:10	nM:i:0
< r0	401	chr1	446	3	5M	=	450	-1	CGACT	IIIII	NH:i:2	HI:i:1	AS:i:10	nM:i:0
< r0	161	chrM	951	3	1M4S	=	942	1	AGTCG	IIIII	NH:i:2	HI:i:2	AS:i:11	nM:i:0
< r0	81	chrM	942	3	10M	=	951	-1	CATACCCCCA	IIIIIIIIII	NH:i:2	HI:i:2	AS:i:11	nM:i:0
---
> r0	83	chrM	942	3	10M	=	951	-1	CATACCCCCA	IIIIIIIIII	NH:i:2	HI:i:1	AS:i:10	nM:i:0
> r0	163	chrM	951	3	1M4S	=	942	1	AGTCG	IIIII	NH:i:2	HI:i:1	AS:i:10	nM:i:0
> r0	355	chr1	450	3	5M5S	=	446	1	TGGGGGTATG	IIIIIIIIII	NH:i:2	HI:i:2	AS:i:9	nM:i:0
> r0	403	chr1	446	3	5M	=	450	-1	CGACT	IIIII	NH:i:2	HI:i:2	AS:i:9	nM:i:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```
