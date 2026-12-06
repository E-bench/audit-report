# ALN-40 — Proper-Pair Flag `0x2` Cleared by STAR SAM Output on Protruding Mates

For paired alignments whose mates protrude past one another after `--peOverlapNbasesMin` merging, STAR 2.7.11b clears the `0x2` proper-pair bit in text SAM while setting it in BAM, whereas `rustar-aligner` (`32fbbc1`) sets `0x2` consistently across both formats. Within the 119-witness formal baseline, this matches the flag mechanism of **F7**. Because upstream contradicts its own BAM writer, the discrepancy stems from a STAR SAM-vs-BAM inconsistency rather than a defect in `rustar-aligner`.

## Observed Divergence (`c141816`)

Without `--peOverlapNbasesMin`, protruding mate geometries never reach output because `stitchWindowAligns.cpp` (L191–194) discards them during stitching. Once `--peOverlapNbasesMin 1` enables overlap merging (`c141816`, `c142451`, `c142150`, and `c142098` in `../results/analysed_reproducers.tsv`), text SAM records show FLAG `97/145` (or `353/401`, `161/81`) from C++ STAR versus `99/147` (`355/403`, `163/83`) from the Rust port. Every other field agrees once [ALN-39](../ALN-39/) is applied.

In `observed/run.log` (`c141816`, forward mate 1 `1M` at `12694`, reverse mate 2 `100M` at `12672`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	97	chr1	12694	255	1M	=	12672	78	T	I	NH:i:1	HI:i:1	AS:i:99	nM:i:0
< r0	145	chr1	12672	255	100M	=	12694	-78	GAAGCCGCCGGACAAGGAAGGATTACCTTCCAGGCAACGCTGTAGATTGTTGCTCTTCATCGAGCTAGGACGTTCAGATGATTGAGATGCCTATTCTAGC	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
---
> r0	99	chr1	12694	255	1M	=	12672	78	T	I	NH:i:1	HI:i:1	AS:i:99	nM:i:0
> r0	147	chr1	12672	255	100M	=	12694	-78	GAAGCCGCCGGACAAGGAAGGATTACCTTCCAGGCAACGCTGTAGATTGTTGCTCTTCATCGAGCTAGGACGTTCAGATGATTGAGATGCCTATTCTAGC	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

| STAR Binary | rustar Binary | Comparison Outcome |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | `Aligned.out.sam` differs: 2 STAR-only lines, 2 rustar-only lines |
| `STAR_ref` | `rustar_ALLRS` (first 43 patches, `../patches/ALL-rustar.diff`) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical |

Comparisons omit log files, runtimes, `@PG`/`@CO` lines, `Log.final.out` `-nan%` strings, mate record order, and dual-failure runs (see [`../METHODS.md`](../METHODS.md)).

## Source Implementation & Compatibility Patch

Specifically, the `0x2` bit drops in upstream text SAM whenever the transcript-first mate (mate 1 if forward, otherwise mate 2) starts right of its partner's start by more than its own left soft clip, or ends right of its partner's end by more than that partner's right soft clip:
- **STAR SAM (`source/ReadAlign_outputTranscriptSAM.cpp` L79–84):** adds `0x2` only when `P.alignEndsProtrude.concordantPair || ((exons[0][EX_G] <= exons[iExMate+1][EX_G]+exons[0][EX_R]) && (exons[iExMate][EX_G]+exons[iExMate][EX_L] <= exons[nExons-1][EX_G]+Lread-exons[nExons-1][EX_R]))`. Unless `--alignEndsProtrude N ConcordantPair` is supplied with `N > 0`, `concordantPair` remains `false` (`source/Parameters.cpp` L1084–1097).
- **STAR BAM (`source/ReadAlign_alignBAM.cpp` L187–193):** unconditionally sets `0x2` on every paired alignment.
- **Rust port (`src/align/read_align.rs` L1467–1487, `check_proper_pair`):** tests only the `alignMatesGapMax` span bound (`true` when `0`), called for merged pairs at L1105.

On short-insert sequencing libraries processed with `--peOverlapNbasesMin` and text SAM output, every protruding pair flips `0x2`, altering `"properly paired"` totals in `samtools flagstat` and downstream `-f 2` filters.

Applying [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) adds STAR's two coordinate inequalities to `check_proper_pair`. Compiled standalone on `32fbbc1` (build `SB9` in `evidence/results.tsv`) and evaluated across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) makes `c141816` match STAR completely and aligns FLAG values across `c142451`, `c142150`, and `c142098` (which also require [ALN-39](../ALN-39/) and [ALN-38](../ALN-38/)). No cell lacking `--peOverlapNbasesMin` loses `0x2`. Because [`fix.diff`](fix.diff) applies the check to both SAM and BAM, preserving STAR's BAM behavior requires restricting the check to the text SAM writer.

## Directory Contents & Reproduction

Invoke `run.sh` to build indices and align into `out/star/` and `out/rustar/` in a few seconds:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| File / Folder | Contents |
|---|---|
| `genome.fa`, `reads_1.fq`, `reads_2.fq` | Reference sequence and mate FASTQ files decoded from `case.bin` |
| `run.sh`, `fix.diff` | Driver script and `rustar 32fbbc1` patch |
| `observed/`, `evidence/`, `meta.json` | Saved `run.log` + patched build logs, experimental tables, and witness metadata |
