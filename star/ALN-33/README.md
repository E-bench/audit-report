# ALN-33 — Quality Strings Stripped from Unmapped SAM Records Under --outSAMmode NoQS

Passing `--outSAMmode NoQS` alongside `--outSAMunmapped Within` (or `Within KeepPairs`) exposes an internal inconsistency in STAR 2.7.11b: STAR replaces `QUAL` with `*` on mapped SAM records and across all BAM records, yet preserves raw FASTQ `Qual0` on unmapped SAM records, whereas `rustar-aligner` (`32fbbc1`) writes `*` uniformly across SAM and BAM. Within the 119-witness formal baseline, this matches known mechanism `F9` (whose initial campaign lacked a single testcase combining both flags).

Here STAR 2.7.11b is inconsistent between its SAM and BAM writers, while `rustar` follows STAR's BAM convention consistently. Because unpatched `rustar` (`rustar_ref`) also differs on witness `c337928` due to earlier bugs (`Y4-1` foremost), isolating the `QUAL` field discrepancy requires first applying `../patches/ALL-rustar.diff`. Standalone testing of [`fix.diff`](fix.diff) on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses ([`../dedup/`](../dedup/)) aligns SAM output with STAR.

## Witness Output & Build Matrix

Run [`run.sh`](run.sh) to build genome indices and align witness `c337928`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs are written to `out/star/` and `out/rustar/` in seconds. Recorded trace in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	4	*	0	0	*	*	0	0	TTTCTCACTGCGGCTTTGCGAAGAGAAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:25	nM:i:0	uT:A:1
---
> r0	4	*	0	0	*	*	0	0	TTTCTCACTGCGGCTTTGCGAAGAGAAAAAAAAAAAAAAAAAAAA	*	NH:i:0	HI:i:0	AS:i:0	nM:i:0	uT:A:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

| STAR Build | rustar Build | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: 1 record per side in `Aligned.out.sam`; `Log.final.out` `% of reads unmapped: other` is `0.00%` vs `100.00%` |
| `STAR_ref` | `rustar_ALLRS` | Differs: 1 record per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |

Upstream binaries carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust fixes, and `STAR_fix2` applies all 13 C++ fixes. Ignored diff items—timings, `@PG`/`@CO`, mate record order, `Log.final.out` `-nan%`, and dual-failure outputs—follow [`../METHODS.md`](../METHODS.md).

## SAM vs. BAM Writer Asymmetry

Nine reproducer cells (`cells.txt`, from `../results/analysed_reproducers.tsv`) combine `--outSAMmode NoQS` with `--outSAMunmapped Within` (companion flags `alignEndsType`, `winBinNbits`, `seedSearchLmax`, and `clip3pNbases` simply leave the read unmapped). On seven cells (`c151008 c153051 c153431 c153471 c335624 c337624 c337928`), `QUAL` is the sole difference apart from `-nan%`—for instance, on `c335624` STAR writes `IIIIIIIIII` while `rustar` writes `*` on `r0 4 * ...`, whereas mapped records carry `*` in both tools. Two remaining cells carry a second bug alongside this one: `c153406` (`ALN-23`) and `c153921` (`ALN-44`).

In STAR (`source/ReadAlign_outputTranscriptSAM.cpp`), the unmapped branch at L43 prints `Qual0` whenever input is FASTQ, whereas the mapped branch at L234-238 prints `*` under `NoQS`. By contrast, STAR's BAM writer (`source/ReadAlign_alignBAM.cpp` L594) omits quality scores on every record. Inside `rustar` (`32fbbc1` + `ALL-rustar.diff`), `NoQsWriter` (`src/lib.rs` L213-226) clears the quality field unconditionally, and L1023-1026 installs that wrapper for every output format.

## Decorator Patch & Verification

Updating `NoQsWriter` in [`fix.diff`](fix.diff) (`src/lib.rs`) so SAM output leaves records carrying flag `0x4` untouched—while keeping BAM output unchanged—restores parity.

- In build `c5` (`ALLRS` + `fix.diff`), all 7 `QUAL`-only cells agree with STAR apart from `-nan%`. Full-patch builds `RB` / `RC` bring all 9 cells into agreement apart from `-nan%`.
- Re-running the baseline `F9` reproducer (`../../../F9` with `--outSAMunmapped Within --outSAMmode NoQS`) diverges under `ALLRS` and agrees apart from `-nan%` when patched.
- On half-mapped pair `c158527` (`--outSAMunmapped Within --outSAMmode NoQS`, `evidence/out/s05_exp.txt`, `C5_half`), STAR emits `*` on the mapped mate and full qualities on the unmapped mate. Patched `rustar` matches identically. BAM output was not re-tested here (`F9` already documented that neither binary writes qualities in BAM).

| File | Contents |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF annotation and genome FASTA |
| `reads_1.fq` | Single-end FASTQ reads (mate 1) |
| `run.sh` | Builds indices, runs alignment, and prints exit codes plus diffs |
| `observed/` | Baseline `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | `NoQsWriter` SAM unmapped-record exemption (`patch -p1` on `32fbbc1` after `../patches/ALL-rustar.diff`) |
| `case.bin`, `meta.json` | Binary fuzz input and structured metadata for `c337928` |
| `evidence/` | Supporting experiment directory |
