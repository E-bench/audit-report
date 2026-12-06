# ALN-27 — Double Phred Offset Applied by STAR 2.7.11b in Stage 2 of BySJout

Combining `--outFilterType BySJout` with `--outQSconversionAdd 10` causes STAR 2.7.11b to add the quality-score offset twice to any read deferred across `BySJout` stages, whereas `rustar-aligner` (`32fbbc1`) applies the shift once. Absent from the 119-witness formal baseline, this newly uncovered bug is a genuine defect in **STAR 2.7.11b**; `rustar` behaves properly and requires no change.

While `BySJout` is standard in ENCODE pipelines, `--outQSconversionAdd` is mostly confined to legacy Illumina quality encodings; whenever both flags are active together, every read harboring a novel unannotated junction has its base qualities shifted twice. On witness `c149710`, unpatched `rustar` also diverges for unrelated reasons (`Y4-1` foremost), so isolating the quality-string difference requires first applying `../patches/ALL-rustar.diff`. Standalone verification of [`fix_star.diff`](fix_star.diff) on STAR 2.7.11b across all 107 witnesses ([`../dedup/`](../dedup/)) eliminates the defect.

## Two-Stage Quality Conversion Defect

Reproducer cell `c149710` (`cells.txt`, cataloged in `../results/analysed_reproducers.tsv`) runs `--outFilterType BySJout --outQSconversionAdd 10` on a read whose candidate alignments include an unannotated splice junction, holding the read during stage 1 of `BySJout` for re-processing in stage 2. Both aligners report the exact same `78M22S` mapping, yet their SAM `QUAL` strings diverge. Every input quality byte is `I` (ASCII `73`): `rustar` emits `S` (`83 = 73 + 10`), whereas STAR emits `]` (`93 = 73 + 2 * 10`).

Tracing both implementations shows where the second shift enters.

- **STAR 2.7.11b**: During initial ingestion in `source/readLoad.cpp` L71-81, `Qual[ii] += P.outQSconversionAdd` shifts each byte and clamps to `33..126`. When stage 1 defers a read (`source/ReadAlign_outputAlignments.cpp` L105-123), STAR writes the already-shifted `Qual0` buffer into the `BySJout` temporary file. Stage 2 then reloads that temporary file through `readLoad`, shifting every quality byte a second time. Reads emitted directly without deferral were absent from `c149710`, though code inspection confirms they undergo a single conversion.
- **rustar** (`32fbbc1` + `../patches/ALL-rustar.diff`): `src/io/fastq.rs` L160 applies the offset once during FASTQ parsing.

## Offset Sweep & STAR Patch

Varying `--outQSconversionAdd` on `c149710` (`evidence/logs/exp.txt`, section ALN-27) confirms exact doubling across positive and negative shifts:

| `--outQSconversionAdd` | STAR `QUAL` (Input `I` = 73) | rustar `QUAL` (Input `I` = 73) |
|---|---|---|
| `10` | `]` (`+20`) | `S` (`+10`) |
| `5` | `S` (`+10`) | `N` (`+5`) |
| `-3` | `C` (`-6`) | `F` (`-3`) |

Dropping `--outFilterType BySJout` yields identical output immediately. Suppressing conversion inside `readLoad` whenever `outFilterBySJoutStage==2` forms [`fix_star.diff`](fix_star.diff); compiled into `STAR_qs2`, STAR matches `rustar` across all three offset values.

## Observed Outputs & Reproduction

Run [`run.sh`](run.sh) with paths to both aligners:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are populated. Notice in the build matrix that patching `rustar` alone (`rustar_ALL2`) leaves the discrepancy open until `STAR_fix2` is used:

| STAR Binary | rustar Binary | Comparison |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: 1 record per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALLRS` | Differs: 1 record per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALL2` | Differs: 1 record per side in `Aligned.out.sam` |
| `STAR_fix2` | `rustar_ALL2` | Identical |

Here `_ref` denotes unmodified binaries, `rustar_ALLRS` carries the first 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` carries all 67 Rust patches, and `STAR_fix2` includes all 13 STAR patches. Standard exclusions—timings, `@PG`/`@CO`, mate order, `Log.final.out` `-nan%`, and dual-failure outputs—are detailed in [`../METHODS.md`](../METHODS.md).

Transcript recorded in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	0	chr1	14779	255	78M22S	*	0	0	CGACTGCCTCTCGAGATTCATGTGTAAAGTCGGTCAACTAACGGCATACTGGGATGGGCATCGTGCATAGTGGTCTTTAATTAGCACAAAAAGCACAGTT	]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]]
---
> r0	0	chr1	14779	255	78M22S	*	0	0	CGACTGCCTCTCGAGATTCATGTGTAAAGTCGGTCAACTAACGGCATACTGGGATGGGCATCGTGCATAGTGGTCTTTAATTAGCACAAAAAGCACAGTT	SSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSSS
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

| Entry | Purpose |
|---|---|
| `genome.fa`, `reads_1.fq` | Reference FASTA and single-end FASTQ reads (mate 1) |
| `run.sh` | Builds indices, runs both programs, and prints exit codes and diffs |
| `observed/` | Unmodified `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix_star.diff` | C++ patch (`patch -p1` on STAR 2.7.11b) |
| `case.bin`, `meta.json` | Decoded fuzzer seed and structured metadata for `c149710` |
| `evidence/` | Offset-sweep log (`evidence/logs/exp.txt`) |
