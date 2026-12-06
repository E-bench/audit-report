# ALN-46 — Quality Scores Shifted by `-31` in `rustar-aligner` Under `--readQualityScoreBase 64`

Passing `--readQualityScoreBase 64` causes `rustar-aligner` (`32fbbc1`) to subtract `31` from every output quality byte—normalizing legacy Phred+64 input to Phred+33—whereas STAR 2.7.11b copies raw FASTQ quality strings verbatim unless `--outQSconversionAdd` is specified. Within the 119-witness formal baseline, this behavior matches **Y15-2**. Standard Phred+33 output is defensible. Still, `DIVERGENCE.md` leaves it undocumented.

## Code Comparison & Parameter Sweeps

Single-end cells `c152298` and `c337078` (`../results/analysed_reproducers.tsv`, both in world `w0` carrying the identical read) trigger the shift whenever `--readQualityScoreBase 64` is supplied. Alignment coordinates match. CIGAR strings and tags match too. Yet STAR prints `IIII...` (ASCII `73`) while the Rust port writes `****...` (`73 - 31 = 42 = '*'`), meaning legacy Illumina 1.3–1.7 FASTQ datasets aligned with `--readQualityScoreBase 64` diverge on every SAM `QUAL` column.

- **STAR (`source/readLoad.cpp` L71–81, `source/SoloFeature_statsOutput.cpp` L18, L31):** copies quality bytes unaltered unless `--outQSconversionAdd` shifts them; `readQualityScoreBase` feeds only STARsolo Q30 summary statistics.
- **Rust port (`src/io/fastq.rs` L150–156, L223–231):** sets `self.qual_shift = (33 - base) + params.out_qs_conversion_add` and adds that offset to every read byte.

Testing alternative values (`evidence/logs/exp1.log`) confirms two behaviors:
1. With `--readQualityScoreBase 33`, outputs match byte-for-byte.
2. With `--readQualityScoreBase 40`, STAR accepts the value and leaves qualities untouched, whereas `rustar-aligner` exits with status `2` (`"unsupported --readQualityScoreBase 40; expected 33 or 64"`), a minor newly noted CLI validation gap in the **F12** family.

Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) removes the `(33 - base)` term. Compiled standalone on `32fbbc1` (build `SB13` in `evidence/results.tsv`) and run across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) brings both `c152298` and `c337078` into exact parity with STAR while leaving every other cell unchanged. Maintainers may either adopt [`fix.diff`](fix.diff) or document the automatic Phred+33 conversion.

## Reproduction & Build Matrix

Run `./run.sh` to generate indices and align `reads_1.fq` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Path | Description |
|---|---|
| `genome.fa`, `reads_1.fq`, `case.bin` | Reference sequence, single-end FASTQ read, and source fuzzing input |
| `run.sh`, `fix.diff` | Reproduction runner and `rustar 32fbbc1` patch |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched comparison logs, experiment logs, and JSON summary |

| STAR Binary | rustar Binary | Comparison (`c152298`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | `Aligned.out.sam` differs: 1 STAR-only, 1 rustar-only |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, 43 patches) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical |

Logs, wall times, `@PG`/`@CO`, `-nan%`, mate order, and dual failures are excluded. Captured `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	0	chr1	17216	255	100M	*	0	0	CCAAACTAGGGGAATTCCATAAACGTATGATAAAGCTGGACGATCGTTCAGGAAGTTTGAGTCTCAAGATTGTTCGAACTCTGTTCACCCGGCGCTGTGA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
---
> r0	0	chr1	17216	255	100M	*	0	0	CCAAACTAGGGGAATTCCATAAACGTATGATAAAGCTGGACGATCGTTCAGGAAGTTTGAGTCTCAAGATTGTTCGAACTCTGTTCACCCGGCGCTGTGA	**************************************************************************************
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```
