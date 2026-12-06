# GTF-16 — Truncated GTF Exon Lines Reuse Uninitialized Coordinates and Strand in STAR

Absent from the 119-witness formal baseline (as well as `DATAPOINTS.md` and `DIVERGENCE.md`), this witness exposes undefined behavior in STAR 2.7.11b during GTF parsing. When an exon record terminates before its start, end, or strand column, STAR reads uninitialized stack variables instead of discarding the truncated line, which under standard compiler code generation leaves behind values from the preceding exon record. `rustar-aligner` (`32fbbc1`) skips incomplete rows cleanly. No phantom transcripts appear.

Witness input `c387722` supplies a fuzzed annotation (`raw.gtf`) that also triggers [`GTF-01`](../GTF-01/), [`GTF-03`](../GTF-03/), and [`GTF-05`](../GTF-05/). Applying [`fix.diff`](fix.diff) alone to `rustar-aligner` `32fbbc1` across all 107 witnesses eliminates the index discrepancy here and simultaneously resolves `GTF-01` through `GTF-15`. Conversely, standalone patches for [`GTF-01`](../GTF-01/), [`GTF-02`](../GTF-02/), [`GTF-03`](../GTF-03/), [`GTF-04`](../GTF-04/), [`GTF-05`](../GTF-05/), [`GTF-06`](../GTF-06/), [`GTF-07`](../GTF-07/), [`GTF-08`](../GTF-08/), [`GTF-09`](../GTF-09/), [`GTF-10`](../GTF-10/), [`GTF-11`](../GTF-11/), [`GTF-12`](../GTF-12/), [`GTF-13`](../GTF-13/), and [`GTF-14`](../GTF-14/) each remove this witness's diff too; see [`../dedup/`](../dedup/).

## Source Mechanism and Parser Comparison

Inside `source/GTF.cpp` (L82–84), STAR parses exon coordinates and orientation inside its line loop without zeroing local storage or checking stream state:

```cpp
uint64 ex1,ex2; char str1;
oneLineStream >> ex1 >> ex2 >> ddd2 >> str1 >> ddd2;
```

Once input reaches end-of-line early, the C++ `>>` sentry fails and leaves its target variable untouched. Because `ex1`, `ex2`, and `str1` sit in loop-local stack slots without initializers, they preserve whatever values the previous exon iteration wrote. Non-digit numeric tokens behave differently. Given `4t`, stream extraction runs and stores `0`, turning `4t` into start `4` and end `0`. Meanwhile, `rustar-aligner` checks field counts in `src/junction/gtf.rs` (L110–115) and drops rows with too few columns.

In primary reproducer `c387722` (drawn from `../results/analysed_reproducers.tsv`), line 3 consists solely of `chr1\tf\texon` (bytes `63 68 72 31 09 66 09 65 78 6f 6e`) right after a valid exon. STAR fabricates a third exon copying line 2's interval and orientation: transcript `tr_chr1_806_925_2`, coordinates `805-924`, strand `2`, and gene `MissingGeneID`. Two related reproducers exhibit the same carry-over on the strand column alone: `c387719` (`chr1\tf\texon\t9\t6`) and `c387693` (`chr1\tf\texon\t4t`).

## Controlled Variants and Model Checks

Hand-built GTF perturbations in `evidence/out/exp_e_gt1_*` and `evidence/out/exp_e_gt2_*` (with `evidence/out/sig_p1.txt` and build naming such as `rustar_ref`, `p1`, `v_*`, `STAR_fix`, and `STAR_asan` documented in [`../METHODS.md`](../METHODS.md)) confirm stack carry-over directly:

- Appending `chr1\ts\texon` after two valid exon lines (`g20`) causes STAR to emit `tr_chr1_301_400_2` spanning `300-399` on strand `1`.
- Placing a 5-column exon record immediately after a `+` exon (`g02c`) yields strand `1` in STAR despite no strand field existing, whereas the exact same 5-column text produces strand `0` in `c387719` when positioned as the file's very first exon.
- Reference script `star_gtf.py` reproduces STAR's index tables for `c387722` only when all three variables carry across loop iterations.
- Emulation patch `gtf_star_port.diff` seeds those variables to `0` and retains them across lines, achieving byte-for-byte parity on `c387722`, `c387693`, and `c387719`. Reproducing undefined behavior is strictly diagnostic, not an advisable fix.

Real pipelines can hit this bug whenever an interrupted download or disk copy truncates a GTF mid-line. To fix STAR properly, initialize `ex1`, `ex2`, and `str1` and skip any exon row whose stream extraction fails. Within `rustar-aligner`, continuing to reject truncated rows remains sound; if the compatibility port is merged, remove cross-line state retention.

## Build Matrix and Observed Diff

Unmodified builds diverge across four generated index tables: `idx/exonGeTrInfo.tab`, `idx/exonInfo.tab`, `idx/geneInfo.tab`, and `idx/transcriptInfo.tab`.

| STAR build | rustar build | Comparison outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/exonGeTrInfo.tab`, `idx/exonInfo.tab`, `idx/geneInfo.tab`, `idx/transcriptInfo.tab` |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Here `_ref` denotes unmodified binaries, `rustar_ALLRS` applies the initial 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 rustar patches, and `STAR_fix2` incorporates all 13 STAR patches. Harness checks omit runtime logs, `@PG`/`@CO` lines, the `-nan%` row of `Log.final.out`, mate ordering, and runs where both tools exit nonzero.

Recorded output in `observed/run.log`:

```
star exit=0
rustar exit=0
differs: exonGeTrInfo.tab
differs: exonInfo.tab
differs: geneInfo.tab
differs: genomeParameters.txt
differs: Log.out
differs: transcriptInfo.tab
```

## Reproduction and Directory Layout

Running `./run.sh` builds genome indices with both binaries in a few seconds and populates `out/star/` alongside `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Path | Role |
|---|---|
| `genome.fa` | Reference FASTA sequence |
| `raw.gtf` | Fuzzed GTF annotation triggering stack reuse |
| `run.sh` | Index-generation harness printing exit codes and table diffs |
| `observed/` | Baseline `run.log`, small output tables, and `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Patch for `rustar-aligner` `32fbbc1` (`patch -p1`) |
| `case.bin` | Raw fuzzer seed decoded into input files |
| `evidence/` | Experimental outputs and tables cited above |
| `meta.json` | Structured metadata for `GTF-16` |
