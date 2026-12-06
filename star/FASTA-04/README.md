# FASTA-04 — Leading Blank Line or Non-`>` Initial Byte Rejected by STAR Yet Accepted by `rustar`

Before parsing any FASTA input, STAR 2.7.11b inspects the very first byte of the file and aborts with exit code `104` unless `peek()` succeeds and returns `>`. Unpatched `rustar-aligner` (`32fbbc1`) instead skips leading blank lines and builds an index (`exit=0`). Known in the 119-witness formal baseline as **`Y12-3`**, this discrepancy reflects greater permissiveness in `rustar` — defensible on blank lines, though STAR's check also catches UTF-8 byte-order marks, leading spaces, or gzipped `.fa.gz` archives passed uncompressed.

## Source Check and Experimental Verification

Only one analyzed cell (`c387643` in `../results/analysed_reproducers.tsv`, decoded here from `case.bin`; zero secondary cells) has this check as its cause. Its minimal five-byte input is `\n>c\n(` (`0a 3e 63 0a 28`):

- Inside STAR (`source/genomeScanFastaFiles.cpp` L22-34), `peek()` must succeed and return `>`, or STAR exits `104` reporting `the file format of the genomeFastaFile: raw.fa is not fasta: the first character is '\n' (10), not '>'`.
- Within `rustar` (`src/genome/fasta.rs` L34-36), empty lines are skipped anywhere in the file without checking byte `0`, failing only when zero headers appear across the whole input; on `c387643` it exits `0` with chromosome `c` of length `1`.

Experiments (`evidence/out/`, methodology in [`../METHODS.md`](../METHODS.md)) confirm the exact boundary:

- Under unmodified binaries, `c387643` reproduces directly.
- Removing the leading newline in a hand variation (`>c\n(\n`) passes the format check in both tools, after which STAR hits [FASTA-05](../FASTA-05/) because `(` encodes as an `N`-only genome.
- Applying [`fix.diff`](fix.diff) (`patch -p1` on `rustar` `32fbbc1`, builds `v_fasta` and `p1`) adds STAR's non-empty and leading-`>` checks so both aligners exit nonzero naming the offending initial character. Tested standalone across all 107 witnesses, [`fix.diff`](fix.diff) clears this witness alongside [FASTA-01](../FASTA-01/), [FASTA-02](../FASTA-02/), and [FASTA-03](../FASTA-03/); the patches in [FASTA-02](../FASTA-02/) and [FASTA-03](../FASTA-03/) likewise clear it (see [`../dedup/`](../dedup/)). Priority is low: keeping STAR's two checks or documenting `rustar`'s leniency are both reasonable.

## Reproducing Locally

Run `./run.sh` with paths to STAR and `rustar`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

This script writes outputs to `out/star/` and `out/rustar/` in seconds.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR error exit, rustar ok |
| `STAR_ref` | `rustar_ALLRS` | same (both exit with an error) |
| `STAR_ref` | `rustar_ALL2` | same (both exit with an error) |
| `STAR_fix2` | `rustar_ALL2` | same (both exit with an error) |

Build suffixes: `_ref` for stock binaries, `rustar_ALLRS` for the initial 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` for all 67 `rustar` patches, and `STAR_fix2` for all 13 STAR patches. Comparisons exclude logs/timings, `@PG`/`@CO`, the `-nan%` line of `Log.final.out`, mate order, and outputs when both binaries fail.

Captured `observed/run.log`:

```
star exit=104
rustar exit=0
differs: Log.out
```

## Included Files

| Entry | Purpose |
|---|---|
| `raw.fa` | Input FASTA starting with `\n` (`c387643`) |
| `run.sh` | Executes `genomeGenerate` with both programs and reports exit codes and differing files |
| `observed/` | Baseline `run.log` and small outputs, plus `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Adds non-empty and leading-`>` validation to `rustar` `32fbbc1` (`patch -p1`) |
| `case.bin` | Raw fuzz seed decoded into `raw.fa` |
| `evidence/` | Experiment logs (`evidence/out/`) |
| `meta.json` | Structured metadata |
