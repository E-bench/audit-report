# FASTQ-02 — Missing Final Newline at FASTQ EOF Causes STAR to Overwrite the Last Quality Byte

Whenever a FASTQ file ends at EOF without a trailing `\n`, STAR 2.7.11b clobbers the final quality character of the last record. Consequently, STAR rejects valid newline-unterminated FASTQ files with `quality string length is not equal to sequence length` (exit code `104`), while paradoxically accepting malformed records that carry `N + 1` quality bytes! Newly discovered outside the 119-witness formal baseline (absent from `DATAPOINTS.md` and `rustar`'s `DIVERGENCE.md`), this bug lies in STAR; `rustar-aligner` (`32fbbc1`) reads EOF-unterminated final lines intact.

## Running `./run.sh` and Baseline Observations

Execute `./run.sh` pointing to both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution takes seconds and writes `out/star/` plus `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, error exit, rustar ok, ok |
| `STAR_ref` | `rustar_ALLRS` | same (both exit with an error) |
| `STAR_ref` | `rustar_ALL2` | same (both exit with an error) |
| `STAR_fix2` | `rustar_ALL2` | same (both exit with an error) |

Suffix `_ref` denotes unmodified binaries, `rustar_ALLRS` applies the initial 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 `rustar` patches, and `STAR_fix2` applies all 13 STAR patches. Harness diffs skip runtime logs, timings, `@PG`/`@CO`, the `-nan%` line of `Log.final.out`, mate order, and runs where both executables fail (methodology in [`../METHODS.md`](../METHODS.md)).

Contents of `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=104
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
```

Note that `raw.fq` here (`case.bin` = `c387676`, `@\nA\n+\nIII` with no trailing `\n`) also triggers [FASTQ-03](../FASTQ-03/) in `rustar_ref` (which silently accepts an unmapped read with `1` base and `3` qualities). Building [`fix_star.diff`](fix_star.diff) (`patch -p1` on STAR 2.7.11b, shared with `FASTQ-09`) standalone across all 107 witnesses therefore does not clear `c387676`'s harness diff on its own, though it *does* clear `FASTQ-09` and [FASTQ-03](../FASTQ-03/); conversely, [FASTQ-03](../FASTQ-03/)'s `fix.diff` clears this witness because both tools then exit with an error (see [`../dedup/`](../dedup/)).

## `gcount()` Assumption at EOF

In `source/ReadAlignChunk_processChunks.cpp` (L284-296), `fastqReadOneLine` runs:

```cpp
streamIn.getline(arrIn, ...);
lenIn = streamIn.gcount();
...
arrIn[lenIn-1]='\n';
```

An inline comment assumes `gcount()` equals `seqLength + 1`, counting an extracted `\n` delimiter. When the final line hits EOF without `\n`, `getline` extracts no delimiter, so `gcount()` equals `seqLength` itself. Writing `arrIn[lenIn-1] = '\n'` overwrites the last quality character rather than the terminating `NUL`, handing `readLoad` a quality string shortened by one byte. By contrast, `noodles-fastq` `0.23.0` (`src/io/reader/record.rs` L31-50) returns an unterminated final line complete.

Any valid FASTQ lacking a final newline — common in outputs from custom scripts, certain read trimmers, or sliced text streams — fails spuriously in STAR.

## Cells and Experimental Proof

Across `../results/analysed_reproducers.tsv` (`evidence/out/`), `c387684` (`@0\n<60 bases>\n+\n<61 quality bytes>` with no final `0a`) is the sole primary cell: STAR drops the 61st quality byte, exits `0`, and maps the read, whereas `rustar` exits `1` (`sequence-quality scores length mismatch: expected 60, got 61`, raised by the SAM writer via [FASTQ-03](../FASTQ-03/)). Nine secondary cells (`c387660 c387661 c387662 c387663 c387664 c387666 c387667 c387673 c387676`) also hit this overwrite; on `c387676` (`@\nA\n+\nIII`), STAR's error diagnostic visibly prints the quality truncated as `II`.

- Hand tests (`evidence/out/exp_e_fq1_STARref_rustarref.txt`) demonstrate the inversion directly: `fq05` (a valid 60-base / 60-quality read lacking a final `\n`) causes STAR to exit `104` (`quality string length is not equal to sequence length`) while `rustar` maps it cleanly; `fq06` (60 bases, 61 qualities, no final `\n`) maps in STAR and fails in `rustar`.
- Applying [`fix_star.diff`](fix_star.diff) (incrementing `++lenIn` when `eof()` is reached without a delimiter, plus guarding `lenIn == 0` on empty lines) makes STAR map `fq05` identically to `rustar` while both tools reject `fq06` and `c387684` (`evidence/out/exp_e_fq1_STARfix_rustarP1.txt`, `evidence/out/sig_rustar_p1_vs_STAR_fix.txt`). No change is needed in `rustar`.

## Witness Contents

| Path | Role |
|---|---|
| `annotation.gtf` | Reference annotation |
| `genome.fa` | Reference FASTA |
| `raw.fq` | Unterminated FASTQ input (`c387676`) |
| `run.sh` | Builds both indexes, aligns `raw.fq`, and reports exit codes and SAM diffs |
| `observed/` | Stock `run.log` and small outputs, alongside `run_<STAR build>_<rustar build>.log` logs |
| `fix_star.diff` | EOF `gcount()` adjustment in `fastqReadOneLine` for STAR 2.7.11b (`patch -p1`) |
| `case.bin` | Fuzz input decoded into the files above |
| `evidence/` | Hand-test and patched comparison logs (`evidence/out/`) |
| `meta.json` | Structured metadata |
