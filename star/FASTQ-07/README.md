# FASTQ-07 — Missing `'+'` Prefix on FASTQ Line 3 Ignored by STAR Yet Rejected by `rustar`

Whenever the third row of a four-line FASTQ record fails to start with `+`, STAR 2.7.11b discards that separator row without inspecting a single byte and aligns the read (`exit=0`). Conversely, `rustar-aligner` (`32fbbc1`, via `noodles-fastq` `0.23.0`) enforces the FASTQ separator rule and halts with `Error: I/O error: invalid description prefix` (`exit=1`). Newly recorded outside the 119-witness formal baseline (absent from `DATAPOINTS.md` and `rustar`'s `DIVERGENCE.md`), `rustar`'s rejection is completely defensible: records lacking `+` at that position are malformed FASTQ files emitted only by broken format converters.

No patch is needed. Optionally, `rustar` could identify which record number failed, since `noodles-fastq` omits positional context.

## Separator Handling in Source

One primary cell (`c387681` in `../results/analysed_reproducers.tsv`, decoded here from `case.bin`; zero secondary cells) triggers this check using `@\n<60 bases>\n\n<60 qualities>\n` — an empty separator row (`0a 0a` immediately following the 60-base sequence):

- Inside STAR (`source/ReadAlignChunk_processChunks.cpp` L149-153), `readIn[imate].ignore(DEF_readNameSeqLengthMax, '\n')` skips the separator blindly and writes a synthetic `+\n` into the internal chunk buffer.
- Meanwhile, `noodles-fastq` `0.23.0` (`src/io/reader/record.rs` L93-106, `consume_plus_line`) checks that the opening byte equals `+` and returns `invalid description prefix` otherwise.

Controlled variations (`evidence/out/`, methodology in [`../METHODS.md`](../METHODS.md)) confirm both non-`+` shapes: `fq14` (empty separator) and `fq14b` (`-xyz` in place of `+`) both align cleanly in STAR and exit `1` with `invalid description prefix` in `rustar`.

## Reproducing and Observed Output

Run `./run.sh` pointing to both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Indexing and alignment finish in seconds under `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_fix2` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |

Builds: `_ref` unmodified; `rustar_ALLRS` with the first 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 `rustar` patches; `STAR_fix2` with all 13 STAR patches. Excluded from comparison: logs/timings, `@PG`/`@CO`, `Log.final.out`'s `-nan%` entry, mate order, and outputs when both binaries fail.

Log recorded in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=1
--- Aligned.out.sam (STAR < > rustar)
1d0
< 	16	chr1	7251	255	60M	*	0	0	AGATTAGCGTATAACCGATAAACTGATATACAGTAAAATTGTCTCGCTAGTCATGCCGTG	IIIIIIIIIIIIIIIIIIII 	NH:i:1	HI:i:1	AS:i:59	nM:i:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

## Directory Guide

| Path | Purpose |
|---|---|
| `annotation.gtf` | Gene annotation |
| `genome.fa` | Reference FASTA |
| `raw.fq` | Malformed FASTQ with empty line 3 (`c387681`) |
| `run.sh` | Generates both indexes, runs mapping, and prints exit codes plus diffs |
| `observed/` | Unpatched `run.log` and small output files, plus `run_<STAR build>_<rustar build>.log` logs |
| `case.bin` | Fuzz input decoded into the files above |
| `evidence/` | Hand-variation logs (`fq14`, `fq14b`) |
| `meta.json` | Structured metadata (no patch file written) |
