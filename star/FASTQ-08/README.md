# FASTQ-08: FASTA-Formatted Read Input Rejected by `rustar-aligner`

Passing FASTA-formatted reads (`>` headers without `+` or quality lines) to `--readFilesIn` succeeds in `STAR 2.7.11b` yet aborts `rustar-aligner` (`32fbbc1`). Within the 119-witness formal baseline, that exact gap already appears as `Y12-11`. Fault lies with the Rust port, which lacks FASTA read dispatch. Bundled witness `c387683` (`raw.fq`, decoded from `case.bin`) triggers the divergence under default command-line flags. No patch file accompanies this directory.

## Root Cause and Parser Dispatch

During chunk loading, `STAR 2.7.11b` inspects the leading byte of each read record inside `source/ReadAlignChunk_processChunks.cpp` (L158–191) and `source/readLoad.cpp` (L83–87). Whenever a record opens with `>` rather than `@`, the C++ parser switches to FASTA mode and synthesizes placeholder quality scores. By contrast, `rustar-aligner` unconditionally routes input through its FASTQ reader in `src/io/fastq.rs` (L135, L200), delegating header validation to `noodles-fastq` `0.23.0` (`src/io/reader/record/definition.rs`, L17–25). Because `noodles-fastq` demands an `@` prefix, any `>` record immediately raises `Error: I/O error: invalid name prefix` and terminates execution with status `1`.

Four bytes suffice to trigger failure. In `c387683`, the minimal payload is `>\nAA` (`3e 0a 41 41`), which represents a single-record primary cause in `../results/analysed_reproducers.tsv` (`c387683` alone, with zero secondary cells).

## Experimental Checks and Practical Scope

Controlled testing isolated this parser gap from fuzz noise:

- **Hand-crafted probe (`fq16`):** Given one clean 60-base FASTA read, `STAR 2.7.11b` aligns the sequence as `60M` with `*` in the SAM `QUAL` column, whereas `rustar-aligner` halts with `invalid name prefix`.
- **Practical impact:** Bioinformatics workflows routinely align assembled contigs, transcript probes, or simulated reads distributed as FASTA files without dummy quality strings.
- **Remediation:** Adding first-byte `@`/`>` record dispatch in `src/io/fastq.rs` (as outlined under `Y12-11`) restores parity; no `.diff` patch is shipped here.

Experiment artifacts under `evidence/out/` (such as `sig_p1.txt` or `exp_e_*` logs) and build labels (`rustar_ref`, `p1`, `v_*`, `STAR_fix`, `STAR_asan`) follow the conventions documented in [`../METHODS.md`](../METHODS.md).

## Reproducing the Divergence

Execute `./run.sh` with paths to both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution finishes in a few seconds and populates `out/star/` alongside `out/rustar/`. Unmodified binaries produce `observed/run.log`:

```text
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=1
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Both tools build the genome index (`exit=0`), after which C++ alignment succeeds while the Rust binary exits `1` before creating `SJ.out.tab`. Across patched build combinations, this outcome never changes because no patch targets `FASTQ-08`:

| STAR Build | `rustar` Build | Comparison Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_fix2` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |

Here `_ref` denotes unmodified `STAR 2.7.11b` and `rustar-aligner` `32fbbc1`, `rustar_ALLRS` applies the initial 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Output comparison ignores runtime logs, wall-clock timings, `@PG`/`@CO` headers, the `-nan%` row in `Log.final.out`, mate-pair ordering, and outputs from runs where both tools fail.

## Directory Contents

| Path | Description |
|---|---|
| `annotation.gtf` | Reference gene annotation |
| `genome.fa` | Reference genome sequence |
| `raw.fq` | Fuzzed FASTA-formatted read input |
| `case.bin` | Raw fuzzer seed (`c387683`) decoded into the test inputs |
| `run.sh` | Indexing and alignment harness printing exit statuses and diffs |
| `observed/` | Baseline `run.log`, small output files (excluding index binaries), and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Supporting experimental tables and diagnostic logs |
| `meta.json` | Structured metadata for `FASTQ-08` |
