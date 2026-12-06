# FASTQ-10: Trailing Blank on a FASTQ Header Shifts `STAR` One Line Late

Valid FASTQ headers ending with a trailing space or horizontal TAB cause `STAR 2.7.11b` to consume the sequence line's first token as a second header field, throwing record alignment off by one line. Although absent as a standalone witness from the 119-witness formal baseline, `DATAPOINTS.md`, and `rustar`'s `DIVERGENCE.md`, this bug exercises the exact C++ code path documented under `Y12-13` for `CRLF` line endings—triggered here on ordinary `LF` files. Fault lies strictly with `STAR 2.7.11b`. Bundled reproducer `c387675` (`raw.fq`, decoded from `case.bin` under default flags) also contains [FASTQ-09](../FASTQ-09/), and no patch file is included in this folder.

## Minimal Trigger and Stream-Extraction Bug

Across `../results/analysed_reproducers.tsv`, zero cells list `FASTQ-10` as their primary cause, while one cell (`c387675`, header `@ \n`) includes it as a contributing defect. A clean standalone trigger (`fq40`) needs only header bytes `40 72 20 0a`:

```text
@r 
<60 bases>
+
<60 qualities>
```

On a single-record file of that shape, `STAR 2.7.11b` exits `104` with `quality string length is not equal to sequence length`; when additional records follow, it exits `104` with `wrong read ID line format ... Offending line for read # 2`. Meanwhile, `rustar-aligner` (`32fbbc1`) parses and maps every read cleanly.

Why does a trailing blank derail C++ parsing? In `source/ReadAlignChunk_processChunks.cpp` (L115–127), after `readIn[0] >> readID` extracts the read name, `STAR` checks `if (readIn[0].peek()!='\n')` and runs `readIn[0] >> field2`, followed by `ignore(..., '\n')` at L133–134. Whenever a space or TAB sits immediately before `\n`, `peek()` sees that blank rather than the newline, so `operator>>` skips all whitespace—crossing the `LF` boundary—and grabs the first word of the sequence line into `field2`. Next, `ignore(..., '\n')` discards the rest of the sequence line as header commentary, leaving the parser one line behind for the remainder of the chunk. By contrast, `noodles-fastq` `0.23.0` (`src/io/reader/record/definition.rs`, L30–80) terminates the read identifier at the first space or TAB and treats everything up to `LF` as an optional description.

## Diagnostic Probes and Real-World Occurrence

Experiments logged under `evidence/out/exp_e_fq4_*` (using build names defined in [`../METHODS.md`](../METHODS.md)) isolate the trailing-blank trigger:

- **Single- and multi-record probes (`fq40`, `fq41`, `fq42`):** Appending a trailing space (`fq40`) or trailing TAB (`fq41`) to a valid 60-base read causes `STAR` to exit `104` while `rustar` outputs a `60M` alignment; doubling that record (`fq42`) produces `wrong read ID line format`.
- **Disentangling `c387675` (`fq43`):** Replacing header `@ ` in `c387675` with `@a` (`fq43`) eliminates the header-blank step and switches STAR's diagnostic from `wrong read ID line format` to the `Y12-14` ([FASTQ-09](../FASTQ-09/)) quality-length error.
- **Unpatched status:** Neither `STAR_fix` nor `STAR_fix2` patches this path, so patched C++ builds exhibit the same failure.

Real-world FASTQ converters and demultiplexing scripts frequently format headers as `'@' + id + ' ' + comment`, leaving a trailing space whenever the comment string is empty. Fixing `STAR` requires either stripping spaces and TABs (`while` `peek()` is `' '` or `'\t'`, call `get()`) prior to testing for `'\n'`, or reading the entire header line via `getline` before splitting; `rustar-aligner` already handles trailing blanks properly.

## Harness Execution and Build Comparison

Invoke `./run.sh` to build indexes and align `raw.fq` (`c387675`) with both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are written. Unmodified builds yield `observed/run.log`:

```text
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=104
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
0a1
> 0	16	chr1	7251	255	60M	*	0	0	AGATTAGCGTATAACCGATAAACTGATATACAGTAAAATTGTCTCGCTAGTCATGCCGTG	IIIIII01!5!5!01(1!1!0021!21!22!2IIIIIIIIIIIIIIIIFIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:59	nM:i:0
```

Once `rustar` receives its cumulative FASTQ patches (`rustar_ALLRS` / `rustar_ALL2`), it also rejects `c387675` because record 1 has an empty sequence ([FASTQ-09](../FASTQ-09/)):

| STAR Binary | `rustar` Binary | Result on `c387675` |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, error exit, rustar ok, ok |
| `STAR_ref` | `rustar_ALLRS` | same (both exit with an error) |
| `STAR_ref` | `rustar_ALL2` | same (both exit with an error) |
| `STAR_fix2` | `rustar_ALL2` | same (both exit with an error) |

Build tags denote unmodified binaries (`_ref`), `rustar` with the first 43 patches from `../patches/ALL-rustar.diff` (`rustar_ALLRS`), `rustar` with all 67 patches (`rustar_ALL2`), and `STAR` with all 13 patches (`STAR_fix2`). Diffs ignore runtime logs, wall-clock timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate ordering, and outputs from runs in which both programs exit non-zero.

## Workspace Manifest

| Entry | Contents |
|---|---|
| `annotation.gtf` | Splice-junction annotation |
| `genome.fa` | Reference FASTA |
| `raw.fq` | Fuzzed FASTQ input (`c387675`) |
| `case.bin` | Encoded fuzz testcase |
| `run.sh` | Reproduction script running `genomeGenerate` and read mapping |
| `observed/` | Reference `run.log`, small output artifacts, and patched `run_<STAR build>_<rustar build>.log` files |
| `evidence/` | Hand-variation outputs (`evidence/out/`) and supporting tables |
| `meta.json` | Structured witness metadata |
