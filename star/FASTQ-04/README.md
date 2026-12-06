# FASTQ-04 — Non-UTF-8 or SAM-Illegal FASTQ Read Identifiers Abort `rustar` While STAR Copies Raw Bytes

One FASTQ read name containing invalid UTF-8 — or valid UTF-8 forbidden in a SAM `QNAME` — aborts an entire `rustar-aligner` (`32fbbc1`) run (`exit=1`), whereas STAR 2.7.11b treats read names as opaque bytes and writes them straight into `Aligned.out.sam` (`exit=0`). Newly identified outside the 119-witness formal baseline (absent from `DATAPOINTS.md` and `rustar`'s `DIVERGENCE.md`), this strictness gap remains unpatched across all current builds. No patch was written because `rustar` stores read names as Rust `String` throughout its pipeline and serializes SAM records via `noodles-sam`.

## Two Validation Gates in `rustar` vs. Raw Streaming in STAR

STAR extracts the whitespace-delimited identifier as raw bytes (`source/ReadAlignChunk_processChunks.cpp` L114-116 `readIn[0] >> readID` and `source/readLoad.cpp` L18-19) and writes `*outStream << readName+1` directly to SAM (`source/ReadAlign_outputTranscriptSAM.cpp` L34 and L219).

Conversely, `rustar` enforces two distinct checks:

1. At input (`src/io/fastq.rs` L202-209), `std::str::from_utf8(record.name())` rejects non-UTF-8 headers immediately. Primary cells `c387679` (`@\xcf\n` = `40 cf 0a`, decoded here from `case.bin`) and `c387680` (`@\x8d\n`) fail with `invalid UTF-8 in read name: incomplete utf-8 byte sequence from index 0` and `invalid utf-8 sequence of 1 bytes from index 0`, respectively.
2. During SAM serialization (`noodles-sam` `0.90.0`, `src/io/writer/record/name.rs` L12-29), `is_valid` requires length `1..=254`, forbids `*`, and demands every byte satisfy `is_ascii_graphic()` and `!= '@'`. Whenever a *mapped* read violates that rule, SAM writing halts with `Error: I/O error: invalid input parameter`.

In real sequencing workflows, read identifiers exceeding 254 characters, carrying internal `@` characters after byte `0`, or containing non-ASCII bytes are all accepted by STAR (`*` or empty names are unlikely in practice). Carrying names as raw byte slices (or decoding lossily) and either emitting raw bytes like STAR or raising a diagnostic that names the offending read and rule would prevent opaque mid-run aborts.

## Experimental Evidence

Cataloged in `../results/analysed_reproducers.tsv` (build conventions in [`../METHODS.md`](../METHODS.md); logs in `evidence/out/`), `2` cells have this check as their primary cause (`c387679`, `c387680`) and `6` more involve it (`c387660 c387661 c387662 c387663 c387667 c387673`):

- Hand variations (`evidence/out/exp_e_fq1_*`, `evidence/out/exp_e_fq3_*`) exercise both gates: `fq13` (`@r\xcf`) fails at UTF-8 decode, whereas `fq13b` (`@r\xc3\xa9`, valid UTF-8), `fq07` (empty `@`), `fq08` (`@@`), `fq30` (`@r@1`), `fq31` (260-character name), and `fq33` (`@*`) all map and write in STAR while `rustar` exits with `invalid input parameter`.
- Secondary cells `c387660-663`, `c387667`, and `c387673` carry headers `@@` or `@`. Unpatched `rustar` leaves those reads unmapped (so `noodles-sam` never validates their names), yet as soon as their sequences map (`evidence/out/exp_e_fq2_cell_variants.txt`, `_n` variants), `rustar` stops with `invalid input parameter`.
- Notice a subtle artifact on `@@`: STAR strips the leading `@` and writes `@` as `QNAME`, producing an alignment row that starts with `@`. Because the comparison harness filters `@`-prefixed SAM header lines, those cells were originally flagged via `SJ.out.tab` and `Log.final.out` alone.

## Running `./run.sh` and Observed Logs

Execute `./run.sh` with both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Both indexing and mapping complete within seconds under `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_fix2` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |

Builds: `_ref` unmodified; `rustar_ALLRS` with the first 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 `rustar` patches; `STAR_fix2` with all 13 STAR patches. Ignored during comparison: logs/timings, `@PG`/`@CO`, `Log.final.out`'s `-nan%` line, mate order, and runs where both programs fail.

Recorded `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=1
--- Aligned.out.sam (STAR < > rustar)
grep: out/star/Aligned.out.sam: binary file matches
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

## Directory Contents

| File | Role |
|---|---|
| `annotation.gtf` | Gene annotation |
| `genome.fa` | Reference FASTA |
| `raw.fq` | Fuzzed FASTQ with non-UTF-8 read name (`c387679`) |
| `run.sh` | Builds both indexes, runs mapping, and prints exit codes plus output diffs |
| `observed/` | Stock `run.log` and small outputs, plus `run_<STAR build>_<rustar build>.log` logs |
| `case.bin` | Fuzz input decoded into the files above |
| `evidence/` | Hand-variation and cell-variant logs (`evidence/out/`) |
| `meta.json` | Structured witness metadata (no patch file written) |
