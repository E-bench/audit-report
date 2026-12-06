# FASTA-03 — Three `rustar` FASTA Validation Errors Absent from STAR: Empty Header Name, Zero-Length Contig, and Non-UTF-8 Bytes

Three independent input checks in `rustar-aligner` (`32fbbc1`) reject FASTA files that STAR 2.7.11b indexes without complaint (`exit=0` vs. `exit=1`). Cataloged in the 119-witness formal baseline under **`Y12-2`**, this divergence stems from stricter parsing in `rustar`. Although each check is defensible on its own, aborting prevents index construction on custom references carrying Latin-1 header descriptions (accented names, degree or micro symbols), empty contigs left behind by sequence filters, or bare `>` lines.

Applying [`fix.diff`](fix.diff) (`patch -p1` on `rustar` `32fbbc1`) switches `rustar` to raw-byte line scanning and relaxes both checks. Tested standalone across all 107 witnesses, [`fix.diff`](fix.diff) eliminates this witness's difference (`case.bin` = `c387645`) together with [FASTA-01](../FASTA-01/), [FASTA-02](../FASTA-02/), and [FASTA-04](../FASTA-04/); the patches in [FASTA-02](../FASTA-02/) and [FASTA-04](../FASTA-04/) also resolve it (see [`../dedup/`](../dedup/)).

## Parser Comparison and Minimal Triggers

STAR (`source/genomeScanFastaFiles.cpp` L35-47) reads raw bytes via `getline`, extracts `lineInStream >> chrName1` after `>` (permitting an empty name), and records whatever base total accumulated prior to the next `>` header (permitting length `0`). It never decodes UTF-8.

By contrast, `rustar` enforces three separate preconditions that trigger on three primary cells (`c387644`, `c387645`, `c387646` in `../results/analysed_reproducers.tsv`):

1. **Non-UTF-8 byte stream** (`src/genome/fasta.rs` L31-32): `reader.lines()` aborts with `stream did not contain valid UTF-8` on `>c\n\xfeT` (`c387646`, byte `0xFE`).
2. **Missing contig identifier** (`src/genome/fasta.rs` L50-60): `split_whitespace().next().ok_or_else(...)` aborts with `empty chromosome name at raw.fa:1` on `>\nG` (`3e 0a 47`, `c387645`).
3. **Empty contig sequence** (`src/genome/mod.rs` L324-334): index assembly aborts with `chromosome 'c' has zero length` on `>c\n>2\nC` (`c387644`).

## Verification Across Cells

Build nomenclature and experimental conventions appear in [`../METHODS.md`](../METHODS.md), with raw outputs stored under `evidence/out/`. Beyond the three primary cells, three secondary cells (`c387647`, `c387648`, `c387649` — inputs `>c`, `>`, and `>\x9c`) hit the exact same three `rustar` rejections on genomes containing zero bases altogether; there STAR aborts via [FASTA-05](../FASTA-05/), leaving no index to compare.

- Stock binaries reproduce all three primary cells cleanly.
- Under [`fix.diff`](fix.diff) (builds `v_fasta` and `p1`, reading raw lines via `read_until(b'\n')`, allowing empty names and zero-length records, and storing non-UTF-8 header identifiers lossily because `rustar` keeps contig names as `String`), `c387644` and `c387645` match STAR byte-for-byte in every index file (`chrName.txt` contains one blank line in `c387645`, and `chrStart.txt` reads `0 0 262144` in `c387644`).
- Cell `c387646` finishes indexing under [`fix.diff`](fix.diff) and differs from unpatched STAR solely because of [FASTA-01](../FASTA-01/).

## Running `run.sh` and Observed Diffs

Execute `./run.sh` with both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution takes a few seconds and populates `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, rustar error exit |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Tag definitions: `_ref` unmodified; `rustar_ALLRS` with the first 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 `rustar` patches; `STAR_fix2` with all 13 STAR patches. Omitted from comparison: runtime logs/timings, `@PG`/`@CO`, the `-nan%` line of `Log.final.out`, mate order, and runs where both programs fail.

Recorded `observed/run.log`:

```
star exit=0
rustar exit=1
differs: chrLength.txt
differs: chrNameLength.txt
differs: chrName.txt
differs: chrStart.txt
differs: Genome
differs: genomeParameters.txt
differs: Log.out
differs: SA
differs: SAindex
```

## Directory Contents

| File | Description |
|---|---|
| `raw.fa` | Input FASTA (`c387645`) |
| `run.sh` | Runs `genomeGenerate` on both tools and prints exit codes plus differing index files |
| `observed/` | Unpatched `run.log` and small output files, alongside `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Raw-byte FASTA reader and empty-name/zero-length tolerance patch for `rustar` `32fbbc1` (`patch -p1`) |
| `case.bin` | Binary fuzzer input decoded into `raw.fa` |
| `evidence/` | Verification logs (`evidence/out/`) |
| `meta.json` | Structured witness record |
