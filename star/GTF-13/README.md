# GTF-13: Non-UTF-8 Bytes Anywhere in a GTF File Abort `rustar-aligner`

Any invalid UTF-8 byte inside a GTF annotation—even on a `#` comment row or a non-`exon` feature—causes `rustar-aligner` (`32fbbc1`) to abort immediately while `STAR 2.7.11b` streams raw bytes without encoding checks. Absent from the 119-witness formal baseline, `DATAPOINTS.md`, and `rustar`'s `DIVERGENCE.md`, this strictness failure lies on the Rust side and mirrors the FASTA reader's UTF-8 rejection in `FASTA-03`. Bundled witness `c387693` (`raw.gtf`, decoded from `case.bin` under default options) also contains [GTF-01](../GTF-01/), [GTF-05](../GTF-05/), [GTF-08](../GTF-08/), and [GTF-16](../GTF-16/).

## Stream Decoding vs. Raw Byte Lines

Within `../results/analysed_reproducers.tsv`, `c387693` is the sole primary-cause cell for `GTF-13`, and `c387699` is the sole secondary cell. Minimal byte sequences from those two inputs are tiny:

- Leading line `\x9c` (`9c 0a` in `c387693`): `rustar` exits `1` printing `Error: GTF parsing error: Failed to read line 1: stream did not contain valid UTF-8`, whereas `STAR` exits `0`.
- Trailing byte `...G1.t1;\x80` on line 2 (`c387699`): `rustar` aborts on UTF-8 decoding before reaching the coordinate bug that makes `STAR` crash in [GTF-15](../GTF-15/).

Inside `source/GTF.cpp` (L42, L68), `STAR` calls `std::getline` into `std::string`, treating GTF lines as arbitrary `\n`-terminated byte sequences. Conversely, `src/junction/gtf.rs` (L73–75) iterates through `BufRead::lines()` (`reader.lines()`), validating UTF-8 on every line in the file—including header comments and feature types that indexing would otherwise ignore—and returning `Failed to read line N` on the first non-UTF-8 byte.

## Local Test Harness

Run `./run.sh` to invoke both indexers on `c387693`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are written. Because `rustar_ref` aborts on line 1, `observed/run.log` flags every index file:

```text
star exit=0
rustar exit=1
differs: chrLength.txt
differs: chrNameLength.txt
differs: chrName.txt
differs: chrStart.txt
differs: exonGeTrInfo.tab
differs: exonInfo.tab
differs: geneInfo.tab
differs: Genome
differs: genomeParameters.txt
differs: Log.out
differs: SA
differs: SAindex
differs: sjdbInfo.txt
differs: sjdbList.fromGTF.out.tab
differs: sjdbList.out.tab
differs: transcriptInfo.tab
```

Patched Rust binaries accept raw bytes and match `STAR`:

| `STAR` Build | `rustar` Build | Comparison |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, rustar error exit |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Suffix `_ref` marks unmodified builds, `rustar_ALLRS` applies the initial 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Harness comparisons ignore logs, timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate ordering, and runs where both binaries fail.

## Supporting Evidence, Practical Context, and Resolution

Hand-crafted probe `g18` embeds a Latin-1 byte (`gene_name "caf\xe9"`) inside one exon row: `rustar` aborts with a UTF-8 error while `STAR` copies the raw byte into `geneInfo.tab`. Compiling `rustar` with the ported byte-oriented GTF reader (`v_gtf`, plus two `sjdb` patches in `p1`; see [`../METHODS.md`](../METHODS.md)) yields byte-for-byte agreement across `Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, and `exonGeTrInfo.tab` on all 52 GTF cells where `STAR` exits `0` (`evidence/out/sig_p1.txt`).

Annotations converted from legacy GFF3 sources occasionally carry Latin-1 or Windows-1252 characters inside author comments or gene product descriptions. Reading lines as raw byte buffers (or decoding lossily) prevents spurious aborts. Bundled [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into byte-based `src/junction/star_gtf.rs` (`GenomeIndex::build_prep` / `generate_streaming`, `genomeGenerate` only). Standalone across all 107 witnesses, [`fix.diff`](fix.diff) resolves `GTF-13` alongside [GTF-01](../GTF-01/)–[GTF-12](../GTF-12/) and [GTF-14](../GTF-14/)–[GTF-16](../GTF-16/), while the shared `fix.diff` in [GTF-01](../GTF-01/)–[GTF-12](../GTF-12/), [GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) removes `GTF-13` too ([`../dedup/`](../dedup/)).

| File | Role |
|---|---|
| `genome.fa` | Genome FASTA |
| `raw.gtf` | Fuzzed GTF witness (`c387693`) |
| `fix.diff` | Rust byte-oriented GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz input |
| `run.sh` | Harness running `genomeGenerate` on both tools |
| `observed/` | Unmodified `run.log`, small output files, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Probe outputs and summary tables |
| `meta.json` | Structured metadata |
