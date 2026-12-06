# GTF-14: Exonless GTF Input Silently Builds an Unannotated Index in `rustar`

Passing a `--sjdbGTFfile` that contains zero `exon` feature rows aborts `STAR 2.7.11b` with exit status `104`, whereas `rustar-aligner` (`32fbbc1`) exits `0` and quietly writes an index with empty annotation tables. Absent from the 119-witness formal baseline, `DATAPOINTS.md`, and `rustar`'s `DIVERGENCE.md`, this newly found validation gap faults `rustar-aligner`. Bundled witness `c387689` (`raw.gtf`, decoded from `case.bin`) triggers the divergence under default flags without co-occurring defects.

## Reproduction and Build Matrix

Run `./run.sh` to test both indexers on `c387689`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution finishes in seconds and writes `out/star/` plus `out/rustar/`. Unmodified builds record `observed/run.log`:

```text
star exit=104
rustar exit=0
differs: Log.out
```

Across all patched build combinations, `rustar` joins `STAR` in rejecting the exonless file:

| C++ Binary | Rust Binary | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR error exit, rustar ok |
| `STAR_ref` | `rustar_ALLRS` | same (both exit with an error) |
| `STAR_ref` | `rustar_ALL2` | same (both exit with an error) |
| `STAR_fix2` | `rustar_ALL2` | same (both exit with an error) |

Unmodified builds end in `_ref`; `rustar_ALLRS` includes the initial 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` includes all 13 C++ patches. Excluded from diffing are logs, timings, `@PG`/`@CO` headers, `-nan%` in `Log.final.out`, mate ordering, and outputs from runs where both tools fail.

## Missing Exon-Count Guard

In `../results/analysed_reproducers.tsv`, `c387689` is the sole cell associated with `GTF-14` (`1` primary cell, `0` secondary cells). Its minimal payload is a single-byte file containing `&` (`0x26`).

On `c387689`, `STAR` exits `104` with `Fatal INPUT FILE error, no exon lines in the GTF file: raw.gtf`. Two guards inside `source/GTF.cpp` enforce that contract: an initial counting pass (L38–58) halts when zero raw `exon` lines exist, and a post-filter check (L161–166) halts with `no valid exon lines` if every candidate exon was discarded. By contrast, `src/junction/gtf.rs` (L62–98) simply returns an empty vector to `src/index/mod.rs` (L288–321), allowing `rustar` to exit `0` and emit zero-row tables.

## Evidence, Real-World Risk, and Patch Coverage

Probes `g19` (a GTF holding only a `gene` feature row) and `g19b` (a zero-byte file) exhibit the exact same split. Once `rustar` incorporates the GTF port (`v_gtf`, plus two `sjdb` patches in `p1`; build definitions in [`../METHODS.md`](../METHODS.md)), both tools abort with the same fatal diagnostic on exonless inputs, and all 52 GTF cells where `STAR` exits `0` match byte for byte across `Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, and `exonGeTrInfo.tab` (`evidence/out/sig_p1.txt`).

Supplying a prokaryotic annotation containing only `CDS` and `gene` features, passing a GFF3 file without `--sjdbGTFfeatureExon`, or pointing `--sjdbGTFfile` at the wrong file leaves a `rustar` user with an unannotated index and zero error feedback. Returning an error whenever zero exon rows (or zero usable exon rows) survive parsing fixes the silent failure. Bundled [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `src/junction/star_gtf.rs` (`GenomeIndex::build_prep` / `generate_streaming`, `genomeGenerate` path). Tested standalone across all 107 witnesses, [`fix.diff`](fix.diff) removes `GTF-14` together with [GTF-01](../GTF-01/)–[GTF-13](../GTF-13/), [GTF-15](../GTF-15/), and [GTF-16](../GTF-16/), while the shared `fix.diff` in [GTF-01](../GTF-01/)–[GTF-13](../GTF-13/) and [GTF-16](../GTF-16/) removes `GTF-14` too ([`../dedup/`](../dedup/)).

## Bundled Artifacts

| Entry | Description |
|---|---|
| `genome.fa` | Reference FASTA |
| `raw.gtf` | One-byte fuzzed GTF (`c387689`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz input |
| `run.sh` | Harness running both indexers |
| `observed/` | Unmodified `run.log`, small output files, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Probe logs and verification tables |
| `meta.json` | Structured witness metadata |
