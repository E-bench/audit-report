# GTF-05: Missing `gene_id` Emits `MissingGeneID` in `STAR` vs. Blank Fields in `rustar`

Exon annotations that supply `transcript_id` while omitting `gene_id` diverge in `geneInfo.tab`: `STAR 2.7.11b` populates placeholder `MissingGeneID`, whereas `rustar-aligner` (`32fbbc1`) writes empty strings. Within the 119-witness formal baseline, both trigger and mechanism match `Y12-6`, placing fault on the Rust port. Bundled reproducer `c387745` (`raw.gtf`, decoded from `case.bin` under default options) also triggers [GTF-12](../GTF-12/).

## Observed Behavior Across Builds

Comparison across reference and patched executables shows complete agreement once Rust patches land:

| C++ Executable | Rust Executable | Comparison |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/geneInfo.tab` differs; `idx/sjdbInfo.txt` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Suffix `_ref` marks unmodified binaries; `rustar_ALLRS` includes the initial 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` includes all 13 C++ patches. Harness checks ignore log messages, runtimes, `@PG`/`@CO` SAM headers, `-nan%` entries in `Log.final.out`, mate ordering, and runs where both binaries fail.

Run `./run.sh` locally to reproduce:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within a few seconds, `out/star/` and `out/rustar/` are populated. Unmodified builds produce `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: geneInfo.tab
differs: genomeParameters.txt
differs: Log.out
differs: sjdbInfo.txt
differs: sjdbList.out.tab
```

## Code-Level Diagnosis

Four reproducers in `../results/analysed_reproducers.tsv` trace primarily to `GTF-05` (`c387727`, `c387731`, `c387744`, `c387745`). Twenty-seven further cells include it alongside other defects (`c387692`, `c387693`, `c387694`, `c387696`, `c387698`, `c387699`, `c387700`, `c387701`, `c387703`, `c387704`, `c387705`, `c387706`, `c387711`, `c387712`, `c387717`, `c387718`, `c387719`, `c387720`, `c387721`, `c387722`, `c387728`, `c387729`, `c387730`, `c387732`, `c387740`, `c387746`, `c387747`). One minimal exon row (`c387745`) triggers the table mismatch:

```text
chr1	s	exon	6	31	.	-	.	transcript_id G
```

When `gene_id` is absent, `source/GTF.cpp` (L121–125, L127–129) substitutes `"MissingGeneID"` (alongside `"MissingGeneType"`), producing `MissingGeneID\tMissingGeneID\tMissingGeneType` inside `geneInfo.tab`. By contrast, `src/quant/transcriptome.rs` in `rustar-aligner` calls `unwrap_or_default()` at L350 (formatted at L354–355), emitting `\t\tMissingGeneType`. That matches `Y12-6` directly.

## Empirical Checks, Practical Context, and Fix

Hand-crafted probe `g08` isolates the `geneInfo.tab` placeholder discrepancy on a clean annotation. Compiling `rustar` with the ported GTF module (`v_gtf`, paired with two `sjdb` patches in `p1`; build definitions in [`../METHODS.md`](../METHODS.md)) yields byte-for-byte parity across every index file (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`) on all 52 GTF cells where `STAR` exits `0` (`evidence/out/sig_p1.txt`). Real-world relevance follows `Y12-6`, covering custom transcript-only GTFs exported without gene identifiers.

Two repair paths exist. Narrowly changing L350 of `src/quant/transcriptome.rs` to `unwrap_or_else(|| "MissingGeneID".to_string())` fixes this placeholder alone. Alternatively, [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `src/junction/star_gtf.rs` (wired into `GenomeIndex::build_prep` and `generate_streaming` during `genomeGenerate`). Tested standalone across all 107 witnesses, [`fix.diff`](fix.diff) resolves `GTF-05` together with [GTF-01](../GTF-01/)–[GTF-04](../GTF-04/) and [GTF-06](../GTF-06/)–[GTF-16](../GTF-16/), while the shared patch in [GTF-01](../GTF-01/)–[GTF-04](../GTF-04/), [GTF-06](../GTF-06/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) reciprocally eliminates `GTF-05` (see [`../dedup/`](../dedup/)).

## Case Directory Inventory

| Path | Description |
|---|---|
| `genome.fa` | Genome FASTA |
| `raw.gtf` | Fuzzed GTF witness (`c387745`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz input |
| `run.sh` | Harness building both indexes and reporting table diffs |
| `observed/` | Unmodified `run.log`, small output files, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Experiment outputs and supporting tables |
| `meta.json` | Structured metadata |
