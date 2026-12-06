# GTF-01: Short Exon Rows With Fewer Than Nine TAB Columns Kept by `STAR`

Exon lines containing fewer than nine TAB-delimited fields trigger a strictness split during genome index construction. While `rustar-aligner` (`32fbbc1`) logs a warning and discards the row, `STAR 2.7.11b` extracts tokens across whitespace and retains the exon—a leniency that also reaches undefined behavior in [GTF-16](../GTF-16/). On the Rust side, skipping 7- or 8-column rows matches `Y12-7` in the 119-witness formal baseline; fuzzed witnesses here span 3 to 7 TAB fields and further expose `STAR`'s previously undocumented leading-digit integer parsing. Bundled testcase `c387726` (`raw.gtf`, decoded from `case.bin` under default flags) also involves [GTF-03](../GTF-03/) and [GTF-08](../GTF-08/).

## Running the Witness and Observed Diffs

Launch both indexers with `./run.sh`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Both binaries finish within seconds, populating `out/star/` and `out/rustar/`. On unmodified builds (`c387726`), `observed/run.log` captures:

```text
star exit=0
rustar exit=0
differs: exonGeTrInfo.tab
differs: exonInfo.tab
differs: genomeParameters.txt
differs: Log.out
differs: transcriptInfo.tab
```

Once the Rust patch bundle is applied, every index table matches byte for byte:

| STAR Binary | `rustar` Binary | Harness Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/exonGeTrInfo.tab` differs; `idx/exonInfo.tab` differs; `idx/transcriptInfo.tab` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Reference binaries carry `_ref`; `rustar_ALLRS` layers on the initial 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Excluded from evaluation are log files, elapsed times, SAM `@PG`/`@CO` headers, `-nan%` lines inside `Log.final.out`, mate record ordering, and artifacts from runs where both executables fail.

## Whitespace Tokenization vs. Strict TAB Counting

In `../results/analysed_reproducers.tsv`, eight cells trace primarily to `GTF-01` (`c387703`, `c387704`, `c387706`, `c387707`, `c387710`, `c387719`, `c387724`, `c387726`) and five more include it alongside other causes (`c387693`, `c387698`, `c387699`, `c387701`, `c387722`). Two compact inputs illustrate the split:

- Five-column row `chr1\tf\texon\t9\t6` (`c387719`): `STAR` synthesizes transcript `tr_chr1_9_6_0`, whereas `rustar` records nothing.
- Seven-field row `chr1\tf\texon\t9\t7.\t-.\tgene_id\"G1 transcript_id\"G1.t1` (`c387707`): `STAR` parses end `7`, strand `-`, and transcript `G1.t1`.

Why do fewer TABs still produce usable fields in C++? Inside `source/GTF.cpp`, `STAR` never counts TAB separators. Instead, it pulls eight whitespace-delimited tokens via `oneLineStream >> chr1 >> ddd2 >> featureType` (L65–72) and `oneLineStream >> ex1 >> ex2 >> ddd2 >> str1 >> ddd2` (L82–84), reads the remainder via `getline` (L92–93), and generates `tr_<chr>_<start>_<end>_<n>` or `MissingGeneID` when attributes are absent (L115–125). Because `istream >> uint64` consumes only leading digits (`7.` becomes `7`; `1d` becomes `1`) and leaves trailing characters in the stream as the next token, fuzzed mutations that overwrite a TAB (`1d "; transcript_id"G1.t1`) still yield coordinates, strand, and tags.

Conversely, `src/junction/gtf.rs` in `rustar-aligner` splits on `'\t'` and rejects rows with `< 9` fields (L107–115), emits `Skipping malformed GTF line N: GTF line has K fields, expected 9` (L91–93), and demands full-string `parse::<u64>()` integers for start and end (L119–124). Whenever a skipped exon belongs to a multi-exon isoform, downstream splice junctions, `Genome`, `SA`, and `SAindex` diverge too.

## Validation, Real-World Scope, and Remediation

Controlled tests and reference modeling confirm the behavior (see [`../METHODS.md`](../METHODS.md) for `evidence/out/` naming and build IDs):

- **Hand-crafted inputs (`evidence/out/exp_e_gt1_*`):** Eight-column (`g02`) and seven-column (`g02b`) exons survive in `STAR` as `tr_chr2_501_600_2` / `MissingGeneID` while `rustar` drops them. On nine-column `g05` (end written `600.`), `rustar` reports `Invalid end position`, whereas `STAR` reads `600` and shifts later columns one token late (turning strand `.` into `0`). Scientific notation `5.01e2` (`g05c`) parses as start `5`, end `0` in `STAR`.
- **Python oracle (`evidence/model/star_gtf.py`):** A direct transcription of both C++ GTF compilation units reproduces all five `STAR` text tables across every one of the 57 GTF cells.
- **Ported GTF builder (`v_gtf` / `p1`):** Compiling `rustar` with `fix.diff` plus two `sjdb` patches (`p1`) yields byte-identical outputs (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`) on all 52 GTF cells where `STAR` exits `0` (`evidence/out/sig_p1.txt`).

Truncated GTF downloads, attribute-free exon rows (the `Y12-7` case for 7 or 8 columns), scientific-notation coordinates (`1.5e3`), or stray trailing characters after coordinates can all hit this path in practice. Bundled [`fix.diff`](fix.diff) (`patch -p1` on `rustar 32fbbc1`) introduces `src/junction/star_gtf.rs`—a faithful port of `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` wired into `GenomeIndex::build_prep` and `generate_streaming` solely during `genomeGenerate`. Tested standalone across all 107 witnesses, [`fix.diff`](fix.diff) resolves `GTF-01` along with [GTF-02](../GTF-02/), [GTF-03](../GTF-03/), [GTF-04](../GTF-04/), [GTF-05](../GTF-05/), [GTF-06](../GTF-06/), [GTF-07](../GTF-07/), [GTF-08](../GTF-08/), [GTF-09](../GTF-09/), [GTF-10](../GTF-10/), [GTF-11](../GTF-11/), [GTF-12](../GTF-12/), [GTF-13](../GTF-13/), [GTF-14](../GTF-14/), [GTF-15](../GTF-15/), and [GTF-16](../GTF-16/), and the shared `fix.diff` in [GTF-02](../GTF-02/)–[GTF-14](../GTF-14/) and [GTF-16](../GTF-16/) reciprocally resolves `GTF-01` (see [`../dedup/`](../dedup/)). A minimal alternative addressing `GTF-01` alone would accept `< 9` TAB columns and default missing attributes to an empty string.

## Bundled Artifacts

| Entry | Purpose |
|---|---|
| `genome.fa` | Reference FASTA sequence |
| `raw.gtf` | Fuzzed GTF input (`c387726`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz seed for `c387726` |
| `run.sh` | Index-building comparison script |
| `observed/` | Unmodified `run.log`, small output tables, and patched `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Experimental logs, `star_gtf.py` model, and summary tables |
| `meta.json` | Structured metadata record |
