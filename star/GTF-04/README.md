# GTF-04: Missing `transcript_id` Attribute Aborts `rustar-aligner` Instead of Generating a Fallback Name

Omitting `transcript_id` from an exon line causes `rustar-aligner` (`32fbbc1`) to terminate with an error while `STAR 2.7.11b` synthesizes a coordinate-based transcript identifier and completes index generation. Both trigger and mechanism match `Y3-5` in the 119-witness formal baseline, placing fault on `rustar-aligner` for exiting where the reference indexer continues. Bundled witness `c387692` (`raw.gtf`, decoded from `case.bin` under default flags) also triggers [GTF-02](../GTF-02/), [GTF-05](../GTF-05/), and [GTF-08](../GTF-08/).

## Source-Level Cause and Minimal Input

Within `../results/analysed_reproducers.tsv`, `c387692` is the sole cell where `GTF-04` acts as primary cause, and `c387698` is the single secondary cell. Nine TAB-separated fields with attribute column `e` suffice in `c387692`:

```text
chr1	s	exon	7	1		-		e
```

Given that row, `STAR 2.7.11b` (`source/GTF.cpp`, L115–119) detects no `transcript_id` token, fabricates `tr_chr1_7_1_0`, and exits `0`. Conversely, `extract_junctions_configured` in `rustar-aligner` (`src/junction/gtf.rs`, L189–194) treats a missing `transcript_id` as fatal, printing `Error: GTF parsing error: Exon missing transcript_id attribute` and exiting with status `1`.

Secondary cell `c387698` reaches the exact same Rust error on line 3 (`c\t\texon\t0\t3\t\t-\t\tg`). Because column 2 is blank on that line, `STAR` shifts tokens and never recognizes it as an exon ([GTF-02](../GTF-02/)), though `STAR` subsequently segfaults on lines 1–2 due to out-of-bounds exon coordinates ([GTF-15](../GTF-15/)).

## Experimental Verification

Controlled tests in `evidence/` (build identifiers explained in [`../METHODS.md`](../METHODS.md)) confirm standalone behavior and patch parity:

- **Single-change probe (`g07`):** On a well-formed exon carrying `gene_id` without `transcript_id`, `rustar` exits `1` whereas `STAR` writes fallback name `tr_chr2_501_600_2`.
- **Ported GTF verification (`v_gtf` / `p1`):** Replacing `rustar`'s GTF pipeline with the C++ port (`v_gtf`, plus two `sjdb` patches in `p1`) produces byte-identical index files (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`) across all 52 GTF cells in which `STAR` exits `0` (`evidence/out/sig_p1.txt`).
- **Real-world context:** Practical occurrences match those documented under `Y3-5` (such as partial or converted annotations lacking `transcript_id` on every exon feature).

## Reproducing Locally

Run `./run.sh` to invoke both indexers on `c387692`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Results populate `out/star/` and `out/rustar/` within seconds. Because `rustar_ref` aborts before writing index files, `observed/run.log` reports differences across the entire index directory:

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

Applying the Rust patch bundles brings exit status and index tables into full agreement:

| C++ Binary | Rust Binary | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, rustar error exit |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Tag `_ref` indicates unmodified builds, `rustar_ALLRS` includes the initial 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` includes all 13 C++ patches. Comparison ignores logs, timings, `@PG`/`@CO` headers, `-nan%` lines in `Log.final.out`, mate ordering, and runs where both tools fail.

## Remediation and Files

Bundled [`fix.diff`](fix.diff) (`patch -p1` on `rustar 32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `src/junction/star_gtf.rs` (hooked into `GenomeIndex::build_prep` and `generate_streaming` along the `genomeGenerate` path). Built standalone across all 107 witnesses, [`fix.diff`](fix.diff) resolves `GTF-04` as well as [GTF-01](../GTF-01/)–[GTF-03](../GTF-03/) and [GTF-05](../GTF-05/)–[GTF-16](../GTF-16/); conversely, the shared `fix.diff` in [GTF-01](../GTF-01/)–[GTF-03](../GTF-03/), [GTF-05](../GTF-05/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) also eliminates `GTF-04` (see [`../dedup/`](../dedup/)).

| Item | Role |
|---|---|
| `genome.fa` | Reference FASTA |
| `raw.gtf` | Fuzzed GTF input (`c387692`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Encoded fuzz witness |
| `run.sh` | Harness script running `genomeGenerate` on both sides |
| `observed/` | Unmodified `run.log`, small output artifacts, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Supporting logs and experimental tables |
| `meta.json` | Structured witness metadata |
