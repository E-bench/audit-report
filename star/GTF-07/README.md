# GTF-07: Per-Exon vs. Per-Transcript `gene_id` Ownership

Whenever exon rows sharing a single `transcript_id` carry distinct `gene_id` attributes, `STAR 2.7.11b` and `rustar-aligner` (`32fbbc1`) diverge because they attach genes at different levels of the annotation hierarchy. Absent from the 119-witness formal baseline, `DATAPOINTS.md`, and `rustar`'s `DIVERGENCE.md`, this newly identified data-model split lies on the Rust side. Bundled witness `c387715` (`raw.gtf`, decoded from `case.bin` under default flags) also contains [GTF-03](../GTF-03/).

## Source-Code Walkthrough and Minimal Input

Three analyzed cells in `../results/analysed_reproducers.tsv` owe their primary divergence to `GTF-07` (`c387715`, `c387716`, `c387735`), while seven others include it as a secondary cause (`c387703`, `c387717`, `c387720`, `c387727`, `c387730`, `c387731`, `c387736`). Both indexers store gene links differently. Inside `source/GTF.cpp` (L147–156), `STAR` records `exonLoci[exonN][exG]=geneIDnumber[exAttr[1]]` independently on every exon row, then propagates each exon's gene number into `exonGeTrInfo.tab`, `sjdbList.fromGTF.out.tab`, and `transcriptInfo.tab` (`source/GTF_transcriptGeneSJ.cpp`, L41, L100, L132, writing the final exon's gene into `transcriptInfo.tab`'s last column). File order governs the Rust port instead. Specifically, `src/quant/transcriptome.rs` (L350–370) inspects `first.attributes.get(gene_tag)` once and interns a single gene index for the entire transcript from its initial exon line.

Cell `c387735` shows the resulting table split cleanly, where transcript `G1.t1` spans three exons tagged `gene_id G1`, `gene_id\"G2`, and `gene_id\"G1`:

- Within `exonGeTrInfo.tab` (column 4), exon `1018–1123` appears as `1017 1122 2 1 0` under `STAR` versus `1017 1122 2 0 0` under `rustar`.
- Across `sjdbList.fromGTF.out.tab` (column 5), splice junctions read `chr1 322 1017 - 2` and `chr1 1124 1805 - 1` under `STAR`, whereas `rustar` assigns gene `1` to both.
- Whenever a secondary `gene_id` never appears on any transcript's initial exon, `geneInfo.tab` in `STAR` also lists more genes than `rustar`.

## Local Test Harness

Run `./run.sh` to build indexes on bundled witness `c387715`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are written. Unmodified binaries produce `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: exonGeTrInfo.tab
differs: genomeParameters.txt
differs: Log.out
```

Across all four tested binary pairs, Rust patches eliminate the discrepancy:

| C++ Build | Rust Build | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/exonGeTrInfo.tab` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Baseline binaries end in `_ref`; `rustar_ALLRS` applies the first 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Excluded from diffing are logs, timings, `@PG`/`@CO` headers, `-nan%` in `Log.final.out`, mate ordering, and runs where both tools fail.

## Supporting Evidence and Resolution

Controlled probe `g15` gives exon 2 of `T1` `gene_id "G9"` after exon 1's `G1`: `STAR` lists both `G1` and `G9` in `geneInfo.tab`, writes gene `1` for exon 2 in `exonGeTrInfo.tab`, assigns gene `2` to the junction, and records gene `1` in `transcriptInfo.tab`, whereas `rustar` retains only `G1`. With the GTF port (`v_gtf` plus two `sjdb` patches in `p1`; see [`../METHODS.md`](../METHODS.md)), all 52 GTF cells where `STAR` exits `0` match byte for byte across `Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, and `exonGeTrInfo.tab` (`evidence/out/sig_p1.txt`).

Curated Ensembl or GENCODE releases keep one `gene_id` per `transcript_id`, though merged or hand-edited GTFs can mix two gene IDs under a shared transcript name. Bundled [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `src/junction/star_gtf.rs` (wired into `GenomeIndex::build_prep` / `generate_streaming` for `genomeGenerate` only). Standalone across all 107 witnesses, [`fix.diff`](fix.diff) resolves `GTF-07` alongside [GTF-01](../GTF-01/)–[GTF-06](../GTF-06/) and [GTF-08](../GTF-08/)–[GTF-16](../GTF-16/), and the shared `fix.diff` in [GTF-01](../GTF-01/)–[GTF-06](../GTF-06/), [GTF-08](../GTF-08/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) removes `GTF-07` as well ([`../dedup/`](../dedup/)).

| Entry | Purpose |
|---|---|
| `genome.fa` | Reference genome FASTA |
| `raw.gtf` | Fuzzed annotation (`c387715`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz input |
| `run.sh` | Index-generation harness |
| `observed/` | Unmodified `run.log`, small output tables, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Probe logs and comparison tables |
| `meta.json` | Structured witness record |
