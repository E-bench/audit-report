# GTF-03: Normalization-Based vs. Delimiter-Split GTF Attribute Parsing

Attribute extraction in column 9 diverges whenever tags omit separating spaces, contain embedded spaces or quotes, use `=`, or spill past an extra TAB. Not cataloged as a standalone witness in the 119-witness formal baseline, `DATAPOINTS.md`, or `rustar`'s `DIVERGENCE.md`, this gap generalizes the `Y3-6` (`key=value`) mechanism to broader attribute syntax, with `rustar-aligner` (`32fbbc1`) implementing a narrower parser than `STAR 2.7.11b`. Bundled witness `c387750` (`raw.gtf`, decoded from `case.bin`) reproduces the mismatch under default CLI options without co-occurring defects.

## How Attribute Values Diverge

Ten cells in `../results/analysed_reproducers.tsv` carry `GTF-03` as their primary cause (`c387717`, `c387720`, `c387730`, `c387736`, `c387737`, `c387739`, `c387742`, `c387743`, `c387749`, `c387750`). Another 21 cells include it as a secondary factor (`c387703`, `c387707`, `c387708`, `c387709`, `c387713`, `c387715`, `c387716`, `c387722`, `c387723`, `c387725`, `c387726`, `c387727`, `c387731`, `c387732`, `c387733`, `c387735`, `c387738`, `c387740`, `c387741`, `c387744`, `c387747`). Four minimal inputs illustrate the mismatch:

- `chr1\ts\texon\t6\t31\t.\t-\t.\tgene_id\"G1;transcript_id G1.t1;` (`c387739` line 1): `STAR` extracts gene `G1`, whereas `rustar` drops the spaceless `gene_id"G1` pair and writes an empty gene.
- `transcript_id "` (empty value): `STAR` finds no token and generates `tr_chr1_8_9_2`; `rustar` keeps an empty transcript string.
- `...\tgene_id 1;transcript_id G f` (`c387750` line 3): `STAR` stops at the space (`G`), while `rustar` retains `G f`.
- `chr1\ts\texon\t6\t31\t.\t-\t.\tgene_id 2;transcript_id #\"1` (`c387749`): `STAR` turns `"` into a space and reads `#`, whereas `rustar` strips only outer quotes and keeps `#"1`.

Inside `source/GTF.cpp`, `STAR` runs four character-replacement passes (L92–97) converting `;`, `=`, `\t`, and `"` into `' '`. Searching `" " + attr1 + " "` (L104–113), it then takes the next contiguous non-space word as the attribute value. Because empty keys collapse into spaces, `gene_id;transcript_id G5.t2` makes `STAR` assign `"transcript_id"` as `gene_id` (`c387727`, `c387731`). Meanwhile, `src/junction/gtf.rs` in `rustar` inspects only TAB field 9 (L131), ignoring attributes past a ninth TAB. Calling `parse_attributes` (L146–171) via `split(';')`, `splitn(2, ' ')`, and `trim_matches('"')`, it discards pairs without a space while preserving internal spaces or quotes.

## Running the Witness

Invoke `./run.sh` with both aligner paths:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution completes in seconds and populates `out/star/` and `out/rustar/`. Unmodified builds produce `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: genomeParameters.txt
differs: Log.out
differs: transcriptInfo.tab
```

Evaluating all four build pairs confirms resolution under the Rust patch sets:

| `STAR` Build | `rustar` Build | Comparison Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/transcriptInfo.tab` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Unmodified binaries use `_ref`, `rustar_ALLRS` applies the first 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Excluded from comparison are runtime logs, timings, `@PG`/`@CO` headers, `-nan%` lines in `Log.final.out`, mate ordering, and runs where both programs error out.

## Validation Experiments, Real-World Impact, and Fix

Experimental runs in `evidence/out/exp_e_gt1_*` and model ablations (build glossary in [`../METHODS.md`](../METHODS.md)) verify each rule:

- **Hand-built probes:** Spaceless `gene_id"G2";transcript_id"T2";` (`g06`) aborts `rustar` with `Exon missing transcript_id attribute` while `STAR` reads both IDs; space-containing values (`g06b`) yield `T2` / `G` in `STAR` versus `T2 x` / `G 2` in `rustar`; `transcript_id ""` (`g06c`) produces `tr_chr2_501_600_2` versus `""`; TAB-separated attributes (`g06e`) drop `gene_id` in `rustar`; standard unquoted attributes (`g06d`) match identically.
- **Builder ablation (`chain_gtf.py`):** Stepping from `M2` to `M3`—plugging `rustar`'s attribute parser into `STAR`'s table builder—changes output tables on all 10 primary cells. Whenever `gene_id` is lost on a non-initial exon of a multi-exon transcript, `rustar` masks that loss because it takes `gene_id` solely from the first exon ([GTF-07](../GTF-07/)), accounting for cells listed as secondary.
- **GTF port parity (`v_gtf` / `p1`):** Across all 52 GTF cells where `STAR` exits `0`, `rustar` with the ported GTF module and two `sjdb` patches matches every index file byte for byte (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`; see `evidence/out/sig_p1.txt`).

Real-world annotations trigger `GTF-03` via GFF3 `key=value` formatting (`Y3-6`), spaces or semicolons inside gene names or descriptions, converter-generated `transcript_id ""` placeholders, or TAB-delimited extra tags. Either `parse_attributes` can be rewritten to mirror `STAR`'s character-normalization scan, or [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) can be applied. That unified patch adds `src/junction/star_gtf.rs` (wired into `GenomeIndex::build_prep` / `generate_streaming` for `genomeGenerate` only); standalone across all 107 witnesses, it resolves `GTF-03` plus [GTF-01](../GTF-01/), [GTF-02](../GTF-02/), and [GTF-04](../GTF-04/)–[GTF-16](../GTF-16/), while the shared `fix.diff` in [GTF-01](../GTF-01/), [GTF-02](../GTF-02/), [GTF-04](../GTF-04/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) likewise resolves `GTF-03` ([`../dedup/`](../dedup/)).

## Directory Inventory

| File | Description |
|---|---|
| `genome.fa` | Genome FASTA input |
| `raw.gtf` | Fuzzed GTF file (`c387750`) |
| `fix.diff` | Unified Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz testcase |
| `run.sh` | Execution script comparing index outputs |
| `observed/` | Baseline `run.log`, small output tables, and patched `run_<STAR build>_<rustar build>.log` traces |
| `evidence/` | Ablation scripts and experimental logs |
| `meta.json` | Structured metadata for `GTF-03` |
