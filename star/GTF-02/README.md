# GTF-02: Consecutive TABs in Malformed GTF Lines Shift Columns in `STAR`

Whenever an exon row leaves a TAB-delimited column empty instead of writing placeholder `.`, `STAR 2.7.11b` collapses adjacent TABs as a single whitespace run and shifts every subsequent column leftward. Meanwhile, `rustar-aligner` (`32fbbc1`) splits strictly on `'\t'` and reads each column at its true position. Absent from the 119-witness formal baseline, `DATAPOINTS.md`, and `rustar`'s `DIVERGENCE.md`, this defect is the mirror image of `Y12-8` (space-delimited columns, where `rustar` drops rows that `STAR` accepts): here `STAR` silently corrupts or discards rows that `rustar` honors. Bundled witness `c387728` (`raw.gtf`, decoded from `case.bin` under default flags) also exhibits [GTF-05](../GTF-05/).

## Minimal Triggers and Column-Shift Mechanics

Across `../results/analysed_reproducers.tsv`, `GTF-02` is the primary root cause in 17 cells (`c387694`, `c387705`, `c387708`, `c387709`, `c387711`, `c387712`, `c387713`, `c387718`, `c387723`, `c387725`, `c387728`, `c387729`, `c387732`, `c387733`, `c387740`, `c387746`, `c387747`). Twelve additional cells include it as a secondary factor (`c387692`, `c387696`, `c387698`, `c387700`, `c387703`, `c387704`, `c387707`, `c387714`, `c387720`, `c387724`, `c387727`, `c387730`). Which output tables break depends on the empty field's position:

- **Blank source (column 2):** Given `chr1\t\texon\t6\t95\t\t-\t\tgene_id G1;transcript_id G1.t1` (`c387708` line 1), `STAR`'s third whitespace token becomes `6` rather than `exon`. Consequently, `STAR` ignores the row while `rustar` indexes exon `6–95` of `G1.t1`.
- **Omitted score (column 6) or frame (column 8):** On `chr1\tf\texon\t3\t21\t.\t-\t\ttranscript_id G` (`c387746`), `STAR` consumes `transcript_id` as column 8 (`ddd2`), misses `" transcript_id "` during attribute lookup, and invents `tr_chr1_3_21_0` (`MissingGeneID`), whereas `rustar` records transcript `G`. Whenever column 6 is empty, `STAR` also reads column 8 or attribute text as strand (`0` instead of `-`).

At the source level, `source/GTF.cpp` (L71–72, L84) relies on `istream::operator>>`, treating any sequence of spaces and TABs as one delimiter. Conversely, `src/junction/gtf.rs` (L108, L117–131) calls `line.split('\t')`, preserving empty slices at their exact column indices.

## Controlled Probes and Attribution Checks

Supporting experiments under `evidence/` (with build nomenclature documented in [`../METHODS.md`](../METHODS.md)) trace each shifted column:

- **Targeted GTF edits (`evidence/out/exp_e_gt1_*`):** Clearing column 2 (`g03`) costs `STAR` one exon and junction `chr2 601-700`; clearing score (`g03b`) flips `T2`'s strand to `0` and sets `MissingGeneID` on that exon; clearing frame (`g03c`) loses `gene_id` (`MissingGeneID`); replacing TABs with spaces (`g04`, matching `Y12-8`) causes `rustar` to skip the line instead.
- **Interaction with `ALN-57` (`c387694`):** Because `rustar` retains line 1 despite an empty source field, it constructs splice junction `chr1 2-5` and then aborts with `donor underflows` (`ALN-57`); `STAR` skips line 1 and builds zero junctions.
- **Token-vs-TAB attribution (`evidence/model/chain_gtf.py`):** Feeding genuine TAB-split columns into `STAR`'s downstream table builder alters output tables across all 17 primary cells.
- **Full-suite byte parity (`evidence/out/sig_p1.txt`):** Building `rustar` with the GTF port (`v_gtf`, plus two `sjdb` patches in `p1`) achieves byte-for-byte identity across every index artifact (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`) on all 52 GTF cells where `STAR` exits `0`.

Custom GFF-to-GTF scripts occasionally leave source, score, or frame blank rather than `.`, causing `STAR` to silently drop exons or corrupt strand and gene assignments while `rustar` follows the column layout.

## Build Matrix and Local Execution

Execute `./run.sh` to build both genome indexes on `c387728`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs appear in `out/star/` and `out/rustar/` in seconds. Unmodified runs record `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: exonGeTrInfo.tab
differs: geneInfo.tab
differs: genomeParameters.txt
differs: Log.out
differs: sjdbInfo.txt
differs: sjdbList.fromGTF.out.tab
differs: sjdbList.out.tab
differs: transcriptInfo.tab
```

Across reference and patched builds, parity holds as soon as the Rust patch set is present:

| C++ Build | Rust Build | Comparison |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/exonGeTrInfo.tab` differs; `idx/geneInfo.tab` differs; `idx/sjdbInfo.txt` differs; `idx/sjdbList.fromGTF.out.tab` differs; `idx/sjdbList.out.tab` differs; 1 more files |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Here `_ref` designates baseline binaries, `rustar_ALLRS` applies the first 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Diffs skip runtime logs, timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate ordering, and runs where both tools fail.

## Patch Scope and Workspace Layout

Properly fixing `STAR` would split columns 1–8 strictly on `'\t'`. To enforce byte-for-byte `STAR` compatibility in `rustar`, [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) adds `src/junction/star_gtf.rs`—porting `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `GenomeIndex::build_prep` / `generate_streaming` along the `genomeGenerate` path. Applied alone across all 107 witnesses, [`fix.diff`](fix.diff) eliminates `GTF-02` together with [GTF-01](../GTF-01/), [GTF-03](../GTF-03/)–[GTF-16](../GTF-16/), and the identical patch in [GTF-01](../GTF-01/), [GTF-03](../GTF-03/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) removes `GTF-02` as well (see [`../dedup/`](../dedup/)).

| Path | Contents |
|---|---|
| `genome.fa` | Reference FASTA |
| `raw.gtf` | Fuzzed annotation (`c387728`) |
| `fix.diff` | Rust compatibility patch (`patch -p1` against `32fbbc1`) |
| `case.bin` | Binary fuzz input decoded into workspace files |
| `run.sh` | Driver script comparing `STAR` and `rustar` index outputs |
| `observed/` | Baseline `run.log`, small output tables, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Attribution models (`chain_gtf.py`) and experiment outputs |
| `meta.json` | Machine-readable case record |
