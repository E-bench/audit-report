# GTF-06: Non-`+`/`-` Strand Symbols Stored as `0` in `STAR` Yet Mapped to `1` in `rustar`

Whenever column 7 of an exon row holds any token other than `'+'` or `'-'`, `STAR 2.7.11b` encodes numeric strand `0` (unstranded) while `rustar-aligner` (`32fbbc1`) encodes `1` (plus strand) in its transcriptome tables. Both trigger and mechanism match `Y3-1` in the 119-witness formal baseline (documented there with `'.'`), placing fault on `rustar-aligner`. Bundled witness `c387734` (`raw.gtf`, decoded from `case.bin` under default flags) also exhibits [GTF-12](../GTF-12/).

## How Transcriptome Tables Diverge

In `../results/analysed_reproducers.tsv`, `c387734` is the sole primary-cause cell for `GTF-06`, while `c387725` (strand `'8'`) and `c387737` (strand byte `0x7f`) include it as a secondary factor. Minimal witness `c387734` places `'$'` in column 7:

```text
chr1	s	exon	6	31	.	$	.	gene_id 2;transcript_id G
```

On that input, column 5 of `transcriptInfo.tab` and column 3 of `exonGeTrInfo.tab` contain `0` in `STAR` versus `1` in `rustar`. Inside `source/GTF.cpp` (L138–144), `STAR` maps `'+'` to `1`, `'-'` to `2`, and everything else to `0`. Although `rustar`'s junction extractor maps unknown strand tokens to `0` (`src/junction/gtf.rs`, L216–220), its transcriptome builder in `src/quant/transcriptome.rs` (L345–348) falls back to `_ => 1u8`. Note that across many other fuzzed GTF cells, `STAR` outputs strand `0` for unrelated causes—either reading strand from a shifted token ([GTF-01](../GTF-01/), [GTF-02](../GTF-02/)) or reading uninitialized memory ([GTF-16](../GTF-16/)).

## Running the Witness

Execute `./run.sh` to build both indexes and inspect differences:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution takes seconds and writes `out/star/` plus `out/rustar/`. Unmodified binaries generate `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: exonGeTrInfo.tab
differs: genomeParameters.txt
differs: Log.out
differs: sjdbInfo.txt
differs: sjdbList.out.tab
differs: transcriptInfo.tab
```

Testing across the cumulative patch matrix shows complete parity once Rust patches apply:

| `STAR` Binary | `rustar` Binary | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/exonGeTrInfo.tab` differs; `idx/sjdbInfo.txt` differs; `idx/transcriptInfo.tab` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Unmodified binaries use `_ref`; `rustar_ALLRS` applies the first 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Diffing omits log output, timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate ordering, and runs where both tools fail.

## Validation, Downstream Impact, and Patch

Experimental checks in `evidence/` (build conventions in [`../METHODS.md`](../METHODS.md)) confirm the strand discrepancy:

- **Unstranded two-exon probe (`g09`):** Giving two exons strand `'.'` yields `0` vs. `1` in `transcriptInfo.tab` and `'.'` vs. `'+'` in `sjdbList.fromGTF.out.tab`.
- **Full GTF-port check (`v_gtf` / `p1`):** Across all 52 exit-`0` GTF cells, `rustar` compiled with the GTF port and two `sjdb` patches matches `STAR` byte for byte in every index file (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`; see `evidence/out/sig_p1.txt`).

Real-data relevance matches `Y3-1` (valid GTF rows using `.` for features of unknown strand). Bundled [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `src/junction/star_gtf.rs` (wired into `GenomeIndex::build_prep` / `generate_streaming` for `genomeGenerate`). Standalone across all 107 witnesses, [`fix.diff`](fix.diff) eliminates `GTF-06` along with [GTF-01](../GTF-01/)–[GTF-05](../GTF-05/) and [GTF-07](../GTF-07/)–[GTF-16](../GTF-16/); reciprocally, the identical `fix.diff` in [GTF-01](../GTF-01/)–[GTF-05](../GTF-05/), [GTF-07](../GTF-07/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) resolves `GTF-06` ([`../dedup/`](../dedup/)).

## Included Files

| File | Contents |
|---|---|
| `genome.fa` | Reference FASTA |
| `raw.gtf` | Fuzzed GTF input (`c387734`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz testcase |
| `run.sh` | Reproduction script running both indexers |
| `observed/` | Baseline `run.log`, small output tables, and patched `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Experimental logs and summary tables |
| `meta.json` | Machine-readable witness summary |
