# GTF-08: Inverted Exon Coordinates (`end < start`) Wrap in `STAR` and Desynchronize Tables From Junctions in `rustar`

Exon intervals whose end coordinate falls below their start coordinate expose defects in both indexers. Absent from the 119-witness formal baseline, `DATAPOINTS.md`, and `rustar`'s `DIVERGENCE.md`, this newly isolated case faults `STAR 2.7.11b` for keeping an impossible interval with 64-bit unsigned wraparound in its tables, and faults `rustar-aligner` (`32fbbc1`) for dropping the transcript from transcriptome tables while still inserting its splice junctions into the genome index. Bundled witness `c387721` (`raw.gtf`, decoded from `case.bin` under default flags) also triggers [GTF-05](../GTF-05/) and [GTF-09](../GTF-09/).

## Reproduction and Observed Output

Invoke `./run.sh` to build both indexes on `c387721`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs are written to `out/star/` and `out/rustar/` in seconds. Unmodified binaries yield `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: exonGeTrInfo.tab
differs: exonInfo.tab
differs: geneInfo.tab
differs: genomeParameters.txt
differs: Log.out
differs: sjdbList.fromGTF.out.tab
differs: transcriptInfo.tab
```

Applying the Rust patch bundles aligns all five diverging index tables:

| `STAR` Binary | `rustar` Binary | Harness Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/exonGeTrInfo.tab` differs; `idx/exonInfo.tab` differs; `idx/geneInfo.tab` differs; `idx/sjdbList.fromGTF.out.tab` differs; `idx/transcriptInfo.tab` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Suffix `_ref` denotes baseline builds, `rustar_ALLRS` applies the first 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Comparison skips logs, timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate ordering, and runs where both programs fail.

## Unsigned Wraparound vs. Split Validation

No analyzed reproducer in `../results/analysed_reproducers.tsv` has `GTF-08` as its sole or primary cause (`0` primary cells), yet 22 cells include it alongside other triggers (`c387692`, `c387693`, `c387696`, `c387698`, `c387699`, `c387700`, `c387701`, `c387703`, `c387704`, `c387706`, `c387707`, `c387710`, `c387711`, `c387712`, `c387713`, `c387718`, `c387719`, `c387721`, `c387723`, `c387724`, `c387725`, `c387726`). Line 2 of `c387721` illustrates the minimal coordinate inversion:

```text
chr1	s	exon	97	5	.	+	.	transcript_id G5.t1
```

Inside `source/GTF.cpp` (L82–90, L153–155), `STAR` checks `ex2 > chrLength` without ever testing `start <= end`. Unsigned arithmetic in `source/GTF_transcriptGeneSJ.cpp` (L108–109) then underflows modulo $2^{64}$—writing `0\t18446744073709551517\t0` into `exonInfo.tab` for an exon at `600–501`—and derives splice junctions from those coordinates.

Meanwhile, `rustar-aligner` validates `abs_end <= abs_start` inside `src/quant/transcriptome.rs` (L313–337), logging `transcript T2 has invalid exon 600-501 — skipping` and omitting the transcript from `transcriptInfo.tab`, `exonInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`, and `sjdbList.fromGTF.out.tab`. Yet `extract_junctions_configured` in `src/junction/gtf.rs` (L223–256) performs no `start <= end` check, so `rustar` still inserts that transcript's splice junctions into the genome index!

## Evidence, Real-Data Context, and Patch Coverage

Probes in `evidence/out/exp_e_gt2_*` (build notation in [`../METHODS.md`](../METHODS.md)) demonstrate both halves of the bug:

- **Single inverted exon (`g10`, `600–501`):** `STAR` lists `T2` with wrapped length; `rustar` omits `T2`.
- **Two-exon transcript with inverted exon 1 (`g10b`, `600–501` and `701–800`):** `STAR` writes junction `chr2 502-700` into `sjdbList.fromGTF.out.tab`, while `rustar`'s `sjdbList.fromGTF.out.tab` omits it—even though `sjdbList.out.tab`, `Genome`, and `SA` match `STAR` because `rustar` still inserted the exact same junction!
- **Ported GTF parity (`v_gtf` / `p1`):** Across all 52 GTF cells where `STAR` exits `0`, `rustar` with `fix.diff` plus two `sjdb` patches matches every index file byte for byte (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`; see `evidence/out/sig_p1.txt`).

Only broken GTF files—such as buggy converters swapping start and end coordinates on minus-strand features—contain `end < start` rows. Skipping such exons with a warning in both pipelines would be cleaner than either current behavior. For exact `STAR` byte parity, [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `src/junction/star_gtf.rs` (`GenomeIndex::build_prep` / `generate_streaming`, `genomeGenerate` only). Built standalone across all 107 witnesses, [`fix.diff`](fix.diff) removes `GTF-08` along with [GTF-01](../GTF-01/)–[GTF-07](../GTF-07/) and [GTF-09](../GTF-09/)–[GTF-16](../GTF-16/), and the shared `fix.diff` in [GTF-01](../GTF-01/)–[GTF-07](../GTF-07/), [GTF-09](../GTF-09/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) removes `GTF-08` too ([`../dedup/`](../dedup/)).

## Bundled Artifacts

| File | Description |
|---|---|
| `genome.fa` | Genome FASTA |
| `raw.gtf` | Fuzzed GTF file (`c387721`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Binary fuzz input |
| `run.sh` | Harness running `genomeGenerate` on both tools |
| `observed/` | Unmodified `run.log`, small output files, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | `exp_e_gt2_*` logs and verification tables |
| `meta.json` | Structured metadata |
