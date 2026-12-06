# GTF-10: Out-of-Range and Unknown-Chromosome Exons Kept by `rustar` to Form Spurious Junctions

Exon rows that extend beyond their chromosome's length or reference a contig absent from `genome.fa` are discarded by `STAR 2.7.11b` yet retained by `rustar-aligner` (`32fbbc1`) during splice-junction extraction. Within the 119-witness formal baseline, those two checks correspond to `Y3-2` (coordinate past chromosome end) and `Y3-4` (unindexed chromosome name), with fault resting on the Rust port. Bundled witness `c387714` (`raw.gtf`, decoded from `case.bin` under default flags) combines one exon of each kind and also involves [GTF-02](../GTF-02/).

## Build Matrix and Harness Output

Four build pairings were evaluated on `c387714`:

| `STAR` Executable | `rustar` Executable | Comparison |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/sjdbInfo.txt` differs; `idx/sjdbList.out.tab` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Baseline binaries carry `_ref`; `rustar_ALLRS` applies the first 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Harness checks disregard runtime logs, execution timings, `@PG`/`@CO` headers, `-nan%` lines in `Log.final.out`, mate ordering, and runs where both binaries exit non-zero.

Run `./run.sh` to reproduce locally:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Both indexers finish in seconds, writing `out/star/` and `out/rustar/`. Unmodified builds record `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: Genome
differs: genomeParameters.txt
differs: Log.out
differs: SA
differs: sjdbInfo.txt
differs: sjdbList.out.tab
```

## Per-Transcript Contig Resolution Without Bounds Filtering

In `../results/analysed_reproducers.tsv`, `c387714` is the sole cell with `GTF-10` as its primary cause, while seven cells include it as a secondary contributor (`c387696`, `c387704`, `c387705`, `c387709`, `c387711`, `c387712`, `c387713`). Lines 1–2 of `c387714` supply both invalid rows under transcript `G5.t1` (against an 8,000-base `chr2` and no contig named `1`):

```text
chr2		exon	7	9855		+		transcript_id G5.t1
1		exon	10546	1		+		transcript_id G5.t1
```

On that input, `rustar` fabricates splice junction `chr2 9856 10545 +`, altering `Genome`, `SA`, `sjdbInfo.txt`, and `sjdbList.out.tab`, whereas `STAR` inserts zero junctions. Why? Inside `source/GTF.cpp`, `STAR` skips unknown contigs at L76–80 and skips rows with `ex2 > chrLength` at L85–90. (Because column 2 is also empty in `c387714`, whitespace tokenization in [GTF-02](../GTF-02/) keeps `STAR` from even seeing those two lines as exons; either way, both disappear.)

By contrast, `src/junction/gtf.rs` in `rustar-aligner` resolves the target chromosome once per transcript from `exons[0]` (L208–213) and maps all exons of `G5.t1` onto `chr2` without testing coordinates against contig length (L225–256; compare `src/quant/transcriptome.rs` L277–304). Thus exon 1 (`7–9855` past 8,000-bp `chr2`) and exon 2 (`10546–1` on missing contig `1`) both land on `chr2` and bridge an intron between `9856` and `10545`.

## Experimental Checks, Real-Data Scope, and Fix

Isolated hand variations (`evidence/`, with build names documented in [`../METHODS.md`](../METHODS.md)) separate `Y3-4` from `Y3-2`:

- **Unknown contig (`g11`):** Adding an exon on unindexed `chrZ` to `T1` makes `rustar` insert junction `chr1 401-500` while dropping `T1` from transcriptome tables.
- **Overhanging end (`g12`):** Placing exon `chr1 11901-12100` on a 12,000-bp `chr1` makes `rustar` insert junction `chr1 401-11900`.
- **Ported GTF parity (`v_gtf` / `p1`):** With the C++ GTF port and two `sjdb` patches, `rustar` matches `STAR` byte for byte across `Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, and `exonGeTrInfo.tab` on all 52 GTF cells where `STAR` exits `0` (`evidence/out/sig_p1.txt`).

Pairing an annotation release with a mismatched genome build (`Y3-2`) or a primary-assembly FASTA stripped of unplaced scaffolds (`Y3-4`) routinely triggers this condition. Bundled [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `src/junction/star_gtf.rs` (`GenomeIndex::build_prep` / `generate_streaming`, `genomeGenerate` path only). Tested standalone across all 107 witnesses, [`fix.diff`](fix.diff) resolves `GTF-10` plus [GTF-01](../GTF-01/)–[GTF-09](../GTF-09/) and [GTF-11](../GTF-11/)–[GTF-16](../GTF-16/), while the shared `fix.diff` in [GTF-01](../GTF-01/)–[GTF-09](../GTF-09/), [GTF-11](../GTF-11/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) reciprocally removes `GTF-10` ([`../dedup/`](../dedup/)).

## Case Directory Inventory

| Entry | Contents |
|---|---|
| `genome.fa` | Reference FASTA (`chr2` = 8,000 bp) |
| `raw.gtf` | Fuzzed GTF input (`c387714`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Decoded fuzz witness source |
| `run.sh` | Script building both indexes and comparing artifacts |
| `observed/` | Baseline `run.log`, small output files, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Hand-variation logs and verification tables |
| `meta.json` | Structured metadata |
