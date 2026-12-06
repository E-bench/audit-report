# GTF-11: Equal-Start Exon Ties Ordered by End Coordinate in `STAR` vs. File Order in `rustar`

Whenever a single transcript lists two exons sharing an identical start coordinate, `STAR 2.7.11b` orders them in `exonInfo.tab` by ascending end coordinate while `rustar-aligner` (`32fbbc1`) preserves their input order. Absent from the 119-witness formal baseline, `DATAPOINTS.md`, and `rustar`'s `DIVERGENCE.md`, this newly found tie-breaking discrepancy lies in `rustar-aligner`, though it stays harmless on non-overlapping annotations. Bundled witness `c387738` (`raw.gtf`, decoded from `case.bin` under default flags) also involves [GTF-03](../GTF-03/).

## Tie-Breaking Sort Keys and Minimal Trigger

Two cells in `../results/analysed_reproducers.tsv` trace primarily to `GTF-11` (`c387738`, `c387741`), and eight additional cells include it alongside other causes (`c387703`, `c387716`, `c387717`, `c387720`, `c387739`, `c387740`, `c387742`, `c387743`). Minimal witness `c387738` lists exon `2550–2771` ahead of exon `2550–2713` within transcript `G1.t1`. Consequently, `exonInfo.tab` rows—and their third column tracking cumulative transcript length—diverge:

- `STAR 2.7.11b`: `2544 2707 90` followed by `2544 2765 254`.
- `rustar-aligner`: `2544 2765 90` followed by `2544 2707 312`.

Why do ties flip? During `STAR`'s second sort in `source/GTF_transcriptGeneSJ.cpp` (L84), `qsort(extrLoci, ..., funCompareArrays<uint64,5>)` compares a five-element tuple—`(transcript start, transcript end, transcript, exon start, exon end)`—using exon end as the final tie-breaker. (Note that `STAR`'s earlier pass, `funCompareUint2` at L31, compares only transcript and exon start, leaving ties up to `qsort`; under `glibc`, that pass stayed stable across every run here.) Meanwhile, `src/quant/transcriptome.rs` (L308) calls Rust's stable `recs.sort_by_key(|r| r.start)`, retaining GTF file order whenever starts match.

## Experimental Verification

Controlled tests in `evidence/` (build notation in [`../METHODS.md`](../METHODS.md)) confirm that only `exonInfo.tab` shifts:

- **Duplicate-start probe (`g16`):** Placing exons `101–200` and `101–150` in `T1` produces `0 49 0` / `0 99 50` in `STAR`'s `exonInfo.tab` versus `0 99 0` / `0 49 100` in `rustar`, while every other index file remains identical.
- **Ported GTF verification (`v_gtf` / `p1`):** Compiling `rustar` with the ported GTF module and two `sjdb` patches yields byte-identical index outputs (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`) across all 52 exit-`0` GTF cells (`evidence/out/sig_p1.txt`).
- **Practical occurrence:** Rare—only annotations that duplicate an exon start coordinate with distinct end positions inside one transcript hit this tie-breaker.

## Reproducing the Divergence

Invoke `./run.sh` to build both genome indexes on `c387738`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are populated. Unmodified builds emit `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: exonInfo.tab
differs: genomeParameters.txt
differs: Log.out
```

Patched Rust builds eliminate the difference across all tested combinations:

| `STAR` Build | `rustar` Build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/exonInfo.tab` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Tag `_ref` denotes unmodified binaries, `rustar_ALLRS` applies the first 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Diffing excludes runtime logs, wall-clock timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate ordering, and runs where both tools fail.

## Remediation and Directory Contents

Changing L308 of `src/quant/transcriptome.rs` to sort by `(r.start, r.end)` fixes this tie-breaker directly. Alternatively, bundled [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `src/junction/star_gtf.rs` (`GenomeIndex::build_prep` / `generate_streaming`, `genomeGenerate` only); standalone across all 107 witnesses, [`fix.diff`](fix.diff) removes `GTF-11` alongside [GTF-01](../GTF-01/)–[GTF-10](../GTF-10/) and [GTF-12](../GTF-12/)–[GTF-16](../GTF-16/), and the shared `fix.diff` in [GTF-01](../GTF-01/)–[GTF-10](../GTF-10/), [GTF-12](../GTF-12/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) removes `GTF-11` too ([`../dedup/`](../dedup/)).

| File | Description |
|---|---|
| `genome.fa` | Reference FASTA |
| `raw.gtf` | Fuzzed GTF file (`c387738`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Binary fuzz input |
| `run.sh` | Harness running `genomeGenerate` on both tools |
| `observed/` | Unmodified `run.log`, small output tables, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Probe logs and verification tables |
| `meta.json` | Structured witness metadata |
