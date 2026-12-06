# ALN-22 — Literal Encoding of the polyA Adapter Keyword Prevents Tail Trimming

Passing `--clip3pAdapterSeq polyA` instructs STAR 2.7.11b to synthesize a 650-base poly-A adapter and trim 3' A-tracts, whereas `rustar-aligner` (`32fbbc1`) encodes `"polyA"` character-by-character into a 5-base `N N N N A` sequence that matches nothing. Corresponding to known defect `Y8-1` in the 119-witness formal baseline, this unimplemented keyword bug lies in `rustar`.

For 3' RNA-seq, QuantSeq, and single-cell protocols that rely on documented `polyA` tail clipping, `rustar` silently leaves poly-A stretches intact. Applying [`fix.diff`](fix.diff) directly on `32fbbc1` and testing across all 107 witnesses ([`../dedup/`](../dedup/)) eliminates the mismatch.

## Mechanism & Source Comparison

Four single-end reproducer cells (`cells.txt`, drawn from `../results/analysed_reproducers.tsv`) exercise `--clip3pAdapterSeq polyA` on reads ending in `A` (including homopolymer-A reads). Because those reads remain unmapped in both binaries, `Aligned.out.sam` shows no diff while `Log.final.out` diverges across read-length and unmapped tallies:

| Cell ID | STAR `Log.final.out` | rustar `Log.final.out` |
|---|---|---|
| `c225575` | Average input read length `99` | Average input read length `100` |
| `c227839` | Average input read length `0` | Average input read length `1` |
| `c228596` | Length `0`; `"unmapped: other"` `1` | Length `20`; `"mapped to too many loci"` `1` |
| `c228919` | Length `111`; `"unmapped: other"` `1` | Length `140`; `"unmapped: too short"` `1` |

In STAR (`source/ClipMate_initialize.cpp` L13-16), `adSeq=="polyA"` allocates an adapter of `DEF_readSeqLengthMax` (`650`) `A` bases. After trimming, `source/ReadAlign_oneRead.cpp` L14 and L75 update `readLength` and accumulate `statsRA.readBases += readLength[0]+readLength[1]`, reducing `"Average input read length"`. When a 20-base poly-A read in `c228596` is clipped to zero length, seed extraction yields nothing and STAR counts `"unmapped: other"`.

Within `rustar` (`src/clip/mod.rs` L63-67), `encode_base` translates each byte of the option string literally, turning `"polyA"` into `N N N N A`. Because no read tail matches four consecutive `N`s, clipping is skipped; `rustar` then aligns the intact 20-A read in `c228596` across numerous genomic sites and logs `"mapped to too many loci"`.

## Verification Runs

| STAR Binary | rustar Binary | Observed Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Log.final.out`: `% of reads unmapped: other` is `50.00%` (STAR) vs `0.00%` (`rustar`), alongside length/category shifts |
| `STAR_ref` | `rustar_ALLRS` | Identical |
| `STAR_ref` | `rustar_ALL2` | Identical |
| `STAR_fix2` | `rustar_ALL2` | Identical |

Unpatched upstream builds are denoted `_ref`, `rustar_ALLRS` contains the initial 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Standard comparison exclusions—runtime logs, `@PG`/`@CO`, mate record order, `-nan%` in `Log.final.out`, and outputs when both executables fail—are documented in [`../METHODS.md`](../METHODS.md).

Transcript from `observed/run.log` (witness `c228919`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Expanding `"polyA"` into 650 `A`s in [`fix.diff`](fix.diff) was verified in build `y81` (layered onto `ALN-01`, `evidence/class_y81.tsv`) and in `known4` alongside `ALN-21` (`evidence/patches/clipall.diff`): `c225575` and `c228919` match STAR completely, whereas `c227839` and `c228596` differ only on `-nan%` vs `0.00%` (`Y10-2`). Since fixing clipping resolves the unmapped-category shifts on `c228596` and `c228919`, neither cell is an instance of `Y9-4`. Removing `--clip3pAdapterSeq polyA` altogether (`evidence/default_variant.txt`) likewise leaves only `Y10-2`.

## Test Case Artifacts & Usage

Execute [`run.sh`](run.sh) with both binaries specified:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, output files appear under `out/star/` and `out/rustar/`.

| File | Role |
|---|---|
| `annotation.gtf` | Gene annotation GTF |
| `genome.fa` | Reference FASTA |
| `reads_1.fq` | Single-end FASTQ reads (mate 1) |
| `run.sh` | Builds both genome indices, aligns reads, and prints exit codes and diffs |
| `observed/` | `run.log` and small output files from `_ref`, plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | Keyword-expansion patch (`patch -p1` on `rustar` `32fbbc1`) |
| `case.bin` | Decoded fuzzer seed |
| `evidence/` | `class_y81.tsv`, `default_variant.txt`, and `patches/clipall.diff` |
| `meta.json` | Structured witness metadata |
