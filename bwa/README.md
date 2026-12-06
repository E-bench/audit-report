# BWA-Family Differential Compatibility and Memory-Safety Audit

Modern accelerated replacements for `bwa mem`—including stock `bwa-mem2` (v2.2.1 and v2.3 `97978f9`), `bwa-mem3` (v0.18.0 `--compat=bwa-mem2`), and `NuBWA` (v1.0.0)—promise identical alignments to upstream baselines. Behind that promise sit aggressive AVX-512 kernels, custom allocators, and asynchronous I/O pipelines. When audited across synthetic repeat matrices, 4,624 differential fuzzing inputs, AddressSanitizer builds, and standalone kernel harnesses, those implementations revealed both compatibility drift and severe memory corruption in stock `bwa-mem2`.

## Audit Architecture

Two complementary investigations live under this directory. Each targets a distinct failure surface:

1. **In [`bwa-mem2-vs-mem3/`](bwa-mem2-vs-mem3/), end-to-end differential runs test SAM compatibility.** Specifically, this campaign compares `bwa-mem3` v0.18.0 (`--compat=bwa-mem2`) against `bwa-mem2` v2.2.1 across 34 CLI option sets (`4,622` archived witnesses) while using `bwa` 0.7.19 as a three-way referee.
2. **Under [`bwa-mem2-ub-and-crashes/`](bwa-mem2-ub-and-crashes/), sanitizer and kernel harnesses expose memory-safety bugs in stock `bwa-mem2` 2.3 (`97978f9`).** Meanwhile, companion tests verify `NuBWA`'s deterministic fixes alongside fuzzed FASTQ and DEFLATE stream decoders.

## Master Findings Matrix

| ID | Severity / Impact | Target & Component | Defect or Behavioral Divergence | Detailed Report |
| --- | --- | --- | --- | --- |
| BWA-01 | **High** — Heap-buffer-overflow write (64 B before heap block) | `bwa-mem2` 2.3 `src/kswv.cpp` (`kswv512_16`, `kswv512_u8`) | Mate-rescue window `> 32,767 bp` (or `0 bp`) narrows `int16_t nrow <= 0`, skipping the DP loop and storing `pimax512` at `rowMax[-1]` | [`long-mate-rescue-oob/README.md`](bwa-mem2-ub-and-crashes/long-mate-rescue-oob/README.md) |
| BWA-02 | **High** — Heap use-after-free write + uninitialized read + abort | `bwa-mem2` 2.3 `src/bwamem.cpp` (`mem_chain2aln_across_reads_V2`) | Mid-read `realloc` of `srtgg` above ~`4,000` seeds/read leaves `srtg` dangling into freed memory; 3 corpus cases diverge by allocator, 2 abort under `jemalloc` | [`realloc-dangling-pointer/README.md`](bwa-mem2-ub-and-crashes/realloc-dangling-pointer/README.md) |
| BWA-03 | **High** — Heap-buffer-overflow write (`enc_qdb`) | `bwa-mem2` 2.3 `src/bwamem.cpp` (`collect_and_chain` / `mem_collect_smem`) | Sharing `wsize_mem[tid]` between `matchArray` and `enc_qdb` skips `enc_qdb` growth on a subsequent longer-read block after SMEM-heavy expansion | [`smem-buffer-bounds/README.md`](bwa-mem2-ub-and-crashes/smem-buffer-bounds/README.md) |
| BWA-04 | **High** — Data loss + uninitialized struct read | `bwa-mem2` 2.3 `src/bwamem.cpp` (`mem_collect_smem`) | Pre-pass-3 `matchArray` reallocation copies only `num_smem1` elements, discarding `num_smem2` pass-2 seeds and leaving that slice uninitialized | [`smem-buffer-bounds/README.md`](bwa-mem2-ub-and-crashes/smem-buffer-bounds/README.md) |
| BWA-05 | **Medium** — Signed `int16_t` wrap & heap buffer under-read | `bwa-mem2` 2.3 `src/kswv.cpp` (`kswv512_16`, `kswv512_u8`) | Runner-up `score2` upper bound `high = te + val` wraps negative near `te = 32,767`, scanning negative `rowMax` indices | [`long-mate-rescue-oob/README.md`](bwa-mem2-ub-and-crashes/long-mate-rescue-oob/README.md) |
| BWA-06 | **Medium** — Uninitialized DP read + `int16_t` loop-overflow trap | `bwa-mem2` 2.3 `src/bandedSWA.cpp` (`smithWaterman*_16`) | Boundary cell `F[ncol]` is never zeroed, and trailing SIMD lanes retain stale `h0`/`idr`/`idq` descriptors; naive `j <= ncol` overflows `int16_t j` at `ncol = 32,767` | [`banded-sw-uninit/README.md`](bwa-mem2-ub-and-crashes/banded-sw-uninit/README.md) |
| BWA-07 | **Medium** — Corpus aborts and timeouts (92 runs) | `bwa-mem2` 2.3 (`mem` pipeline) | Beyond the 3 `srtgg` UAF inputs, stock `bwa-mem2` aborts or times out on 92 additional cases in the 4,624-case fuzzing corpus | [`realloc-dangling-pointer/README.md`](bwa-mem2-ub-and-crashes/realloc-dangling-pointer/README.md) |
| BWA-08 | **Medium** — Broken `--compat=bwa-mem2` contract & `bwa` drift | `bwa-mem2` v2.2.1 & `bwa-mem3` v0.18.0 | Single-end reads inside `>= 50–100` copy tandem repeats are left unmapped by `bwa-mem2` (departing from `bwa` 0.7.19) yet mapped at `MAPQ=0` by `bwa-mem3 --compat=bwa-mem2` (`2,771` cases, plus `1,698` `-a`/`-z` count mismatches) | [`bwa-mem2-vs-mem3/README.md`](bwa-mem2-vs-mem3/README.md) |
| BWA-09 | **Low / Medium** — Non-default CLI option divergences | `bwa-mem2` v2.2.1 & `bwa-mem3` v0.18.0 | Under `-z 50` and `-A 2 -B 6`, `bwa-mem2` departs from `bwa` 0.7.19; under `-k 19`, `-D 0.8`, `-I 400`, `-h 5,1`, and `-P`, `bwa-mem3` departs from both (`149` `fields` + `4` `flag` cases) | [`differences/README.md`](bwa-mem2-vs-mem3/differences/README.md) |
| BWA-10 | **Low (Hardening)** — DEFLATE & FASTQ parser edge equivalence | `libdeflate` vs `zlib`; `fastq_fast.h` vs `kseq_read` | Unmodified `libdeflate` accepts invalid/degenerate RFC 1951 streams rejected by `zlib`; `NuBWA` vendors tightened `nubwa_inflate` + `fastq_view` verified over `1,000,000+` fuzzed streams | [`fastq-inflate-fuzzers/README.md`](bwa-mem2-ub-and-crashes/fastq-inflate-fuzzers/README.md) |

## Severity Classification Criteria

To rank defects consistently across alignment stages, three severity tiers apply:

- **High severity** covers out-of-bounds heap writes, heap use-after-free writes, or uninitialized struct slices that corrupt memory or abort under `glibc`, `jemalloc`, or AddressSanitizer.
- **Medium severity** applies when out-of-bounds reads, uninitialized SIMD cells, stress-input aborts, or default-mode mapping disagreements alter results without arbitrary heap writes.
- **Low / Hardening** designates secondary tag drift on non-default CLI flags and parser/decompressor edge cases closed through differential fuzzing.

## Repository Layout

```text
bwa/
├── README.md                                  # Master audit overview and findings matrix
├── bwa-mem2-vs-mem3/                          # Behavioral audit: bwa-mem3 (--compat=bwa-mem2) vs bwa-mem2 v2.2.1
│   ├── README.md                              # Campaign methodology, trigger matrix, and bwa 0.7.19 arbitration
│   ├── all-findings.tar.xz                    # 4,622 archived diverging test cases (ref.fa, reads.fq, SAMs)
│   ├── findings-manifest.tsv                  # Per-case metadata index across findings2, findings3, findings4
│   ├── trigger-matrix.csv                     # 312-case controlled tandem-repeat parameter sweep
│   ├── attribution.txt                        # 79-case three-way referee sample against bwa 0.7.19
│   ├── recheck.txt                            # Targeted per-option referee verification table
│   ├── scripts/                               # Matrix generator (matrix.py) and clustering helper (cluster.py)
│   └── differences/
│       ├── README.md                          # Deduplicated divergence classes and bwa-mem3 ASan/UBSan results
│       ├── repeat-read-unmapped-vs-mapped/    # Minimal 50 bp tandem-repeat witness (FLAG=4 vs chr1:421 MAPQ=0)
│       └── repeat-read-with-all-alignments/   # -a secondary fan-out witness (2 vs 35 SAM records)
└── bwa-mem2-ub-and-crashes/                   # Memory-safety & crash audit of stock bwa-mem2 2.3 (97978f9)
    ├── README.md                              # Summary of all 7 stock C++/SIMD defects and NuBWA fixes
    ├── long-mate-rescue-oob/                  # kswv512_16/u8 rowMax[-1] OOB write, score2 wrap, ASan repro & tests
    ├── banded-sw-uninit/                      # BandedPairWiseSW F[ncol] uninit read, int16 loop hazard & bsw_test
    ├── realloc-dangling-pointer/              # mem_chain2aln_across_reads_V2 mid-read srtgg realloc UAF analysis
    ├── smem-buffer-bounds/                    # mem_collect_smem pass-2 copy truncation & enc_qdb overflow analysis
    └── fastq-inflate-fuzzers/                 # fastq_fast_diff, inflate_diff, and fastq_io_regress harnesses
```
