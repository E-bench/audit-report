# Memory-Safety Bugs, Undefined Behaviors, and Crashes in Stock BWA-MEM2 2.3

Seven memory-safety and integer-domain bugs lurk in stock BWA-MEM2 2.3 (`97978f9`). Consequences vary sharply across workloads. Depending on read length, repeat density, and heap layout, stock BWA-MEM2 executes out-of-bounds SIMD heap writes, writes through freed pointers, reads uninitialized dynamic-programming cells, or aborts outright. To expose those flaws across `src/kswv.cpp`, `src/bandedSWA.cpp`, and `src/bwamem.cpp`, we combined AddressSanitizer builds, standalone SIMD kernel harnesses, allocator swaps (`glibc` vs `jemalloc`), and replay of all 4,624 cases from the BWA-MEM3 differential corpus.

NuBWA 1.0.0 fixes all seven bugs. Every defined stock behavior stays intact. Across 4,529 clean corpus cases, a full 30x HG002 genome (`415,086,209` pairs; `835,260,581` sorted records), and 95 whole-genome samples, NuBWA emits byte-identical SAM and decoded BAM alignments.

## Summary of Stock BWA-MEM2 2.3 (`97978f9`) Defects

| Sub-Report | Source Location | Defect Class | Trigger Condition | Runtime Consequence & NuBWA Fix |
| --- | --- | --- | --- | --- |
| [`long-mate-rescue-oob/`](long-mate-rescue-oob/) | `src/kswv.cpp` (`kswv512_16`, `kswv512_u8`) | 64-byte heap-buffer-overflow write (`rowMax[-1]`) | Mate-rescue window `> 32,767 bp` (e.g., `44 kb` on `30 kb` mates) or `0 bp` narrows `int16_t nrow <= 0` | ASan crash / heap prefix corruption; NuBWA allocates a 64-byte guard row ahead of `rowMax16` |
| [`long-mate-rescue-oob/`](long-mate-rescue-oob/) | `src/kswv.cpp` (`kswv512_16`, `kswv512_u8`) | Signed `int16_t` overflow & heap under-read | Rescue endpoint near `32,767` where `te + ceil(score / qmax) > 32,767` wraps `high` negative | Negative `rowMax` scan index (`minh < 0`); NuBWA clamps `hstart = max(0, minh + 1)` |
| [`long-mate-rescue-oob/`](long-mate-rescue-oob/) | `src/kswv.cpp` (`kswv512_u8`) | `uint8` vs saturating `int8` gap-penalty domain mismatch | CLI gap penalties with `o + e > 127` or `e > 127` passed into signed `int8` fast rescue | Sign-flipped penalties if unguarded; NuBWA gates `fast8` on `[0, 127]` and reruns ceiling hits |
| [`banded-sw-uninit/`](banded-sw-uninit/) | `src/bandedSWA.cpp` (`smithWaterman*_16`) | Uninitialized heap read + `int16_t` loop-overflow hazard | Band reaches `end == ncol` (`F[ncol]` never zeroed); naive `j <= ncol` overflows `int16_t j` at `ncol = 32,767` | History-dependent DP scores or signed wrap; NuBWA stores `0` at `F + (int32_t)ncol * SIMD_WIDTH16` |
| [`banded-sw-uninit/`](banded-sw-uninit/) | `src/bandedSWA.cpp` (`BandedPairWiseSW`) | Stale `SeqPair` fields in trailing SIMD lanes | `numPairs` not divisible by `64` (8-bit) or `32`/`16` (16-bit) | Residual `h0`, `idr`, `idq` affect group state; NuBWA sets canonical `h0 = 0` and last-task offsets |
| [`realloc-dangling-pointer/`](realloc-dangling-pointer/) | `src/bwamem.cpp` (`mem_chain2aln_across_reads_V2`) | Heap use-after-free write + uninitialized read | Block exceeds ~`4,000` seeds/read on average and `realloc` relocates `srtgg` mid-read while `srtg` dangles | 3 corpus cases produce allocator-dependent SAM; 2 abort under `jemalloc` (+92 other stock corpus aborts/timeouts); NuBWA refreshes `srtg = srtgg` |
| [`smem-buffer-bounds/`](smem-buffer-bounds/) | `src/bwamem.cpp` (`mem_collect_smem`, `collect_and_chain`) | Dropped pass-2 SMEMs (uninit read) + `enc_qdb` heap overflow | Post-pass-2 `matchArray` growth copies only `num_smem1`; inflated `wsize_mem` skips `enc_qdb` resize on later block | Corrupted/uninitialized pass-2 seeds and heap overflow packing `enc_qdb`; NuBWA copies `num_smem1 + num_smem2` and splits `wsize_mem` / `wsize_mem_s` / `wsize_mem_r` |

## Why Deterministic Reference Comparisons Needed Two Stock Patches

During early 30x whole-genome verification, stock BWA-MEM2 disagreed with itself across repeated runs on identical inputs. That run-to-run drift traced to uninitialized `F[ncol]` boundary cells and stale trailing SIMD lane descriptors inside banded extension (see [`banded-sw-uninit/README.md`](banded-sw-uninit/README.md)). Once those two deterministic initializations are applied to stock `97978f9`, every upstream golden test still matches while run-to-run noise disappears.

Meanwhile, inputs that trigger the mid-read `srtgg` reallocation in [`realloc-dangling-pointer/README.md`](realloc-dangling-pointer/README.md) must be excluded from unmodified stock comparisons. Whenever `realloc` moves `srtgg` out of place, stock writes into freed heap memory and reads uninitialized seed offsets.

## Directory Guide

Each subdirectory isolates one subsystem together with its test harnesses or root-cause trace:

- **Under [`long-mate-rescue-oob/`](long-mate-rescue-oob/),** [`run_asan.sh`](long-mate-rescue-oob/run_asan.sh) and [`mk_reads.py`](long-mate-rescue-oob/mk_reads.py) reproduce the `rowMax[-1]` ASan crash end to end, while [`kswv_test.cpp`](long-mate-rescue-oob/kswv_test.cpp) and [`kswv8_test.cpp`](long-mate-rescue-oob/kswv8_test.cpp) check 8-bit and 16-bit rescue kernels side by side.
- **Within [`banded-sw-uninit/`](banded-sw-uninit/),** [`build.sh`](banded-sw-uninit/build.sh) and [`wrap.cpp`](banded-sw-uninit/wrap.cpp) link stock and NuBWA `BandedPairWiseSW` implementations into [`bsw_test.cpp`](banded-sw-uninit/bsw_test.cpp).
- **Inside [`realloc-dangling-pointer/`](realloc-dangling-pointer/),** code traces explain how `mem_chain2aln_across_reads_V2` leaves `srtg` dangling and summarize all 95 corpus failures.
- **For seeding buffers, [`smem-buffer-bounds/`](smem-buffer-bounds/)** documents `mem_collect_smem` pass-2 truncation and `enc_qdb` / `wsize_mem` capacity desynchronization.
- **Finally, [`fastq-inflate-fuzzers/`](fastq-inflate-fuzzers/)** stages [`fastq_fast_diff.cpp`](fastq-inflate-fuzzers/fastq_fast_diff.cpp), [`inflate_diff.cpp`](fastq-inflate-fuzzers/inflate_diff.cpp), and [`fastq_io_regress.sh`](fastq-inflate-fuzzers/fastq_io_regress.sh) to test parser and DEFLATE parity against `kseq_read` and `zlib`.
