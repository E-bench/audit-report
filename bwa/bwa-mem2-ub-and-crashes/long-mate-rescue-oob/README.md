# Long-Window Mate-Rescue Overflow and Narrowing Bugs (`src/kswv.cpp`)

Batched mate-rescue Smith-Waterman kernels in stock BWA-MEM2 2.3 (`97978f9`) suffer from two signed 16-bit integer-narrowing memory-safety bugs inside `kswv::kswv512_16` and `kswv::kswv512_u8` (invoked from `mem_sam_pe_batch` in `src/bwamem_pair.cpp`), alongside a signed/unsigned 8-bit gap-penalty hazard when accelerating 8-bit rescue.

## 1. Heap-Buffer-Overflow Write at `rowMax[-1]` When `nrow <= 0`

Batch wrappers `kswvBatchWrapper16` and `kswvBatchWrapper8` pass each 32-lane or 64-lane SIMD group's longest reference window into a signed `int16_t nrow` parameter. Whenever a rescue window spans `32,768` to `65,536 bp`—or `0 bp` on an empty block—narrowing converts `nrow` into a zero or negative `int16_t`.

For example, `30 kb` paired reads aligned under `-I 35000,1500,42000,28000` produce mate-rescue reference windows around `44 kb` (`14 kb` insert span plus `30 kb` read length), which narrows to a negative `nrow`. Inside both `kswv512_16` and `kswv512_u8`, the main row loop exits before running a single iteration:

```cpp
for (i = 0; i < nrow; i++) {
    // skipped completely when int16_t nrow <= 0, leaving i == 0
}
...
_mm512_store_si512((__m512i *)(rowMax + (i - 1) * SIMD_WIDTH16), pimax512);
```

Because `i` remains `0`, `(i - 1)` evaluates to `-1`. That post-loop vector instruction writes 64 bytes directly to `rowMax[-1]`, corrupting 64 bytes immediately preceding the heap block returned by `_mm_malloc`. AddressSanitizer catches this immediately as a `heap-buffer-overflow` write in `kswv::kswv512_16` or `kswv::kswv512_u8`.

### NuBWA Resolution

Rather than altering stock's narrowed control flow on in-bounds lanes, NuBWA allocates one spare 64-byte guard row ahead of `rowMax16` (`src/kswv.cpp` lines 569–570 and 593):

```cpp
rowMax16Base = (int16_t *)_mm_malloc((this->maxRefLen + 1) * SIMD_WIDTH16 * numThreads * sizeof(int16_t), 64);
rowMax16 = rowMax16Base + SIMD_WIDTH16;
rowMax8  = (uint8_t *)rowMax16;
```

When `nrow <= 0`, `rowMax[-1]` lands safely inside that unread 64-byte prefix row, eliminating heap corruption while preserving stock's exact numeric output elsewhere.

## 2. Signed `int16_t` Wrap in Runner-Up `score2` Exclusion Bounds

During phase-0 runner-up (`score2` and `te2`) scanning, both AVX-512 rescue kernels exclude rows within `val = (score[i] + qmax - 1) / qmax` of the primary endpoint `te[i]` by storing `high[i] = te[i] + val` in an `int16_t` array.

If a high-scoring alignment ends near `te = 32,767` (for instance, a `300 bp` or `240 bp` mate aligned near the tail of a `32,767 bp` window so `te + score > 32,767`), `te[i] + val` overflows `32,767` and wraps to a negative `int16_t`. Stock's minimum tracker `minh` then turns negative, causing the upper scan loop over `rowMax + i * SIMD_WIDTH` to read before `rowMax[0]` (heap buffer under-read).

NuBWA clamps the scan origin at zero (`src/kswv.cpp` lines 1577 and 2133):

```cpp
int hstart = minh + 1 < 0 ? 0 : minh + 1;
for (int i = hstart; i < limit; i++) { ... }
```

Without signed overflow, `high[i] >= -1` always holds, meaning `minh + 1 >= 0`. Clamping `hstart` to `0` therefore prevents out-of-bounds heap reads without changing any in-bounds calculation.

## 3. Unsigned `uint8` vs Saturating `int8` Gap-Penalty Domain

Stock `kswv512_u8` evaluates 8-bit dynamic programming with unsigned saturating byte arithmetic (`_mm512_subs_epu8`), treating `o_ins + e_ins`, `e_ins`, `o_del + e_del`, and `e_del` as `uint8_t` subtrahends (`0..255`). NuBWA's faster 4-row-per-pass 8-bit kernel operates in a shifted signed `int8_t` G-domain (`_mm512_subs_epi8`), where gap penalties exceeding `127` (such as `o + e = 130` or `140`) would flip sign if cast to `int8_t`.

To prevent silent misscoring under extreme CLI gap penalties, `kswv::kswv` (`src/kswv.cpp` lines 545–546) sets `this->fast8` true only when all four gap subtrahends lie within `[0, 127]`, falling back to the exact unsigned kernel otherwise. Whenever any lane reaches stock's `255 - shift` 8-bit saturation ceiling, NuBWA likewise reruns that 64-lane group through the exact unsigned path.

## Reproducing and Testing

### End-to-End AddressSanitizer Crash (`run_asan.sh`)

Script [`mk_reads.py`](mk_reads.py) synthesizes 40 pairs of `30 kb` reads (`31–40 kb` inserts, with every fifth mate placed randomly to force wide mate rescue), and [`run_asan.sh`](run_asan.sh) runs `mem -t 1 -K 100000000 -I 35000,1500,42000,28000`:

```sh
./run_asan.sh /path/to/bwa-mem2-asan /path/to/indexed/ref.fa /tmp/kswv_asan_work
```

Against ASan-instrumented stock `bwa-mem2` (`97978f9`), `run_asan.sh` fails with a `heap-buffer-overflow` inside `kswv::kswv512_16`; against NuBWA, all 80 SAM records emit cleanly with exit status `0`.

### Standalone Kernel Harnesses (`kswv_test.cpp` and `kswv8_test.cpp`)

Helper [`build_kswv_stock.sh`](build_kswv_stock.sh) extracts upstream `97978f9:src/kswv.cpp` and renames its class to `kswv_stock`. Both implementations then link into one binary alongside [`common.h`](common.h):

- First, [`kswv_test.cpp`](kswv_test.cpp) compares persistent NuBWA `kswv` instances against fresh `kswv_stock` objects across 600 random mixed 8/16-bit batches and in-bounds boundary windows (`32,766`, `32,767`, `65,537`, `65,556`, `98,303 bp`). Next, it runs out-of-bounds windows (`32,768`, `50,000`, `65,536 bp`) plus `te + score > 32,767` wrap cases (`wrap16` and `wrap8`) under `-fsanitize=address`. Every check passes cleanly.
- Meanwhile, [`kswv8_test.cpp`](kswv8_test.cpp) checks `kswv512_u8` and the 64x64 register-transposed SoA packer (`kswv_soa::fill64`). Eleven scoring/gap regimes are covered, including `o + e = 130` and `140` where `fast8` turns off, ceiling reruns (`250..252`), speculative 4-row `XSTOP` exits, and `uint8` `qe` counter wrap past 256 bases.
