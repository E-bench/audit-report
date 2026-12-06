# Banded Smith-Waterman Uninitialized State and Loop-Overflow Hazards (`src/bandedSWA.cpp`)

Stock BWA-MEM2 2.3 (`97978f9`) reads two distinct kinds of uninitialized or stale heap state inside `BandedPairWiseSW` (`src/bandedSWA.cpp`). Worse yet, patching the missing boundary store naively triggers a signed `int16_t` loop-counter overflow.

## 1. Uninitialized 16-Bit Boundary Cell `F[ncol]`

Inside `BandedPairWiseSW::smithWaterman512_16` (as well as the 256-bit and 128-bit 16-bit kernels), vertical gap scores sit in per-thread heap array `F16_`. Before starting row iteration, stock zeroes columns `0` through `ncol - 1`:

```cpp
for (j = 0; j < ncol; j++)
    _mm512_store_si512((__m512i *)(F + j * SIMD_WIDTH16), zero512);
```

Column `F[ncol]` (`F + ncol * SIMD_WIDTH16`) is never written during setup. Whenever the active diagonal band reaches the right edge of the query (`end == ncol`), column `j = ncol - 1` loads `F[j + 1]`—reading `F[ncol]` straight from uninitialized or residual heap bytes left behind by earlier batches on that worker thread.

## 2. Signed `int16_t` Loop-Counter Overflow Hazard (`ncol == 32,767`)

Fixing `F[ncol]` by changing `for (j = 0; j < ncol; j++)` to `j <= ncol` introduces undefined behavior. Within `smithWaterman*_16`, loop index `j` is declared as signed `int16_t` (`-32,768..32,767`), while `ncol` (`uint16_t`) reaches `32,767` (`MAX_SEQ_LEN16 - 1`, the longest query sequence routed to the 16-bit kernel).

At `ncol = 32,767`, incrementing `int16_t j` after `j == 32,767` overflows signed 16-bit arithmetic, wrapping `j` to `-32,768` on two's-complement hardware and either corrupting `F[-32768 * SIMD_WIDTH16]` or failing to terminate. Both NuBWA (`src/bandedSWA.cpp` line 1519) and the patched stock test oracle in [`build.sh`](build.sh) preserve `for (j = 0; j < ncol; j++)` and follow it with one explicit 32-bit-indexed store:

```cpp
_mm512_store_si512((__m512i *)(F + (int32_t)ncol * SIMD_WIDTH16), zero512);  // F[ncol] = 0
```

Regression case `F[ncol] = 0 at ncol 32767` in [`bsw_test.cpp`](bsw_test.cpp) pre-fills `F16_` with `0x55` bytes, runs a `32,767 bp` query, and verifies that `F[32767 * 32 .. 32767 * 32 + 31]` equals zero without buffer overrun.

## 3. Stale `SeqPair` Descriptors in Trailing SIMD Padding Lanes

When a batch's task count `numPairs` is not a multiple of `SIMD_WIDTH8` (`64`) or `SIMD_WIDTH16` (`32` on AVX-512BW, `16` on AVX2), stock rounds up to `roundNumPairs` and zeroes only `id` and `len1` (plus `len2` on the 16-bit path) for trailing indices `numPairs .. roundNumPairs - 1`. Fields `h0`, `idr`, `idq`—and `len2` in 8-bit `getScores8`—keep whatever stale `SeqPair` values an earlier batch left inside `pairArray`.

Leftover `h0` initial scores or arbitrary `idr`/`idq` buffer offsets pollute SIMD group reduction masks, band widths, and SoA staging reads. Under extreme custom penalties where signed lanes wrap, neighbor lanes can even alter live outputs: [`bsw_test.cpp`](bsw_test.cpp) includes a deterministic counterexample (`a = 1`, mismatch `100`, gap open `100`, gap extend `1`) where task `A` (`GTATT` vs `ACGG`, `h0 = 19`) produces a different score when grouped after 63 copies of task `B` (`A` vs `GAAGTAAA`, `h0 = 38`) than when run alone, because a wrapped `m11 - 101` survives in `F[4]` only under the wider group band.

NuBWA eliminates padding nondeterminism in two ways:

- Trailing SIMD slots receive canonical descriptors (`len1 = 0`, `h0 = 0`, and `idr`, `idq`, `len2` copied from `pairArray[numPairs - 1]`; `src/bandedSWA.cpp` lines 2080–2088).
- Lane compaction and chain-head regrouping activate only when `bsw_params_no_wrap` holds and every regrouped lane passes a per-call lane-independence certificate; otherwise NuBWA retains stock's exact task grouping.

## Building and Running the Differential Harness

Staged script [`build.sh`](build.sh) extracts stock `97978f9` (`bandedSWA.cpp`, `bandedSWA.h`, `macro.h`), applies the safe `(int32_t)ncol` store so stock serves as a deterministic oracle (`StockBSW`), compiles [`wrap.cpp`](wrap.cpp) against both stock and NuBWA, and links [`bsw_test.cpp`](bsw_test.cpp).

From inside a checkout containing commit `97978f9` and NuBWA's `src/` tree:

```sh
./build.sh ./build
./build/bsw_test regress
BSW_TEST_NO_STATE=1 ./build/bsw_test synth 1 5000
```

Environment hooks supported by [`wrap.cpp`](wrap.cpp) and [`bsw_test.cpp`](bsw_test.cpp) probe state sensitivity:

- `BSW_TEST_FILL=<byte>` (default `90`) and `BSW_TEST_REFILL=1` poison `F`, `H_h`, and `H_v` buffers before calls to expose any uninitialized reads.
- `BSW_TEST_NO_STATE=1` skips raw scratch-buffer comparison when group retirement halts finished SIMD groups early.
- `BSW_TEST_SYNTH_INDEP=1` checks lane-grouping invariance on wrap-free synthetic batches by running tasks individually and in shuffled order.
