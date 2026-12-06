# SMEM Reallocation Data Loss and `enc_qdb` Capacity-Tracking Overflow (`src/bwamem.cpp`)

Seeding buffer management in stock BWA-MEM2 2.3 (`97978f9`) contains two memory-safety defects inside `src/bwamem.cpp`: an incomplete copy loop during `matchArray` growth that leaves pass-2 SMEM records uninitialized, and a shared capacity counter (`wsize_mem`) that permits heap-buffer-overflow writes into `enc_qdb` on later blocks.

## 1. Uninitialized Pass-2 Slice When `matchArray` Grows Before Pass 3

Inside `mem_collect_smem`, per-thread buffer `mmc->matchArray[tid]` accumulates super-maximal exact matches across three sequential passes:

1. First, pass 1 writes `num_smem1` primary SMEM intervals into `matchArray[0 .. num_smem1 - 1]`.
2. Next, `getSMEMsOnePosBatched` (pass 2) appends `num_smem2` re-seeded intervals into `matchArray[num_smem1 .. num_smem1 + num_smem2 - 1]`.
3. When `opt->max_mem_intv > 0` (activated under `-y` third-pass seeding), `bwtSeedStrategyBatched` appends `num_smem3` intervals starting at `matchArray + num_smem1 + num_smem2`.

Before launching pass 3, stock checks whether `mmc->wsize_mem[tid]` can fit `num_smem1 + num_smem2 + offset / (opt->min_seed_len + 1)`. Whenever growth is needed, stock allocates a fresh aligned buffer via `_mm_malloc` and copies old entries over—stopping at `num_smem1` instead of `num_smem1 + num_smem2`:

```cpp
// Stock BWA-MEM2 bug: copies only pass-1 entries, losing all num_smem2 pass-2 entries
for (int i = 0; i < num_smem1; i++) {
    mmc->matchArray[tid][i] = ptr1[i];
}
_mm_free(ptr1);
```

Every `num_smem2` pass-2 seed vanishes immediately. Worse still, `matchArray[num_smem1 .. num_smem1 + num_smem2 - 1]` holds uninitialized heap bytes while `tot_smem` still equals `num_smem1 + num_smem2 + num_smem3`. Sorting (`sortSMEMs`) and suffix-array lookup then read uninitialized `rid`, `m`, `n`, `k`, `l`, and `s` fields out of that gap, corrupting chains or indexing out-of-range reads.

To fix this defect, NuBWA (`src/bwamem.cpp` lines 1416–1419) copies both passes with 64-bit indexing:

```cpp
for (int64_t i = 0; i < num_smem1 + num_smem2; i++) {
    mmc->matchArray[tid][i] = ptr1[i];
}
_mm_free(ptr1);
```

## 2. Shared `wsize_mem` Guard Allowing `enc_qdb` Heap Overflow

In stock BWA-MEM2, a single per-thread scalar `mmc->wsize_mem[tid]` guards five separate allocations:

- Array `mmc->matchArray[tid]` (measured in `SMEM` structs),
- Buffer `mmc->enc_qdb[tid]` (packed 2-bit/ambiguous query bases requiring `tot_len` bytes), and
- Reseeding arrays `mmc->min_intv_ar[tid]`, `mmc->query_pos_ar[tid]`, and `mmc->rid[tid]` (`int32_t` elements).

At block entry, stock checks `if (tot_len >= mmc->wsize_mem[tid])` and resizes all five pointers together when true. During `mem_collect_smem`, however, dense repeats can grow `matchArray[tid]` on its own and raise `mmc->wsize_mem[tid]`—without touching `enc_qdb[tid]`.

Suppose worker `tid` aligns a repetitive block (`tot_len = 50,000`) that expands `wsize_mem[tid]` from `60,000` to `250,000`, leaving `enc_qdb[tid]` at `60,000` bytes. On a later block carrying `tot_len = 120,000` query bytes, `120,000 >= 250,000` evaluates false; stock skips `realloc(enc_qdb[tid], ...)` and overflows `enc_qdb[tid]` by `60,000` bytes on the heap.

### Independent Capacity Counters in NuBWA

Within `mem_cache`, NuBWA (`src/bwamem.cpp` lines 1886–1916) tracks three independent per-thread capacities:

- Counter `mmc->wsize_mem[tid]` tracks `matchArray[tid]` (`SMEM` elements).
- Separate counter `mmc->wsize_mem_s[tid]` guards `enc_qdb[tid]` (`tot_len` bytes), calling `realloc` whenever `tot_len >= mmc->wsize_mem_s[tid]`.
- Third counter `mmc->wsize_mem_r[tid]` sizes `min_intv_ar[tid]`, `query_pos_ar[tid]`, and `rid[tid]` to `max(mmc->wsize_mem[tid], (int64_t)nseq)` elements.
