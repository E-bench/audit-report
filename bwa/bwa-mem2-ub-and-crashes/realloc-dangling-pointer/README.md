# Dangling-Pointer Use-After-Free in `mem_chain2aln_across_reads_V2` (`src/bwamem.cpp`)

When a 512-read alignment block accumulates enough seeds to outgrow its per-block seed-order buffer mid-read, stock BWA-MEM2 2.3 (`97978f9`) reallocates that buffer without updating the active per-read write pointer. Subsequent chains of the same read write into freed heap memory and leave newly allocated entries uninitialized, making alignment output depend on allocator layout or crash outright.

## Root-Cause Mechanism

At entry to `mem_chain2aln_across_reads_V2` (`src/bwamem.cpp`), `srtgg` is allocated as a `uint32_t` array sized for `nseq * SEEDS_PER_READ * FAC` entries (`nseq * 500 * 8`, or `4,000` seeds per read on average across a `512`-read block—roughly `2,048,000` elements). Two nested loops populate `srtgg`:

1. At the top of the outer read loop (`for (int l = 0; l < nseq; l++)`), stock caches `uint32_t *srtg = srtgg;` once before visiting read `l`'s chains.
2. Inside the inner chain loop (`for (int j = 0; j < chn->n; j++)`), each chain sorts its seed scores into `srt` and checks whether `spos + c->n` exceeds `srtgg`'s current capacity.

Whenever `spos + c->n` crosses that threshold mid-read, stock calls `realloc` on `srtgg` **without reassigning `srtg = srtgg`**. Two memory-safety violations follow immediately whenever `realloc` moves the allocation instead of extending it in place:

- **Heap use-after-free write.** For the current chain and every remaining chain of read `l`, `srtg[spos++] = srt[i]` writes through the stale `srtg` pointer into the freed heap block.
- **Uninitialized heap read.** Because those writes landed in freed memory, the corresponding `srtgg[spos_old .. spos_new)` slice inside the newly allocated buffer never receives read `l`'s seed indices. Later in `mem_chain2aln_across_reads_V2`, post-extension seed deduplication sets `uint32_t *srtg = srtgg + lim_g[l]` and indexes `c->seeds[...]` using whatever uninitialized bytes occupied the relocated buffer.

If the allocator happens to expand `srtgg` in place, `srtg == srtgg` remains valid by coincidence. Output determinism in stock BWA-MEM2 therefore hinges on heap fragmentation and the active `malloc` implementation.

## Manifestation Across the 4,624-Case Fuzzing Corpus

Exceeding `4,000` seeds per read on average across a block requires compact blocks of long, repeat-dense sequences. Replaying the 4,624-case BWA-MEM3 differential corpus against stock BWA-MEM2 2.3 and NuBWA exposed both this defect and broader stock fragility (`NuBWA/docs/05_Output_and_identity.md`):

- **3 corpus cases** trigger the mid-read `srtgg` reallocation inside `mem_chain2aln_across_reads_V2`, causing stock BWA-MEM2 to emit allocator-dependent SAM output.
- Under **`jemalloc`**, stock BWA-MEM2 **aborts on 2 of those 3 cases** when the dangling writes corrupt allocator state or uninitialized `srtgg` indices dereference out-of-bounds `c->seeds` entries.
- Across an additional **92 corpus runs**, stock BWA-MEM2 itself aborts on internal assertions/out-of-bounds memory accesses or exceeds execution timeouts on pathological repeat inputs.

On all remaining 4,529 corpus cases where stock exits normally with defined behavior, NuBWA matches stock byte for byte.

## NuBWA Fix

NuBWA replaces raw `realloc` management of `srtgg` with worker-scoped scratch storage using overflow-checked size arithmetic (`mech_add`), preserving all `spos` previously written entries and refreshing `srtg` immediately (`src/bwamem.cpp` lines 4381–4386):

```cpp
srtgg = (uint32_t *)scratch.sorted.reserve_elements(
    mech_add(spos, size_t(c->n)), sizeof(uint32_t), spos);
srtg = srtgg;

for (int i = 0; i < c->n; ++i)
    srtg[spos++] = srt[i];
```

Updating `srtg = srtgg` after every reserve operation guarantees valid writes regardless of whether the underlying buffer moves, reproducing stock's intended in-place behavior deterministically across `glibc` malloc, `jemalloc`, and AddressSanitizer.
