# Null Source Pointer Passed to `std::memcpy` on Empty Variant Catalog

When given an empty JSON variant catalog (`[]`), NuExpansionHunter (`96bdca4`) invokes `std::memcpy` with a null source pointer and zero byte length. UndefinedBehaviorSanitizer caught this defect on seed inputs. Uninstrumented reference builds of both programs agree completely, reporting the identical empty-catalog error.

## Undefined Behavior in `compactCatalog`

Inside `ehunter/io/PreparedCatalog.cpp` (lines 340 and 351), `compactCatalog` constructs a zero-element `std::vector<MappedLocus>` and unconditionally copies from `loci.data()`:

```cpp
// ehunter/io/PreparedCatalog.cpp:340, 351
std::vector<MappedLocus> loci(count);                                    // count == 0: loci.data() is null
std::memcpy(storage.get() + lociSlice.offset, loci.data(), count * sizeof(MappedLocus));
```

Standard C and C++ annotate both pointer arguments of `memcpy` as `nonnull`, making a null pointer undefined behavior even when the byte count is zero, although tested compilers emit a harmless zero-byte no-op here. Outputs match v5.0.0. Still, an optimizing compiler may deduce `loci.data() != nullptr` from the call and strip out subsequent null checks downstream.

```text
ehunter/io/PreparedCatalog.cpp:351:51: runtime error: null pointer passed as argument 2, which is declared to never be null
    #0 ehunter::compactCatalog(ehunter::RegionCatalog const&, unsigned int) ehunter/io/PreparedCatalog.cpp:351
    #1 main ehunter/app/ExpansionHunter.cpp:189
```

## Verification and Patch

To reproduce the trap, build NuExpansionHunter with `-fsanitize=undefined` and run streaming mode on any reference and reads file with a catalog containing `[]`. Patch [`../../patches/nueh-0001-empty-catalog-memcpy.diff`](../../patches/nueh-0001-empty-catalog-memcpy.diff) skips `std::memcpy` whenever `count` is zero so fuzzed and sanitizer builds can inspect deeper paths.
