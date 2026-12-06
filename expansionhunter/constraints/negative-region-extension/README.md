# Input Constraint: Non-Negative `--region-extension-length`

Command-line option `--region-extension-length` must be `0` or greater.

## Tautological Range Check and Debug Assertions

Upstream ExpansionHunter v5.0.0 (`9f5db1d`) intends to restrict `--region-extension-length` to `[500, 1500]` (`io/ParameterLoading.cpp`, lines 208–216), yet writes the guard as `length < 500 && length > 1500`—an impossible conjunction copied verbatim into NuExpansionHunter (`96bdca4`, lines 269–270). Supplying a negative extension causes `GenomicRegion::extend` (`core/GenomicRegion.cpp:134-139`) to move both interval endpoints inward. Any locus shorter than twice `|length|` ends up inverted (`start > end`, reaching [`../inverted-region`](../inverted-region/) via CLI flag rather than catalog syntax), while a locus near coordinate `0` acquires a negative end position. Release builds compile out both `assert(start <= stop)` and `assert(start >= 0)` inside `GenomeMask::addRegion` (`sample/GenomeMask.cpp:50-51`).

## Failure Modes When End Coordinates Drop Below Zero

Testing a 3-bp locus at `chr2:0-3` (`in/catalog.json`) with an empty SAM stream (`EH=... NUEH=... ./run.sh`) shows how both programs fail once the extended end coordinate goes negative:

| `--region-extension-length` | Extended Interval | ExpansionHunter v5.0.0 | NuExpansionHunter `96bdca4` |
|---|---|---|---|
| `-5` | `5` to `-2` | `SIGSEGV` after `[Initializing all loci]` | Exits `1`, `[std::bad_alloc]` |
| `-2` | `2` to `1` | Exits `0` | Exits `0`, identical output bytes |
| `0` | `0` to `3` | Exits `0` | Exits `0`, identical output bytes |

At `-5`, both binaries fail inside the read-routing mask builder without validating the flag:

- In v5.0.0, `GenomeMask::addRegion` (`sample/GenomeMask.cpp:59-66`) maps coordinate `-2` to bin `-1`, which converts to `SIZE_MAX` as `size_t`. Adding `1` wraps the target vector size to `0`, and setting bit `0` on the empty `std::vector<bool>` dereferences null (`store to null pointer of type '_Bit_type'` at line 66 under UBSan).
- In NuExpansionHunter, `freezeIntervals` (`io/PreparedCatalog.cpp:160-166`) casts the same negative bin to `uint64_t` and requests a `2^48`-word allocation, throwing `std::bad_alloc` (flagged by ASan at line 166 as exceeding maximum allocation size).

Honggfuzz isolated this single signature on the `locus` surface during campaign `main5`; earlier ad-hoc tests placed loci far from coordinate `0` and therefore produced matching outputs even at `-5`.

## Adapter Option

Setting `[adapter] negative_extension = 0` in `target.toml` (the default) maps the `-5` table slot to `5`. Switching `negative_extension = 1` restores `-5` under tag `ext-5` without suppressing differential reports.
