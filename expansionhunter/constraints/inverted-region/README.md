# Input Constraint: Genomic Intervals Must Satisfy `start <= end`

Every genomic interval in a variant catalog—`ReferenceRegion`, `TargetRegion`, and `OfftargetRegions`—must be formatted as `start-end` with `start <= end`.

## Evidence of Undefined Upstream Semantics

ExpansionHunter v5.0.0 (`9f5db1d`) defines no valid semantics for reversed coordinates. At the top of `GenomeMask::addRegion` (`sample/GenomeMask.cpp`), upstream places `assert(start <= stop)`, which release builds strip out via `NDEBUG`. Once that assertion is compiled away, v5.0.0's release output becomes a coincidental artifact of two separate data structures: `thirdparty/intervaltree/IntervalTree.h` silently swaps reversed coordinates inside its `Interval` constructor (`min`/`max`), whereas the `GenomeMask` loop marks a bit only when both endpoints fall inside the same `1,024`-base bin.

## Differential Behavior Outside the Domain

Passing `124` read pairs simulated around a 10-copy `(CAG)*` repeat at `chr1:1300-1330` (`EH=... NUEH=... ./run.sh`) produces divergent calls under default streaming flags whenever `TargetRegion` is written backwards:

| Catalog | ExpansionHunter v5.0.0 | NuExpansionHunter `96bdca4` |
|---|---|---|
| `TargetRegion` `chr1:2430-200` (`in/catalog.json`) | `LowDepth`, `1/1:INREPEAT/INREPEAT:0/0:0-714/0-714`, coverage `2.84`, read length `150` | `LowDepth`, `./.`, coverage `0`, read length `0` |
| `TargetRegion` `chr1:200-2430` (`in/catalog_forward.json`) | `PASS`, `0/0`, `10/10` repeats, coverage `19.2` | Byte-identical output |

Streaming mode in NuExpansionHunter always builds a compact catalog representation. While `io/PreparedCatalog.cpp` (line 134) swaps endpoints inside the interval-tree search key, it preserves raw `start` and `end` values in the candidate routing interval. Downstream routing in `sample/AnalyzerFinder.cpp` (`queryPrepared` at lines 310–312 and the streaming sweep at lines 404–409) then evaluates `start <= readStart && readEnd <= end` with `start > end`. Zero reads match. Neither binary computes a meaningful genotype on the reversed specification, since v5.0.0 scores only the handful of reads that happened to land inside an accidental bin boundary.

## Harness Configuration

In `target.toml`, `[adapter] inverted_regions = 0` (enabled by default) prevents the structured `locus` generator from emitting reversed intervals and causes the raw `catalog` surface to discard catalogs containing `start > end`. Flipping `inverted_regions = 1` reintroduces reversed regions under the `inverted-region` tag, instructing `dfz_compare` to ignore output mismatches unless a binary terminates via signal.
