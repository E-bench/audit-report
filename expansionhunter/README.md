# Differential Fuzzing and Sanitizer Audit: ExpansionHunter v5.0.0 vs. NuExpansionHunter

| Side | Implementation | Repository | Audited Commits |
|---|---|---|---|
| `a` (`eh`) | ExpansionHunter v5.0.0 | `https://github.com/Illumina/ExpansionHunter` | `9f5db1d` (tag `v5.0.0`) |
| `b` (`nueh`) | NuExpansionHunter | `https://github.com/BioCode-Commons/NuExpansionHunter` | `96bdca4` (`main`, 2026-11-21) and `7c738d5` (`NuEH-v0.2`, 2026-11-21) |

NuExpansionHunter specifies that on every input where ExpansionHunter v5.0.0 exhibits defined behavior, streaming analysis produces identical VCF (`r.vcf`) and JSON (`r.json`) outputs alongside a realigned BAM (`r_realigned.bam`) containing the same header and the same multiset of decoded alignments (`docs/07_Performance.md`). Across `46.1` million differential test cases spanning two major campaigns—`25.6` million against `96bdca4` (`main5`) and `20.5` million against `7c738d5` (`NuEH-v0.2`), following four preparatory campaigns (`main2`, `smoke`, `main3`, `main4`)—**zero output divergences on valid inputs** were attributed to the rewrite.

Differential fuzzing and UndefinedBehaviorSanitizer/AddressSanitizer corpus replays isolated **eight confirmed bugs and undefined behaviors** ([`bugs/`](bugs/)) plus **three undefined-input constraints** ([`constraints/`](constraints/)) where upstream v5.0.0 lacks defined semantics. Six temporary patches on v5.0.0 and three on NuExpansionHunter ([`patches/`](patches/)) mask known crashes and sanitizer traps in campaign builds so deeper code paths can be exercised without obstruction.

---

## 1. Campaign Setup, Coverage, and Sanitizer Methodology

### Execution Harness and Build Configuration

Every fuzzing run invokes streaming mode against a per-case FASTA reference, alignment file, and JSON catalog ([`harness/target.toml`](harness/target.toml)):

```text
ExpansionHunter --reads reads.{bam,sam} --reference ref.fa --variant-catalog catalog.json \
                --output-prefix r --analysis-mode streaming [per-case options]
```

Both codebases compile through their native CMake superbuilds using GCC 11 against bundled dependencies (htslib `1.10.2`, Boost `1.73.0`, spdlog, and abseil; see [`harness/build.sh`](harness/build.sh)). Optional third-party accelerators in NuExpansionHunter (`libdeflate`, `ISA-L`, `jemalloc`) remain disabled, and both reference binaries use GCC so floating-point rounding stays consistent.

After each execution, [`harness/adapter.cpp`](harness/adapter.cpp) compares `r.vcf` column by column and subfield by subfield, `r.json` key by key, `r_realigned.bam` as a header plus sorted multiset of decoded records (`dfz_normalize` ignores record order, BGZF block layout, and unused trailing nibbles on odd-length reads), and the process exit class (`0`, non-zero error exit, signal, or timeout). Log messages, specific non-zero exit codes, and outputs when both binaries fail are not compared. Reference runs enforce a `20`-second wall-clock budget and `1,024` MiB RSS cap (`6x` the `174` MB peak of the heaviest seed); sanitizer builds (`fuzzsan`) scale limits `5x` in time and `4x` in memory while passing `-fno-sanitize=alignment` at compile time and `detect_leaks=0` at runtime.

### Fuzzing Surfaces and Generator Coverage

Four distinct input surfaces drive the target:

| Surface | Fuzz Input Representation | Exercised Subsystems |
|---|---|---|
| `locus` | Compact binary descriptor (`16`-byte header, `1`–`4` loci x `16` bytes, up to `12` unusual reads x `8` bytes) | Read routing, graph/path alignment, genotyping, output writers, CLI flags |
| `catalog` | Raw `catalog.json` bytes (prefixed by `2` option bytes) paired with fixed base-case reads and reference | JSON parsing, schema decoding, locus blueprint construction |
| `sam` | Raw SAM text paired with base-case reference and catalog | Text parser, mate pairing, flag handling |
| `bam` | Uncompressed BAM stream wrapped into BGZF blocks by [`harness/bam.h`](harness/bam.h) | Binary BAM decoder, block-boundary splitting |

On the structured `locus` surface, [`harness/adapter.cpp`](harness/adapter.cpp) synthesizes single- or multi-contig references across autosomes, X, and Y (`chr1` or `1` naming). Contig spacing ranges from `4,000` bp down to `0` bp so read-extraction windows overlap. Flanks span `0` to `10,000` bp and include `N` runs, soft masking, IUPAC ambiguity codes, `37`- or `41`-bp tandems, and duplicated right flanks. Catalog generation draws from `28` structure templates over `32` motifs (`1`–`12` bp), `*` and `+` repeats, swaps, optional sequences, `2,100`-bp literals exceeding compact k-mer node limits, up to `63` repeats per locus, `Repeat`/`RareRepeat`/`SmallVariant`/`SMN` types, off-target regions, `30` malformed variants, and up to `2,200` empty filler loci. Simulated diploid samples add stutter and sequencing errors across up to `19,200` read pairs (`10`–`3,300` bp), paired with `12` anomalous SAM/BAM edge records, BGZF blocks down to `1` byte, `15` CLI error cases, and NuExpansionHunter-only flags (`--decode-threads`, `--encode-threads`, `--bamlet-queue-mb`, and `--catalog-cache` built via `--prepare-catalog-cache`). Seed corpora ([`harness/make_data.py`](harness/make_data.py)) exercise each feature individually.

Throughput on `locus` averaged `0.56` test cases per CPU-second across all fuzzers (`0.94` for AFL++ alone, versus `1.78`/`2.29` in `main3` and `0.40`/`0.51` in `main4`). Raw surfaces ran at `17`–`19` cases per CPU-second. Cost bounds exclude CRAM input, seeking mode, >`3,300`-bp reads, >`19,200` pairs, >`2,204` loci, and >`3` `N` literals or optional sequences (`32` optional sequences exceeded `50` GB in v5.0.0 and `30` GB in NuExpansionHunter). Scalar and SSE2 DP fallback kernels also stay unexecuted on AVX2/AVX-512 machines unless verification builds are selected.

### Campaign Results: `main5` (`96bdca4`) and `NuEH-v0.2` (`7c738d5`)

| Metric | Campaign `main5` (`96bdca4`) | Campaign `NuEH-v0.2` (`7c738d5`) |
|---|---|---|
| Matrix configuration | 5 fuzzers x 4 surfaces, 40 x 1 h runs (509 CPU h) | 7 fuzzers x 4 surfaces, 28 x 1 h runs |
| Executed test cases | `25.6` million (`130,104` distinct kept inputs) | `20.5` million |
| Stored differential signatures | `671` (`208` transient, `462` v5.0.0 timeouts, `1` load artifact, `1` negative extension) | `683` (`358` transient, `257` v5.0.0 timeouts, remainder load-only timeouts) |
| Output / exit divergences on valid input | **0** | **0** |
| Sanitizer corpus replay | `128,383` inputs (`668` shared htslib crashes; `139` eh / `25` nueh timeouts) | `143,985` inputs (`2,474` shared htslib crashes; nothing else) |
| Reachable branch coverage (`eh` / `nueh`) | `2,269 / 2,380` (`95.3%`) / `4,671 / 5,120` (`91.2%`) | `2,271 / 2,380` (`95.4%`) / `4,857 / 5,415` (`89.7%`) |
| Unadjusted streaming branch / line coverage | `eh`: `71.9%` branches, `75.5%` lines; `nueh`: `73.2%` branches, `77.6%` lines | `NuEH-v0.2` modified files: `2,804 / 3,013` lines (`93.1%`) |

In `main5`, one signature where NuExpansionHunter passed `20` seconds during batch recheck (`48.5` s wall, `361` s CPU versus `3.7` s) finished in `0.3`–`0.4` s at `8` threads with matching output across `300` isolated runs on three hosts. Batch contention caused that spike, not program logic. Seed inputs alone reach `2,225` (`eh`) and `4,482` (`nueh`) branches, while doubling CPU hours from `main4` (`2,267` and `4,666` branches) to `main5` (`2,269` and `4,671`) barely moved totals. Coverage has saturated within generator limits. Reachable denominators rely on [`harness/UNREACHABLE.md`](harness/UNREACHABLE.md) and [`harness/unreachable.tsv`](harness/unreachable.tsv).

During the `NuEH-v0.2` (`7c738d5`) campaign, two non-bug behavioral observations were recorded alongside complete output equivalence:

1. **Peak RSS on long literal nodes.** On a valid locus carrying a multi-kilobase literal sequence, NuExpansionHunter peaked at `1,452` MiB versus `923` MiB in v5.0.0, finishing in equal time with identical `r.vcf` and `r.json`. Because the harness sets a `1,024` MiB RSS cap, only NuExpansionHunter crossed that threshold during automated runs.
2. **Catalog-cache handling of negative-start flanks.** Combining a contig-start locus (`chr1:0-...`) with a tiny `--region-extension-length` yields flank interval `chr1:-1-0`. Patched v5.0.0 rejects `chr1:-1-0` with `Invalid region string`, whereas NuExpansionHunter `v0.2` invoked with a prepared `--catalog-cache` (`--prepare-catalog-cache`) writes `r.vcf` and `r.json`. Pre-contig regions have no defined semantics in v5.0.0, placing this input outside the equivalence contract.

---

## 2. Confirmed Bugs and Undefined Behavior (`bugs/`)

All eight confirmed defects include standalone witness inputs and scripts under [`bugs/`](bugs/). Patches under [`patches/`](patches/) are applied only during fuzzing so downstream code can execute. Witness scripts run unpatched binaries directly.

| Bug Directory | Category | Faulty Side | Failure Mechanism & Impact | Temporary Fuzzing Patch |
|---|---|---|---|---|
| [`eh-abort-on-worker-exception`](bugs/eh-abort-on-worker-exception/) | Upstream crash | `eh` v5.0.0 | Worker threads rethrow caught exceptions (`LocusAnalyzerUtil.cpp:98,106`, `HtsStreamingSampleAnalysis.cpp:196,204`) and main checks before `join()`, causing `SIGABRT` (`exit=134`) instead of `exit=1` | [`eh-0001-worker-thread-exceptions.diff`](patches/eh-0001-worker-thread-exceptions.diff) |
| [`eh-genome-mask-out-of-bounds`](bugs/eh-genome-mask-out-of-bounds/) | Upstream OOB | `eh` v5.0.0 | Mapped read with unrecognized/unmapped mate contig (`RNEXT=P` or `*`, mate contig `-1`) reads `mask_[-1]` in `GenomeMask::query` (`GenomeMask.cpp:38-46`), causing `SIGSEGV` (`exit=139`) | [`eh-0002-genome-mask-negative-contig.diff`](patches/eh-0002-genome-mask-negative-contig.diff) |
| [`eh-hang-after-worker-exception`](bugs/eh-hang-after-worker-exception/) | Upstream deadlock | `eh` v5.0.0 | Worker exception leaves per-locus queue active; once a read pair spans >`threads + 5` loci (`maxActiveLocusAnalyzerQueues`), `insertReadPair` blocks forever | [`eh-0003-release-queue-after-exception.diff`](patches/eh-0003-release-queue-after-exception.diff) |
| [`eh-abort-in-bamlet-writer-constructor`](bugs/eh-abort-in-bamlet-writer-constructor/) | Upstream crash | `eh` v5.0.0 | `BamletWriter` (`BamletWriter.cpp:66-79`) starts `writeThread_` in initializer list before `generateMapping`/`writeHeader` throw, destroying a joinable `std::thread` (`SIGABRT`, `exit=134`) | [`eh-0004-bamlet-writer-constructor.diff`](patches/eh-0004-bamlet-writer-constructor.diff) |
| [`variant-id-count-not-checked`](bugs/variant-id-count-not-checked/) | Shared OOB | Both (`eh` + `nueh`) | Unchecked `userDescription.variantIds[variantIndex]` (`LocusSpecDecoding.cpp:314`) reads past vector end: causes `SIGSEGV`, string exception, or silent `""` ID (`VARID=;`) in v5.0.0 vs. `exit=1` in NuEH | [`eh-0005-variant-id-count.diff`](patches/eh-0005-variant-id-count.diff), [`nueh-0002-variant-id-count.diff`](patches/nueh-0002-variant-id-count.diff) |
| [`fragment-origins-int-overflow`](bugs/fragment-origins-int-overflow/) | Shared UB | Both (`eh` + `nueh`) | `numPossibleStarts * numPossibleStarts / 2` (`FragLogliks.cpp:68` in `eh`, `:57` in `nueh`) overflows signed 32-bit `int` at `>= 46,341` starts, yielding negative counts and `NaN` log-likelihoods | [`eh-0006-fragment-origins-overflow.diff`](patches/eh-0006-fragment-origins-overflow.diff), [`nueh-0003-fragment-origins-overflow.diff`](patches/nueh-0003-fragment-origins-overflow.diff) |
| [`nueh-memcpy-null-on-empty-catalog`](bugs/nueh-memcpy-null-on-empty-catalog/) | NuEH UB | `nueh` | Empty catalog `[]` calls `std::memcpy(..., loci.data(), 0)` with null `loci.data()` (`PreparedCatalog.cpp:340,351`), violating `nonnull` contract under UBSan | [`nueh-0001-empty-catalog-memcpy.diff`](patches/nueh-0001-empty-catalog-memcpy.diff) |
| [`nueh-locus-error-after-reading`](bugs/nueh-locus-error-after-reading/) | NuEH lazy validation | `nueh` | Lazy `StreamingAnalyzers::get` (`std::call_once`) defers constructor checks on unvisited loci until `finish`, streaming the entire BAM (`3.55` s vs. `0.01`–`0.06` s) before exiting `1` | Unpatched (preserves production streaming path) |

### Upstream ExpansionHunter v5.0.0 Crashes, Out-of-Bounds Reads, and Deadlocks

Four bugs strike only upstream v5.0.0 while NuExpansionHunter handles them cleanly:

- **Worker exception `SIGABRT` ([`eh-abort-on-worker-exception`](bugs/eh-abort-on-worker-exception/)).** Whenever locus setup (`initializeLocusAnalyzerThread`) or genotyping (`analyzeLocus`) throws—two `RareRepeat` variants, bad `ErrorRate` or `LikelihoodRatioThreshold`, or invalid SMN syntax—the worker saves `std::current_exception()` yet executes `throw;`. That uncaught rethrow invokes `std::terminate`. Even without `throw;`, main inspects stored exceptions before `join()`.
- **Negative mate contig OOB read ([`eh-genome-mask-out-of-bounds`](bugs/eh-genome-mask-out-of-bounds/)).** Streaming analysis queries `targetRegionMask.query(currentMateContigId(), currentMatePosition())` before checking mate flags. When `RNEXT` is `*` or an unknown contig on a mapped read, htslib sets mate contig ID `-1`, and `GenomeMask::query` reads `mask_[-1]`. NuExpansionHunter guards negative IDs explicitly (limit 6). Patch `eh-0002` fixes v5.0.0 without exempting `mate-without-contig` files.
- **Post-exception queue deadlock ([`eh-hang-after-worker-exception`](bugs/eh-hang-after-worker-exception/)).** Throwing inside `processLocusAnalyzerQueue` (such as off-target reads on a plain `Repeat` locus) leaves its queue active, and later workers return early without draining queues either. Once one read pair overlaps more than `threads + 5` loci, `insertReadPair` blocks forever.
- **`BamletWriter` constructor `SIGABRT` ([`eh-abort-in-bamlet-writer-constructor`](bugs/eh-abort-in-bamlet-writer-constructor/)).** Starting `writeThread_` in the initializer list before `generateMapping` and `writeHeader` leaves `writeThread_` joinable whenever either call throws (`Invalid region string: chr1:-1-0`). Stack unwinding then aborts inside `std::thread::~thread()`.

### Shared Upstream and NuExpansionHunter Memory/Arithmetic Defects

Two sanitizer-detected bugs stem from upstream v5.0.0 code preserved unchanged in NuExpansionHunter:

- **Unchecked `variantIds` bounds ([`variant-id-count-not-checked`](bugs/variant-id-count-not-checked/)).** Line `314` of `ehunter/io/LocusSpecDecoding.cpp` indexes `userDescription.variantIds[variantIndex]` without `.at()`. Listing two fewer IDs than variants triggers `SIGSEGV` or `basic_string::_M_construct` errors in both binaries. If short by one ID (`4` variants / `3` IDs or `6` variants / `5` IDs, [`run-one-short.sh`](bugs/variant-id-count-not-checked/run-one-short.sh)), spare `std::vector` capacity causes v5.0.0 to exit `0` with empty `""` IDs (`VARID=;`) while NuExpansionHunter exits `1`.
- **32-bit signed overflow in fragment origins ([`fragment-origins-int-overflow`](bugs/fragment-origins-int-overflow/)).** Evaluating `numPossibleStarts * numPossibleStarts / 2` in `int` (`FragLogliks.cpp:68` in `eh`, `:57` in `nueh`) overflows from `46,341` starts (`46,340` bp) upward. Both fuzzing patches cast through `unsigned` to avoid C++ UB while preserving wrapped values. Rebuilding v5.0.0 with 64-bit `long long` gave identical calls on the witness (`8/8050`) and across `8,189` `locus` cases, though candidates hitting small positive wrap values (`65,536` starts wraps to `0`) could gain inflated likelihoods.

### NuExpansionHunter-Specific Defects

- **Null `std::memcpy` on empty catalog ([`nueh-memcpy-null-on-empty-catalog`](bugs/nueh-memcpy-null-on-empty-catalog/)).** On `[]`, `compactCatalog` (`PreparedCatalog.cpp:340,351`) calls `std::memcpy` with `loci.data() == nullptr` and byte count `0`. UBSan flags the `nonnull` violation; runtime outputs match.
- **Deferred locus error reporting ([`nueh-locus-error-after-reading`](bugs/nueh-locus-error-after-reading/)).** Lazy initialization inside `StreamingAnalyzers::get` (`std::call_once`) delays constructor checks on unvisited loci until `finish`, after streaming the full sample (`3.55` s versus `0.01`–`0.06` s on `5,879` reads; `24` s under campaign load).

---

## 3. Undefined-Input Constraints and Cross-Cutting Diagnostics

### Input Domain Constraints (`constraints/`)

Inputs where upstream v5.0.0 lacks defined semantics—relying on stripped `assert()` macros or thread-dependent htslib read-ahead—live under [`constraints/`](constraints/) and stay disabled by default in [`harness/target.toml`](harness/target.toml):

| Constraint Directory | Invariant Required | Evidence in Upstream v5.0.0 | Behavior Outside Constraint | Adapter Toggle (Default) |
|---|---|---|---|---|
| [`inverted-region`](constraints/inverted-region/) | Catalog intervals satisfy `start <= end` | `assert(start <= stop)` in `GenomeMask::addRegion` (stripped in release); `IntervalTree` swaps ends while `GenomeMask` marks only single-bin spans | On `chr1:2430-200`, v5.0.0 genotypes accidental bin reads (`1/1`, cov `2.84`) while NuEH compact routing matches `0` reads (`./.`, cov `0`) | `inverted_regions = 0` |
| [`negative-region-extension`](constraints/negative-region-extension/) | `--region-extension-length >= 0` | Unsatisfiable range check in `ParameterLoading.cpp`; stripped `assert(start >= 0)` in `GenomeMask::addRegion:50-51` | At `-5` on `chr2:0-3` (extended `5` to `-2`), v5.0.0 hits null-store `SIGSEGV` (`GenomeMask.cpp:66`), while NuEH throws `std::bad_alloc` sizing `2^48` words (`PreparedCatalog.cpp:166`) | `negative_extension = 0` |
| [`malformed-reads-file`](constraints/malformed-reads-file/) | Valid SAM/BAM (`@SQ` headers, `QNAME <= 254` chars, CIGAR length == SEQ length) | htslib `1.10.2` parses ahead only when its thread pool is active: `eh` exits `0` at `--threads 1` and `1` at `--threads 2` on the identical file | Programs agree unless `--decode-threads` differs from `--threads`; malformed compressed headers trigger a shared htslib double-join `SIGSEGV` (`sam_state_destroy`, `sam.c:2340`) | `invalid_reads_files = 0` |

Matching those boundaries, `dfz_compare` in [`harness/adapter.cpp`](harness/adapter.cpp) applies just three narrow exemptions. Invalid values of rewrite-only options (`rewrite_option_errors = 1`, off by default) are excused when v5.0.0 succeeds and NuExpansionHunter errors out. Non-signal mismatches on `inverted-region` cases are ignored when `inverted_regions = 1`. Finally, simultaneous AddressSanitizer `"Joining already joined thread"` crashes inside bundled htslib's `sam_state_destroy` (`sam.c:2340`) on invalid SAM/BAM files are filtered out.

### Additional Codebase and Toolchain Observations

- **Tautological `--region-extension-length` validation.** In `io/ParameterLoading.cpp` (`assertValidity`, lines 208–216 in v5.0.0 and lines 269–270 in NuExpansionHunter), the error text specifies `500` to `1500`, yet the code tests `length < 500 && length > 1500`. Nothing satisfies that condition. On ordinary loci away from contig starts, both programs emit identical bytes at `499`, `50`, `1`, `0`, `-5`, `1501`, and `100000`.
- **Clang UBSan unaligned 32-bit access through `hts_endian.h`.** Enabling `-fsanitize=alignment` under Clang halts roughly `800` of `1,100` seed runs in NuExpansionHunter at unaligned 32-bit loads or stores in `io/BamletWriter.cpp:731` (`u32_to_le`) and `sample/HtsFileStreamer.cpp:122`, `:131`, `:182` (`le_to_u32`). Bundled htslib declares `typedef uint32_t uint32_u __attribute__((__aligned__(1)))` (`hts_endian.h`). GCC honors that 1-byte alignment attribute as defined behavior, whereas Clang's sanitizer still traps (`"requires 4 byte alignment"`). Upstream v5.0.0 never calls those helpers directly, so `-fno-sanitize=alignment` keeps that benign trap from hiding real bugs.
- **Multi-threaded `path-aligner` scaling and `N`-literal memory.** Under `--aligner path-aligner` on an idle host, NuExpansionHunter distributes CPU work across threads (`4.0` s at `1` thread down to `0.66` s wall / `4.0` s CPU at `8` threads), whereas v5.0.0 stays at `4.3` s across `1`–`8` threads. Heavy oversubscription (`48` concurrent copies on `16` CPUs) flips median wall time to `15.3` s versus `12.1` s. Across all seeds combined, NuExpansionHunter needs `34` s (`59` MB peak) versus `124` s (`172` MB peak) for v5.0.0, though `7` degenerate `N` literals require `1.5x`–`1.9x` more RAM in NuExpansionHunter (`1.2`–`4.2` GB versus `0.7`–`2.2` GB).

---

## 4. Directory Layout and Reproduction

```text
expansionhunter/
├── README.md                  # Master audit report (this document)
├── bugs/                      # 8 confirmed crashes, OOB reads, overflows, and timing defects
│   ├── eh-abort-in-bamlet-writer-constructor/
│   ├── eh-abort-on-worker-exception/
│   ├── eh-genome-mask-out-of-bounds/
│   ├── eh-hang-after-worker-exception/
│   ├── fragment-origins-int-overflow/
│   ├── nueh-locus-error-after-reading/
│   ├── nueh-memcpy-null-on-empty-catalog/
│   └── variant-id-count-not-checked/
├── constraints/               # 3 undefined-domain input shapes and htslib double-join analysis
│   ├── inverted-region/
│   ├── malformed-reads-file/
│   └── negative-region-extension/
├── harness/                   # Differential fuzzing adapter, build script, seed generator, UNREACHABLE.md
└── patches/                   # 6 temporary v5.0.0 patches (eh-0001..0006) + 3 NuEH patches (nueh-0001..0003)
```

To reproduce any witness case against unpatched ExpansionHunter v5.0.0 and NuExpansionHunter binaries, pass their paths via `EH` and `NUEH`:

```bash
# Run any bug or constraint witness script
EH=/path/to/ExpansionHunter-v5.0.0 NUEH=/path/to/NuExpansionHunter ./bugs/eh-abort-on-worker-exception/run.sh
EH=/path/to/ExpansionHunter-v5.0.0 NUEH=/path/to/NuExpansionHunter ./bugs/variant-id-count-not-checked/run-one-short.sh
EH=/path/to/ExpansionHunter-v5.0.0 NUEH=/path/to/NuExpansionHunter ./constraints/negative-region-extension/run.sh
```

For sanitizer-only undefined behavior witnesses (`fragment-origins-int-overflow`, `nueh-memcpy-null-on-empty-catalog`, and deterministic trapping on `variant-id-count-not-checked`), build the target binaries with `-fsanitize=address,undefined -fno-sanitize=alignment -D_GLIBCXX_ASSERTIONS` before running the witness command.
