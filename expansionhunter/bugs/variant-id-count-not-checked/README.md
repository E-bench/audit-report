# Unchecked `variantIds` Indexing When Variant IDs Are Fewer Than Variants

Both ExpansionHunter v5.0.0 (`9f5db1d`) and NuExpansionHunter (`96bdca4`) read past the end of `userDescription.variantIds` whenever a multi-variant locus supplies too few `VariantId` strings. Sanitizer and hardened-library builds caught this inherited upstream defect (`ehunter/io/LocusSpecDecoding.cpp:314`).

## Out-of-Bounds Vector Access

In `in/catalog.json`, locus `L0` declares two repeat variants (`RareRepeat` and `Repeat`) while listing only a single `VariantId` entry:

```json
{ "LocusId": "L0", "LocusStructure": "CAACAG(CAG)*CAACAG(AT)*CAACAG",
  "ReferenceRegion": ["chr1:1306-1336", "chr1:1342-1354"], "VariantType": ["RareRepeat", "Repeat"],
  "VariantId": ["LL0_v1"] }
```

During catalog loading, `decodeLocusSpecification` checks bounds on `referenceRegions` and `variantTypesFromUser` via `.at()`, yet indexes `variantIds` with unchecked `operator[]`:

```cpp
// ehunter/io/LocusSpecDecoding.cpp:311-314 (identical in both codebases)
const GenomicRegion& referenceRegion = userDescription.referenceRegions.at(variantIndex);
VariantTypeFromUser variantDescription = userDescription.variantTypesFromUser.at(variantIndex);
const string& variantId = userDescription.variantIds[variantIndex];          // no bounds check
```

Reading past `variantIds.size()` interprets adjacent heap memory as a `std::string`. Outcomes vary across runs. On unpatched reference builds (`EH=... NUEH=... ./run.sh`), both binaries sometimes exit `1` with `Error loading locus L0: basic_string::_M_construct null not valid` and sometimes crash with `SIGSEGV` on the exact same catalog, whereas trailing bytes that happen to resemble a valid string get written directly into VCF and JSON outputs.

Compiling either codebase with `-D_GLIBCXX_ASSERTIONS` or `-fsanitize=address` traps deterministically at line 314 (`sanitizer-eh.txt` records the upstream report; NuExpansionHunter faults at the identical line):

```text
std::vector<std::string>::operator[](unsigned long) const: Assertion '__n < this->size()' failed
    #5 ehunter::decodeLocusSpecification(...) ehunter/io/LocusSpecDecoding.cpp:314:43
    #6 ehunter::loadLocusCatalogFromDisk(...) ehunter/io/CatalogLoading.cpp:224:40
```

## Silent Empty IDs and Output Divergence When Short by One

When `VariantId` omits just one entry (`4` variants with `3` IDs, or `6` variants with `5` IDs), `variantIds[variantIndex]` lands inside spare capacity that `std::vector` reserved during growth without constructing an element. Running [`run-one-short.sh`](run-one-short.sh) on empty-reads inputs (`in-one-short/`, eight consistent trials per binary) exposes a silent output split on unpatched builds:

| Catalog (`in-one-short/`) | ExpansionHunter v5.0.0 | NuExpansionHunter |
|---|---|---|
| 4 variants, 3 IDs (`cat_4v_3ids.json`) | Exits `0`; fourth variant receives ID `""` (`VARID=;` in VCF, key `""` under `Variants` in JSON) | Exits `1`, `Error loading locus L0: basic_string::_M_create` |
| 6 variants, 5 IDs (`cat_6v_5ids.json`) | Exits `0`; sixth variant receives ID `""` | Exits `1`, `Error loading locus L0: basic_string::_M_create` |
| 4 variants, 4 IDs; 6 variants, 6 IDs (controls) | Exits `0` with catalog IDs | Exits `0` with catalog IDs |

Neither binary flags the catalog mistake. Instead, their outputs diverge solely because uninitialized vector storage holds different bytes in each process. Shortening the list by two IDs caused both binaries to fail with the error quoted earlier.

## Fuzzing Patches and Directory Layout

Patches [`../../patches/eh-0005-variant-id-count.diff`](../../patches/eh-0005-variant-id-count.diff) and [`../../patches/nueh-0002-variant-id-count.diff`](../../patches/nueh-0002-variant-id-count.diff) switch line 314 to `userDescription.variantIds.at(variantIndex)` alongside its neighboring `.at()` calls so both implementations reject short ID arrays and exit `1`.

| Entry | Contents |
|---|---|
| `in/`, `run.sh` | Primary two-variant, one-ID catalog witness and runner |
| `in-one-short/`, `run-one-short.sh` | Spare-capacity catalogs (4v/3ids, 6v/5ids, and controls) and comparison script |
| `observed/`, `sanitizer-eh.txt` | Reference logs and hardened/ASan stack trace at `LocusSpecDecoding.cpp:314` |
| `case.bin`, `finding.txt` | Minimized `catalog`-surface input and campaign record |
