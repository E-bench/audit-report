# Unjoined Thread Abort in `BamletWriter` Constructor

ExpansionHunter v5.0.0 (`9f5db1d`) terminates abruptly with `SIGABRT` whenever alignment-writer initialization fails mid-constructor. NuExpansionHunter (`96bdca4`) surfaces the underlying region error cleanly and exits with status `1`. Neither implementation writes `r.vcf` or `r.json`.

## Triggering Input and Divergence

Placing a catalog locus at coordinate `0` of its reference contig while supplying `--region-extension-length 1` pushes the computed left flank to `-1`:

```json
{ "LocusId": "L0", "LocusStructure": "(CNG)*", "ReferenceRegion": "chr1:0-15", "VariantType": "RareRepeat", ... }
```

Although upstream parameter loading intends to restrict `--region-extension-length` to `500`–`1500`, its range guard in `ParameterLoading.cpp` never rejects out-of-range integers (see [`../../README.md`](../../README.md)). Running [`run.sh`](run.sh) against unpatched reference binaries demonstrates the split outcome:

```text
EH=/path/to/ExpansionHunter-v5.0.0 NUEH=/path/to/NuExpansionHunter ./run.sh
eh exit=134     (SIGABRT)   terminate called without an active exception
nueh exit=1                 Invalid region string: chr1:-1-0
```

Upstream v5.0.0 prints no diagnostic explaining why execution aborted.

## Constructor Lifetime Defect

Inside [`ehunter/io/BamletWriter.cpp`](../../patches/eh-0004-bamlet-writer-constructor.diff) (lines 66–79), `BamletWriter` spawns its background writer thread in the member initializer list before running throwing setup operations in the constructor body:

```cpp
// ehunter/io/BamletWriter.cpp:66-79
    , writeThread_(&BamletWriter::writeHtsAlignments, this)
{
    for (const auto& locusSpec : regionCatalog)
    {
        graphReferenceMappings_.emplace(locusSpec.locusId(), generateMapping(contigInfo, locusSpec));   // can throw
    }

    writeHeader();                                                                                      // can throw
}
```

Here `generateMapping` invokes `ReferenceInterval::parseRegion("chr1:-1-0")`, which throws an exception; any failure inside `writeHeader()` (`Failed to write header`) follows the identical unwinding path. Constructor execution never completes. Because the object was never fully constructed, C++ skips `BamletWriter::~BamletWriter()`, where the writer queue is normally closed and joined, and instead destroys already-initialized data members directly—invoking `std::thread::~thread()` (`BamletWriter.cpp:79` under sanitizer builds) on a still-joinable `writeThread_` and calling `std::terminate`.

## Fuzzing Mitigation and Witness Artifacts

Applying [`../../patches/eh-0004-bamlet-writer-constructor.diff`](../../patches/eh-0004-bamlet-writer-constructor.diff) wraps the constructor body in a `try`/`catch` block that pushes a null sentinel onto `writeQueue_`, joins `writeThread_`, and rethrows the active exception. With that fix applied, v5.0.0 prints `Invalid region string: chr1:-1-0` and exits `1` just like NuExpansionHunter.

| Artifact | Purpose |
|---|---|
| `in/` | Reference FASTA, variant catalog, and input reads triggering `chr1:-1-0` |
| `run.sh` | Witness runner comparing unpatched `EH` and `NUEH` binaries |
| `observed/` | Captured logs from unpatched reference builds |
| `case.bin` | Raw fuzzer test case from which `in/` was decoded |
| `finding.txt` | Recorded campaign signature metadata |
