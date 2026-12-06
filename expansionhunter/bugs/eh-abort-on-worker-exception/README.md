# Worker Thread Exception Rethrow Causes `SIGABRT` in v5.0.0

When locus analyzer initialization or streaming locus genotyping raises an exception on a worker thread, ExpansionHunter v5.0.0 (`9f5db1d`) crashes with `SIGABRT` (`terminate called after throwing an instance of 'std::logic_error'`). NuExpansionHunter (`96bdca4`) logs the identical error text and exits cleanly with status `1`. Neither binary produces VCF or JSON output.

## Witness Catalog and Reproduction

Under default command-line flags, supplying two `RareRepeat` entries within a single catalog locus triggers an analyzer-construction exception:

```json
{ "LocusId": "L0", "LocusStructure": "(CAG)*CAACAG(AT)*",
  "ReferenceRegion": ["chr1:1300-1330", "chr1:1336-1348"], "VariantType": ["RareRepeat", "RareRepeat"] }
```

Executing [`run.sh`](run.sh) against unpatched builds reproduces the crash:

```text
EH=/path/to/ExpansionHunter-v5.0.0 NUEH=/path/to/NuExpansionHunter ./run.sh
eh exit=134     (SIGABRT)   Region L0 must not have more than one rare repeat
nueh exit=1                 Region L0 must not have more than one rare repeat
```

Three additional validation failures hit these same worker-thread sites: `Error rate must be positive and less than 1`, `Likelihood Ratio threshold must be positive`, and `Invalid SMN specification`.

## Root Cause in Thread Pool Error Propagation

Upstream v5.0.0 dispatches both initialization and genotyping across raw `std::thread` workers whose `catch` clauses store `std::current_exception()` for the main thread, log the message, and still execute `throw;`:

- `locus/LocusAnalyzerUtil.cpp` inside `initializeLocusAnalyzerThread`, lines 98 and 106 (`throw;`).
- `sample/HtsStreamingSampleAnalysis.cpp` inside `analyzeLocus`, lines 196 and 204 (`throw;`).

Uncaught exceptions escaping a `std::thread` entry function invoke `std::terminate` immediately. Worse still, the main-thread inspection blocks intended to rethrow captured worker exceptions (`LocusAnalyzerUtil.cpp:134` and `HtsStreamingSampleAnalysis.cpp:340`) execute right after thread creation—prior to joining the worker threads. Consequently, the main thread typically checks the shared flag before any worker fails, and `std::terminate` kills the process before execution ever reaches `join()`.

## Fuzzing Patch and Included Files

In [`../../patches/eh-0001-worker-thread-exceptions.diff`](../../patches/eh-0001-worker-thread-exceptions.diff), worker `catch` blocks stop rethrowing locally, and the main thread joins every worker before inspecting and rethrowing stored exceptions. Fuzzing builds enable this patch via `target.toml` (`[side.a] patches`) so deeper behavioral differences remain visible behind invalid-locus errors.

| Path | Contents |
|---|---|
| `in/` | Reference FASTA, dual-`RareRepeat` catalog, and sample reads |
| `run.sh` | Reproduction script for unpatched `EH` and `NUEH` binaries |
| `observed/` | Saved stderr/stdout logs and outputs from unpatched reference runs |
| `case.bin` | Decoded fuzzing input |
| `finding.txt` | Original campaign finding summary |
