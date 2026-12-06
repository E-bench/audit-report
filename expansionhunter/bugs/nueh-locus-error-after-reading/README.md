# Deferred Invalid-Locus Rejection After Full Sample Streaming in NuExpansionHunter

NuExpansionHunter (`96bdca4`) validates locus analyzer invariants lazily rather than upfront, causing invalid catalog loci without mapped reads to be rejected only after the entire alignment stream has been read and aligned. Both programs emit the exact same error message and exit code `1`, differing solely in when validation runs.

## Timing Divergence on Witness Input

Catalog `in/catalog.json` defines an invalid locus `L1` carrying two `RareRepeat` variants alongside a second valid locus populated by `5,879` read records:

```json
{ "LocusId": "L1", "LocusStructure": "(CAG)*CAACAG(AT)*",
  "ReferenceRegion": ["2:1300-1330", "2:1336-1348"], "VariantType": ["RareRepeat", "RareRepeat"], ... }
```

Both implementations reject `L1` with `Region L1 must not have more than one rare repeat`. Whereas patched v5.0.0 aborts startup before reading a single record, NuExpansionHunter streams and aligns all `5,879` records first (three runs each on an idle host):

```text
v5.0.0 (with eh-abort-on-worker-exception patch)   0.01 to 0.06 s   exit 1
NuExpansionHunter                                  3.55 s           exit 1

nueh.log:  [Initializing all loci]
           [Streaming reads]
           [Analyzing read evidence]
           [Region L1 must not have more than one rare repeat]
```

Under parallel campaign load, NuExpansionHunter needed `24` seconds on this witness—crossing the `20`-second harness timeout while v5.0.0 failed immediately—which surfaced the case as `timeout:nueh`. Unpatched v5.0.0 dies with `SIGABRT` in the same `0.01`–`0.06` s window (see [`../eh-abort-on-worker-exception`](../eh-abort-on-worker-exception/)). Wasted runtime on whole-genome BAM files was not benchmarked.

## Eager vs. Lazy Analyzer Construction

During `"Initializing all loci"`, upstream v5.0.0 instantiates `LocusAnalyzer` objects for every catalog entry upfront, executing constructor validation before opening the read stream. By contrast, NuExpansionHunter constructs each locus analyzer on demand inside `StreamingAnalyzers::get` (`sample/HtsStreamingSampleAnalysis.cpp`, guarded by `std::call_once`), touching unvisited loci at the latest inside `finish` once `"Analyzing read evidence"` has started. Every other invariant enforced by that constructor experiences the same deferral.

## Reproduction and Unpatched Status

Invoke `EH=... NUEH=... ./run.sh` and compare elapsed wall-clock times. No fuzzing patch is applied for this behavior: forcing eager construction across all loci at startup would alter NuExpansionHunter's normal streaming execution path on every valid input as well. Campaign rechecks therefore retain such cases under `timeout:nueh` whenever host load pushes sample streaming past `20` seconds.

| Path | Contents |
|---|---|
| `in/` | Reference FASTA, multi-locus catalog (`L1` invalid), and 5,879-record `reads.bam` |
| `run.sh` | Witness script running both binaries in streaming mode |
| `observed/` | Unpatched reference logs |
| `case.bin`, `finding.txt` | Fuzzing input (`locus` surface) and campaign finding note |
