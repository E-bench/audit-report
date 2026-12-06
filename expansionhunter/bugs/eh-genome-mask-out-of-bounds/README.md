# Out-of-Bounds `GenomeMask` Read on Unrecognized Mate Contig

ExpansionHunter v5.0.0 (`9f5db1d`) indexes `mask_[-1]` whenever a streamed alignment record carries an unmapped or unrecognized mate contig, triggering `SIGSEGV` or nondeterministic execution depending on adjacent heap bytes. NuExpansionHunter (`96bdca4`) guards negative contig IDs explicitly. Upstream divergence on negative contig indices is documented as limit 6 of NuExpansionHunter's identity guarantee (`docs/07_Performance.md`, "Negative contig indices").

## Reproduction and Trigger

Line 11 of `in/reads.sam` holds a mapped alignment whose mate reference field (`RNEXT`) equals `P`, a contig name absent from the SAM header, which causes htslib to warn `"urecognized mate reference name; treated as unmapped"` and assign `-1` as the mate contig index. Setting `RNEXT` to `*` on a mapped read yields `-1` too.

```text
EH=/path/to/ExpansionHunter-v5.0.0 NUEH=/path/to/NuExpansionHunter ./run.sh
eh exit=139     (SIGSEGV)
nueh exit=0
```

Changing `RNEXT` to `=` on line 11 restores exit code `0` in v5.0.0. Because `mask_[-1]` reads unowned memory preceding `mask_.data()`, unpatched v5.0.0 crashes on some runs and silently proceeds on others.

## Missing Lower-Bound Check

Before inspecting mate flags during streaming read extraction (`sample/HtsStreamingSampleAnalysis.cpp`), upstream v5.0.0 calls `targetRegionMask.query(currentMateContigId(), currentMatePosition())`, where `GenomeMask::query` (`sample/GenomeMask.cpp:38-46`) checks only `contigId >= static_cast<int>(mask_.size())`. Negative indices slip right through. Consequently, `contigId == -1` dereferences `mask_[-1]`.

## Harness Patch and Directory Contents

Patch [`../../patches/eh-0002-genome-mask-negative-contig.diff`](../../patches/eh-0002-genome-mask-negative-contig.diff) adds `contigId < 0` to `GenomeMask::query`, returning `false` just as NuExpansionHunter does. Campaign builds include this patch under `[side.a] patches` in `target.toml`, whereas [`run.sh`](run.sh) exercises unpatched binaries directly.

| Path | Description |
|---|---|
| `in/` | Reference FASTA, catalog JSON, and `reads.sam` with `RNEXT` = `P` at line 11 |
| `run.sh` | Witness script running both binaries with default streaming options |
| `case.bin` | Minimized fuzz input from the `sam` surface |
