# ALN-20 — Missing Parameter Guard for --peOverlapNbasesMin with Legacy Chimeric Junctions

Passing `--chimSegmentMin 12` alongside `--peOverlapNbasesMin 20` under default chimeric settings (`--chimMultimapNmax 0` and `--chimOutType Junctions`) causes STAR 2.7.11b to abort with exit code `102`. On the exact same command, `rustar-aligner` (`32fbbc1`) omits that compatibility check, maps the input reads, and exits `0`.

Not present among the 119-witness formal baseline cases, this newly identified discrepancy stems from missing parameter validation in the Rust port. Although unpatched `rustar` (`rustar_ref`) also diverges on witness `c176028` through other bugs (`Y4-1` foremost), applying the initial 43-patch bundle (`../patches/ALL-rustar.diff`) isolates the exit-code mismatch. Standalone verification of [`fix.diff`](fix.diff) on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses ([`../dedup/`](../dedup/)) removes the divergence.

## Observed Behavior Across Builds

| STAR Binary | rustar Binary | Comparison Summary |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: indexing succeeds in both (`0`), alignment fails in STAR (`102`) while `rustar` exits `0` |
| `STAR_ref` | `rustar_ALLRS` | Differs: indexing succeeds in both (`0`), alignment fails in STAR (`102`) while `rustar` exits `0` |
| `STAR_ref` | `rustar_ALL2` | Matches (both aligners reject the flag combination with a nonzero exit) |
| `STAR_fix2` | `rustar_ALL2` | Matches (both aligners reject the flag combination with a nonzero exit) |

Reference builds (`_ref`) are unmodified upstream sources; `rustar_ALLRS` adds the first 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust fixes, and `STAR_fix2` carries all 13 STAR patches. Excluded from output comparisons are timing logs, `@PG`/`@CO` lines, mate-pair ordering, the `-nan%` field in `Log.final.out`, and files produced when both tools error out (see [`../METHODS.md`](../METHODS.md) for methodology and build naming).

Captured execution trace in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=102
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
0a1
> r0	0	chr1	1711	255	100M	*	0	0	CATTCAGTGTGTGAAAACGGAAACATCACGCGATGAGGCAGGGAGTTATTAGTCCTAGGCTTCCCATTATTTGACCCGATCAGCAGTTCAATACATAATC	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- Chimeric.out.junction (STAR < > rustar)
```

## Parameter Validation Analysis

Reproducer cell `c176028` (`cells.txt`, cataloged in `../results/analysed_reproducers.tsv`) supplies both `--chimSegmentMin 12` and `--peOverlapNbasesMin 20`. During startup, STAR terminates with status `102` and prints `"EXITING because of fatal PARAMETERS error: --chimMultimapNmax 0 (default old chimeric detection) and --peOverlapNbasesMin > 0 (merging ovelrapping mates) presently only works with --chimOutType WithinBAM"`.

Within `source/ParametersChimeric_initialize.cpp` L90-97—entered only when `segmentMin > 0` at L13—STAR executes `if (pP->peOverlap.NbasesMin > 0) { if (multimapNmax == 0 && (out.junctions || out.samOld)) exitWithError(...) }`. Inspecting `src/params/mod.rs` L2023-2055 on `32fbbc1 + ALL-rustar.diff` confirms that the `--chimOutType` validation block contains no corresponding check.

Controlled runs in `evidence/logs/exp.txt` (section ALN-20) verify the boundary conditions:
- Supplying either flag without the other produces identical outputs.
- Switching to `--outSAMtype BAM Unsorted --chimOutType WithinBAM` or raising `--chimMultimapNmax 1` satisfies STAR's guard, allowing both tools to exit `0`.
- Compiling [`fix.diff`](fix.diff) into test build `parchk` adds the matching parameter check so the Rust binary aborts with an error just like STAR.

What `rustar`'s unguarded alignment output represents semantically remains undefined: because STAR lacks chimeric detection for merged mates in legacy junction mode, no reference baseline exists for comparison.

## Bundle Contents & Execution

Run [`run.sh`](run.sh) with paths to both executables:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution finishes in seconds and populates `out/star/` plus `out/rustar/`.

| Artifact | Purpose |
|---|---|
| `genome.fa` | Reference genome FASTA |
| `reads_1.fq` | Mate-1 FASTQ reads |
| `run.sh` | Generates both genome indices, runs mapping, and reports exit statuses and diffs |
| `observed/` | Unmodified `run.log` with small output files (indices excluded) plus patched `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Parameter-validation patch (`patch -p1` on `rustar` `32fbbc1` after `../patches/ALL-rustar.diff`) |
| `case.bin` | Binary fuzz seed decoded into this test bundle |
| `evidence/` | Parameter-sweep logs (`evidence/logs/exp.txt`) |
| `meta.json` | Structured summary of witness `c176028` |
