# ALN-19 — Numeric Read IDs Omitted from Chimeric.out.junction Under --outSAMreadID Number

When `--outSAMreadID Number` accompanies `--chimSegmentMin 12`, STAR 2.7.11b replaces each FASTQ read identifier with its 1-based sequential index across every output stream, whereas `rustar-aligner` (`32fbbc1`) still prints the raw FASTQ header token in column 10 of `Chimeric.out.junction`. Absent from the 119-witness formal baseline and `DATAPOINTS.md`, this defect originates in the Rust implementation.

Because unpatched `rustar` (`rustar_ref`) diverges on input cell `c171384` for unrelated reasons—above all `Y4-1`—isolating the junction-identifier bug requires first applying the 43-patch baseline bundle (`../patches/ALL-rustar.diff`). Applied standalone on top of that baseline and evaluated across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) eliminates the discrepancy cleanly.

## Reproducing the Discrepancy

To execute both aligners from scratch and inspect exit statuses alongside file diffs, invoke [`run.sh`](run.sh):

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within a few seconds, index generation and read mapping populate `out/star/` and `out/rustar/`.

| Path | Description |
|---|---|
| `genome.fa` | Reference FASTA sequence |
| `reads_1.fq` | Single-end FASTQ input (mate 1) |
| `run.sh` | Builds indices for both tools, runs alignment, and prints exit codes plus diffs |
| `observed/` | `run.log` from unmodified binaries with small output artifacts (indices omitted), alongside `run_<STAR build>_<rustar build>.log` from patched builds |
| `fix.diff` | Patch for `rustar`; apply with `patch -p1` on `32fbbc1` after `../patches/ALL-rustar.diff` |
| `case.bin` | Compact fuzzer input from which test files were decoded |
| `evidence/` | Experimental logs (`evidence/logs/all_chimname_normq.txt`) supporting this report |
| `meta.json` | Machine-readable metadata for witness `c171384` |

Recorded output in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
--- Chimeric.out.junction (STAR < > rustar)
1c1
< chr1	4086	+	chr1	2586	+	0	0	1	1	4031	55M45S	2587	55S45M
---
> chr1	4086	+	chr1	2586	+	0	0	1	r0	4031	55M45S	2587	55S45M
```

## Build Matrix Comparison

| STAR Build | rustar Build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: `Chimeric.out.junction` differs |
| `STAR_ref` | `rustar_ALLRS` | Differs: `Chimeric.out.junction` differs |
| `STAR_ref` | `rustar_ALL2` | Identical except for the `-nan%` entry in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | Identical except for the `-nan%` entry in `Log.final.out` (`Y10-2`) |

Unmodified upstream binaries carry the `_ref` suffix. `rustar_ALLRS` incorporates the initial 43 Rust fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` applies all 13 C++ fixes. Harness comparisons ignore runtime logs, `@PG`/`@CO` headers, mate-record ordering, the `-nan%` line in `Log.final.out`, and outputs from runs where both executables return errors; full conventions appear in [`../METHODS.md`](../METHODS.md).

## Root-Cause Code Trace

Triggering this mismatch requires both `--chimSegmentMin 12` and `--outSAMreadID Number` on reproducer cell `c171384` (`cells.txt`, listed in `../results/analysed_reproducers.tsv`). Inside `Aligned.out.sam`, both tools agree completely and emit `1` as `QNAME`. Only column 10 of `Chimeric.out.junction` diverges: `1` vs `r0`.

In STAR (`source/ReadAlignChunk_processChunks.cpp` L117-121), enabling `outSAMreadIDnumber` overwrites the read name buffer with the numeric read index during chunk ingestion. Downstream chimeric writers (`source/ReadAlign_chimericDetectionOldOutput.cpp` L65 and `source/ChimericAlign_chimericJunctionOutput.cpp` L8) simply print `readName+1`, automatically inheriting the numeric string.

By contrast, `rustar` (`32fbbc1` + `../patches/ALL-rustar.diff`) computes `out_read_name` in `src/lib.rs` L1978-1983 and L3596-3600 for SAM output alone. Meanwhile, chimeric detection stores the original `read.name` (`src/chimeric/detect.rs` L1166), which the junction writers later output unchanged at `src/lib.rs` L2333 and L4132.

## Patch Verification & Scope

Dropping `--outSAMreadID` makes both programs agree apart from the `Y10-2` `-nan%` formatting line. Applying [`fix.diff`](fix.diff) overwrites each chimeric record's read identifier with `out_read_name` whenever `Number` mode is active, covering both single-end and paired-end pipelines. Compiled into test build `chimname`, that change resolves `c171384` without altering any other case (`evidence/logs/all_chimname_normq.txt`).

Three adjacent modes were left untested here: paired-end inputs, `--chimMultimapNmax` above `0`, and `--chimOutType WithinBAM` (which already formats records using `out_read_name`).
