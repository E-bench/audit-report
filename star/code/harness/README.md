# Differential Fuzzing Harness

Core harness code spans four files: `srf_core.h` (input decoder, process runner, output comparator, and archive writer), `fuzz_entry.cpp` (`LLVMFuzzerTestOneInput` plus per-engine coverage wiring), `srf_tool.cpp` (standalone `replay`, `sig`, `min`, `export`, and `decode` subcommands), and `params_table.inc` (generated via `../tools/gen_params.py`). Run `../scripts/build.sh` (step `harness`) to compile all targets.

## Execution Architecture

Given a raw byte buffer, the harness decodes a synthetic test case, launches both aligners as child processes, normalizes their outputs, and distills any behavioral mismatch into a compact **signature**. Known differences never abort the fuzzer. Instead, the harness archives a bounded sample of inputs per signature on disk so fuzzing continues uninterrupted across new parameter and read combinations.

```
fuzzer ──bytes──▶ harness (harness/srf_core.h)
                    1. decode bytes → reads / files / parameters
                    2. run STAR and rustar-aligner (two child processes)
                    3. compare outputs → atoms → signature
                    4. store the input under <find>/<hash of signature>/
                    5. feed back coverage of both children + one "virtual edge" per signature
```

- **Engine portability.** Exposing `LLVMFuzzerTestOneInput` in `fuzz_entry.cpp` lets identical C++ source link directly against AFL++ (including LibAFL's `libafl-fuzz` driver), libFuzzer, and honggfuzz.
- **Dual-child edge tracking.** While STAR builds with `afl-clang-fast++` (59,431 edges), `rustar-aligner` compiles in release mode using `rustc` SanitizerCoverage linked against the AFL++ runtime (180,142 edges). During each execution, both children populate isolated shared-memory bitmaps that the parent harness merges into the active fuzzer map.
- **Virtual divergence edges.** Whenever a run produces a difference signature, the harness sets a dedicated virtual coverage bit so inputs exposing novel discrepancy patterns survive queue culling even without hitting new code paths.
- **Black-box baseline.** Setting `SRF_NOFEEDBACK=1` disables edge and divergence bitmaps alike, isolating pure mutation throughput.
- **Uninstrumented verification.** Before minimization, `tools/minimize.py` replays every archived candidate on clean reference binaries (`STAR_ref` from the stock `g++` Makefile and `rustar_ref` from `cargo build --release`).
- **Concolic integration.** On raw-file surfaces, SymQEMU traces unmodified binaries across AFL++ queue entries inside `concolic/` and returns solver-generated inputs back to AFL++; see [`../concolic/README.md`](../concolic/README.md).

Single-core throughput averages roughly 90 ms per dual-aligner test case.

## Input Surfaces

| `SRF_SURFACE` | Decoded Input Representation | Invoked Mode | Compared Outputs |
|---|---|---|---|
| `align` | Structured payload: reference world, library layout, 7 parameter slots, up to 12 read records | `alignReads` against a pre-built genome index | Per-read `Aligned.out.sam`, `SJ.out.tab`, `Log.final.out`, `ReadsPerGene.out.tab`, `Chimeric.out.junction`, `Unmapped.out.mate*`, exit status |
| `solo` | Structured records converted into paired cDNA and cell-barcode/UMI reads | STARsolo `CB_UMI_Simple` | Full `Solo.out/` directory tree and exit status |
| `fastq` | Raw input bytes passed directly as the FASTQ reads file | `alignReads` with default parameters on world `w1` | Same outputs as `align` |
| `fasta` | Raw input bytes passed directly as `genome.fa` | `genomeGenerate` | Chromosome metadata tables, `Genome`, `SA`, `SAindex`, exit status |
| `gtf` | Raw input bytes passed directly as the GTF annotation | `genomeGenerate` paired with world `w1`'s genome | All `fasta` index artifacts plus splice-junction, exon, transcript, and gene tables |

Each 32-byte structured read record specifies a genomic or transcriptomic origin, read length, strand, base-quality profile, and up to eight edit operations: base substitution, insertion, deletion, splice junction (fixed-length or snapped onto canonical `GT..AG` / `CT..AC` motifs), chimeric jump to another locus, `N` stretch, random 5'/3' overhangs, poly-A tail, length truncation, or low-quality run. For paired-end records, inner fragment distances span `-400` to `10,000` bp.

Five synthetic reference worlds (`tools/make_worlds.py`) are indexed ahead of time by both programs, producing byte-identical index files on every world:
- `w0`: single random chromosome without gene annotations.
- `w1`: three chromosomes carrying multi-exon genes.
- `w2`: tandem repeats, low-complexity stretches, and runs of `N` bases.
- `w3`: twenty short contigs indexed with `--genomeChrBinNbits 10`.
- `w4`: soft-masked and IUPAC ambiguity bases, multi-word FASTA header descriptions, `GC-AG` / `AT-AC` / non-canonical annotated introns, and overlapping gene models.

Parameter tables (`tools/gen_params.py` → `harness/params_table.inc`) cover 87 documented STAR alignment flags supported by `rustar`—excluding file paths, thread/memory controls, and separate operational modes—drawing candidate values from documented presets or boundary values around defaults. Under `solo`, a dedicated 13-parameter table governs barcode, UMI, filtering, and multimapper settings.

## Difference Signatures and Grouping

Individual mismatch atoms pinpoint exact output discrepancies, such as `sam:CIGAR`, `sam:tagNH`, `sam:maponly_star`, `sj:col7`, `exit:star=ok,rustar=err,rmsg:<error template>`, `idx:SAindex:bytes`, or `solo:Gene/raw/matrix.mtx:nlines`. Concatenating `surface/layout [changed parameters] atoms` yields a complete signature—emitted per read on SAM alignments and per test case on genome indexes or `Solo.out` trees.

Downstream triage collapses raw signatures through four hierarchical levels: signature → cell (matching surface, layout, difference atoms, active parameters, and input features) → group (minimized parameter subset plus difference atoms) → class (group partitioned by minimized input features). One minimized reproducer represents each class; see [`../../REPORT.md`](../../REPORT.md), section 3.
