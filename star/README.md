# STAR 2.7.11b vs rustar-aligner 32fbbc1: Root Causes Found by Differential Fuzzing

Multiple open-source fuzzers executed STAR and `rustar-aligner` side by side on generated inputs and compared their normalized outputs. Discrepancies traced back to **107 root causes**, including **54** absent from the prior 119-witness formal verification baseline. Every root cause lives in a self-contained `<ID>/` directory containing a minimal diverging input, `run.sh`, recorded outputs under `observed/`, and—for 95 IDs—a prototype patch eliminating the mismatch. Under shared-patch deduplication ([Distinct bugs](#distinct-bugs)), those 107 root causes represent **at most 83 distinct bugs**.

Browse **[ROOT_CAUSES.md](ROOT_CAUSES.md)** for the full catalog or **[index.tsv](index.tsv)** for the machine-readable table. Campaign statistics, patch-matrix coverage, fuzzer comparisons, and contrasts against formal model checking appear in **[REPORT.md](REPORT.md)**, while **[METHODS.md](METHODS.md)** documents the eight cluster verification protocols.

## Notable Bugs

| ID | Program | Failure or Divergence | Trigger Condition |
|---|---|---|---|
| [ALN-01](ALN-01/) (= Y4-1) | `rustar` | `winBinNbits` is never capped at the index's `genomeChrBinNbits`; on contigs shorter than 65 kb, alignment windows overwrite one another and reads lose their optimal locus (accounts for 6,120 of 6,871 difference groups) | Any index built with `--genomeChrBinNbits` below 16, as the STAR manual recommends for assemblies with many small contigs |
| [ALN-04](ALN-04/) | `rustar` | When an alignment window fills with anchor seeds, STAR drops the read whereas `rustar` maps it | Default parameters |
| [ALN-05](ALN-05/) | `rustar` | Seeds sharing a read start are re-sorted by length, altering primary and `HI` ordering among equal-score alignments contrary to `rustar`'s `DIVERGENCE.md` §1.1 | Default parameters |
| [ALN-02](ALN-02/) | `rustar` | Paired-end deduplication compares mate 2 blocks alone, discarding pairs whose mate 1 splices differently and reducing `NH` by 1 | Default parameters |
| [ALN-09](ALN-09/) | `rustar` | Half-mapped read pairs still emit the unmapped mate record despite `--outSAMunmapped None` | Default parameters |
| [ALN-23](ALN-23/) | `rustar` | Clipping one mate to length 0 leaves the entire pair unmapped, whereas STAR maps the surviving mate | `--clip3pNbases` / `--clip5pNbases` |
| [ALN-53](ALN-53/) | Both | Unbounded stitching recursion stalls STAR for minutes per read, while `rustar` stops silently at internal caps and leaves the read unmapped | `--seedPerWindowNmax` with `--seedSearchLmax` |
| [FASTQ-03](FASTQ-03/) | `rustar` | Mismatched FASTQ sequence and quality lengths cause a panic, a delayed SAM error, or silent acceptance | Malformed FASTQ |
| [GTF-15](GTF-15/) | Both | Exon start coordinates outside chromosome bounds trigger out-of-bounds reads (`SIGSEGV`) in STAR and a panic in `rustar` | Malformed GTF |
| [GTF-01](GTF-01/) to [GTF-16](GTF-16/) | `rustar` | Sixteen GTF parsing divergences spanning field delimiters, attribute syntax, gene assignment, and invalid exon coordinates | Real-world GTF/GFF variants |
| [ALN-17](ALN-17/), [ALN-52](ALN-52/), [ALN-55](ALN-55/), [ALN-56](ALN-56/), [ALN-58](ALN-58/) | STAR | Crashes or out-of-bounds memory accesses: uninitialized window slot at capacity, seed array overflow, `SAindex` prefix across `N`, division by zero (`SIGFPE`), and two-pass mode with `--outSJtype None` | Non-default parameters |
| [SOLO-01](SOLO-01/) | STAR | When zero cells pass filtering, `Summary.csv` formats uninitialized memory | STARsolo, default cell filter |

## Tested Versions

| Component | Pinned Version | Upstream Source |
|---|---|---|
| STAR | `2.7.11b`, commit `b1edc1208d91a53bf40ebae8669f71d50b994851` | https://github.com/alexdobin/STAR (`cd source && make STAR`) |
| `rustar-aligner` | commit `32fbbc13f6355675dfe87bcced2df04c855ffdd4` | https://github.com/scverse/rustar-aligner (`cargo build --release`) |
| AFL++ | `5.04a`, commit `5f81f2ac530377d605d0cb0793fa43854766517a` | https://github.com/AFLplusplus/AFLplusplus |
| LibAFL (`libafl-fuzz`) | `0.16.1`, commit `8cff4abf9e17ecde46365043b1c6ff2395771fbf` | https://github.com/AFLplusplus/LibAFL |
| honggfuzz | commit `940b958dfeb6f9131fd846cae31fcc0fe996ae98` | https://github.com/google/honggfuzz |
| libFuzzer | LLVM `20.1.6` | Bundled with LLVM toolchain |
| SymQEMU | commit `6e37dd2c3bace02997f358a7fb5d2b23bf4a5b59` + 7 patches | https://github.com/eurecom-s3/symqemu |

All benchmarks ran on x86-64 Oracle Linux 9.6 with `gcc` 11.5.0, LLVM 20.1.6, and `rustc` 1.92.0. Individual witnesses finish in seconds on compact synthetic genomes, except [ALN-53](ALN-53/), where STAR runs for minutes.

## Verification Pipeline

- **Differential fuzzing.** Each candidate byte buffer decodes into reads, reference files, and CLI flags before running both binaries and comparing normalized outputs ([code/harness/README.md](code/harness/README.md)). Five input surfaces cover alignment (87 parameters), STARsolo (13 parameters), and raw FASTQ, FASTA, and GTF files. Main campaigns ran across 27 machines × 16 CPUs × 2 h using AFL++, black-box AFL++ (feedback disabled), LibAFL, libFuzzer, and honggfuzz, supplemented by a default-parameter run and a SymQEMU concolic run. Together they collected 1,150,748 raw difference signatures. Triage distilled those into 8,459 classes with one minimal input apiece.
- **Root-cause isolation.** Agents investigated 578 minimized inputs by inspecting both codebases, testing input/parameter perturbations, and writing patches that eliminate each discrepancy ([METHODS.md](METHODS.md)). Many bugs hid behind [ALN-01](ALN-01/). After first-round patches removed that masking, a second pass analyzed residual mismatches.
- **Replay validation.** Replaying all 8,459 class inputs on combined patched builds produced identical outputs in 7,856 classes ([REPORT.md](REPORT.md), section 4). Every witness was re-verified across four build pairs. All 97 individual patch files were also compiled standalone and tested across all 107 witnesses ([Distinct bugs](#distinct-bugs), [dedup/README.md](dedup/README.md)).

## Directory Layout

```
README.md            overview, reproduction commands, exemptions, and deduplication rules
ROOT_CAUSES.md       complete catalog of all 107 root causes grouped by subsystem
index.tsv            machine-readable root-cause table (one row per ID)
REPORT.md            funnel counts, patch matrix, fuzzer evaluation, formal baseline comparison, limits
METHODS.md           consolidated build and verification protocols for all 8 analysis batches
KNOWN_vs_FUZZ.tsv    cross-reference against the prior 119-witness formal verification baseline
TOOL_ISSUES.md       defects encountered in SymQEMU, SymCC, LibAFL, and honggfuzz plus workarounds
run_all.sh           executes all 107 witness scripts sequentially
<ID>/                self-contained witness directory (107 total):
  README.md          fault summary, trigger, observed mismatch, code citations, and experiments
  meta.json          structured metadata for the witness
  run.sh             executes STAR and rustar on local inputs, writing out/star/ and out/rustar/
  <inputs>           genome.fa, reads_1.fq, annotation.gtf, whitelists, ...
  observed/          run.log and reference outputs across unpatched and patched binary pairs
  fix.diff           prototype rustar patch (82 IDs); fix_star.diff: STAR patch (15 IDs)
  case.bin           raw fuzz input from which witness files were decoded
  evidence/          experimental logs, scripts, and trace summaries cited in <ID>/README.md
patches/             merged patch bundles (ALL-rustar.diff, ALL-rustar2.diff, ALL-STAR2.diff)
dedup/               standalone 97 x 107 patch-by-witness attribution matrix
results/             campaign archives: fuzzer stats, class tables, minimal inputs, patch matrices
code/                C++ fuzz harness, Python triage tools, bash runners, SymQEMU hybrid loop
```

Directory prefixes group findings by subsystem: **ALN** for read alignment (`01` is `Y4-1`, followed by default-parameter cases, then parameter-specific cases), **SOLO** for STARsolo, and **GTF**, **FASTQ**, and **FASTA** for raw file parsers. Identifiers such as `H1`, `F*`, `R*`, `X*`, and `Y*` denote "known" witnesses from the prior 119-witness formal verification baseline.

Named binaries referenced across witness logs correspond to:

| Binary Name | Build Definition |
|---|---|
| `STAR_ref`, `rustar_ref` | Unmodified reference builds |
| `rustar_ALLRS` | `rustar` patched with the 43 first-pass fixes ([patches/ALL-rustar.diff](patches/ALL-rustar.diff)) |
| `rustar_ALL2` | `rustar` patched with all 67 `rustar` fixes ([patches/ALL-rustar2.diff](patches/ALL-rustar2.diff)) |
| `STAR_fix2` | STAR patched with all 13 STAR fixes ([patches/ALL-STAR2.diff](patches/ALL-STAR2.diff)) |

## Running Witnesses and Reproducing Campaigns

```bash
export STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner
./ALN-04/run.sh                               # run a single witness
./run_all.sh                                  # run all 107 witnesses; logs to run_all.log
diff <(./ALN-04/run.sh) ALN-04/observed/run.log   # compare against recorded output
```

Running any `run.sh` prints both exit codes followed by the differing output lines. Against `observed/run.log`, only OS process IDs in crash diagnostics and [SOLO-01](SOLO-01/)'s uninitialized memory values in STAR's `Summary.csv` vary. When all 107 witnesses were re-run from a clean checkout on a separate machine, the remaining 106 matched verbatim.

To test an individual patch, build the patched binary and re-run its witness:

```bash
code/scripts/fetch_sources.sh                 # fetch STAR, rustar, and fuzzers at pinned commits into ./work
STEPS="star_ref rustar_ref" code/scripts/build.sh
NAME=a04 PATCHES=ALN-04/fix.diff code/scripts/patch_build.sh                    # -> work/bin/rustar_a04
STAR=work/bin/STAR_ref RUSTAR=work/bin/rustar_a04 ./ALN-04/run.sh
NAME=a23 PATCHES="ALL-rustar ALN-23/fix.diff" code/scripts/patch_build.sh       # masked fixes stack atop ALL-rustar
NAME=a56 STAR_PATCHES=ALN-56/fix_star.diff code/scripts/patch_build.sh          # STAR fix -> work/bin/STAR_a56
```

Rebuilding the full fuzzing campaigns requires x86-64 Linux, `gcc`/`g++` 11+, `clang`/LLVM 20 with `libomp`, `rustc` 1.92.0, a `rustup` `stable` toolchain (used only for LibAFL), `cmake`, `python3`, `git`, and `curl`:

```bash
code/scripts/build.sh                         # fuzzers, plain/instrumented targets, harness, worlds, seeds
code/scripts/campaigns.sh main1               # prints all 27 main-campaign jobs (16 CPUs x 2 h each)
ENGINE=hfuzz SURFACE=align TAG=main1 DUR=7200 NCPU=16 code/scripts/campaign.sh   # run one job
TAG=main1 code/scripts/triage.sh              # aggregate, confirm on reference binaries, minimize, group
python3 code/tools/engines.py work/runs/main1 # generate fuzzer comparison table
code/concolic/build.sh                        # build patched SymQEMU; then: code/scripts/campaigns.sh concolic1
```

In production, all jobs in a campaign executed concurrently across separate cluster nodes. Because mutation fuzzing is stochastic, fresh runs discover a comparable rather than identical set of inputs; archived outputs from our runs live under `results/`. Replaying the full 8,459-class patch matrix ([REPORT.md](REPORT.md), section 4) takes roughly one hour on 16 cores:

```bash
NAME=ALL2 PATCHES=ALL-rustar2 code/scripts/patch_build.sh; NAME=fix2 STAR_PATCHES=ALL-STAR2 code/scripts/patch_build.sh
mkdir -p work/runs/main1 && cp results/main_campaign/minimal_inputs.tgz work/runs/main1/min_cases.tgz
gunzip -c results/main_campaign/classes.tsv.gz > work/runs/main1/classes.tsv
TAG=main1 STEP=patch PATCH_BINS="ALL2 ALL2@fix2" code/scripts/triage.sh       # X@Y compares rustar_X vs STAR_Y
python3 code/tools/matrix_summary.py work/runs/main1/patch_matrix.tsv
PATCHES=ALL-rustar2 code/scripts/patch_test.sh                                 # run rustar unit tests before/after patching
```

## Exemptions and Normalization

Consistent with the prior 119-witness formal verification baseline, intentional behavioral changes documented in sections 1–3 of `rustar`'s [`DIVERGENCE.md`](https://github.com/scverse/rustar-aligner/blob/32fbbc13f6355675dfe87bcced2df04c855ffdd4/DIVERGENCE.md) are exempt. None of the 107 root causes falls under those exemptions: [ALN-05](ALN-05/) directly contradicts §1.1, [FASTA-06](FASTA-06/) contradicts §3, and [SOLO-13](SOLO-13/) excludes `MultiGeneUMI_All` (the case covered by §1.2). Four root causes—[ALN-02](ALN-02/), [ALN-03](ALN-03/), [ALN-04](ALN-04/), and [SOLO-12](SOLO-12/)—pinpoint the mechanisms behind unattributed discrepancies listed in `DIVERGENCE.md` §5 and are counted, matching the prior baseline convention.

Comparators strip non-semantic noise automatically: runtime logs, wall-clock timestamps, and throughput lines; `@PG` and `@CO` SAM headers; `-nan%` mismatch rates in `Log.final.out` and mate-record ordering outside their dedicated witnesses ([ALN-06](ALN-06/) = `Y10-2`, plus `Y10-5`); partial outputs and exact nonzero exit codes whenever both tools reject an input (STAR exits with 102–104, `rustar` with 1–2); and missing versus zero-byte files (when zero splice junctions exist, `rustar` omits `SJ.out.tab` whereas STAR writes an empty file).

Fault attribution in `side_at_fault` ([index.tsv](index.tsv)) identifies 26 root causes where STAR carries the defect, 3 where both implementations fail, 12 involving strictness or design trade-offs, and 1 ([SOLO-16](SOLO-16/)) where neither value is wrong because the final decimal digit of an EM share depends on `std::unordered_map` bucket iteration order.

## Distinct bugs

**107 root causes collapse into ≤ 83 distinct bugs.** Following the prior 119-witness formal verification baseline, whenever one patch resolves multiple witnesses, those witnesses merge into a single bug, while unpatched root causes count as one bug each. That rule yields a conservative upper bound.

- All 97 individual diffs (82 `rustar`, 15 STAR) were compiled standalone and evaluated across all 107 witnesses ([dedup/README.md](dedup/README.md)).
- Shared patches merge six witness sets: all 16 GTF root causes ([GTF-01](GTF-01/)–[GTF-16](GTF-16/)) into 1 via a unified GTF parser port; [FASTA-01](FASTA-01/)–[FASTA-04](FASTA-04/) into 1; [FASTQ-02](FASTQ-02/), [FASTQ-03](FASTQ-03/), and [FASTQ-09](FASTQ-09/) into 1; [SOLO-09](SOLO-09/), [SOLO-11](SOLO-11/), and [SOLO-16](SOLO-16/) into 1; [ALN-04](ALN-04/) with [ALN-06](ALN-06/); and [ALN-12](ALN-12/) with [ALN-13](ALN-13/). Subtracting those 24 merges leaves `107 - 24 = 83`.
- Two factors make 83 an upper bound: 12 unpatched root causes count individually even if underlying mechanisms overlap, whereas certain shared-fix merges bundle independent defects that happen to co-occur in one input ([ALN-12](ALN-12/) with [ALN-13](ALN-13/), or the three FASTQ witnesses) or vanish under a broad subsystem rewrite (the GTF parser). Counting distinct code mechanisms instead gives 107.
- Relative to the prior 119-witness formal verification baseline, 40 of the ≤ 83 bugs contain exclusively new root causes, 4 merge new and baseline root causes under a shared diff, and 39 consist solely of baseline root causes.
- Zero standalone patches break previously passing witnesses. Seventy-six of the 97 fixes resolve their own witness solo, while the remaining 21 co-occur with secondary bugs documented in [dedup/README.md](dedup/README.md).

## Caveats

- **Synthetic scale.** Five reference worlds span a few kilobases to tens of kilobases, with reads up to 320 bases, at most 12 reads per case, and single-threaded execution. Large-cohort statistics, multi-threaded output ordering, and multi-gigabase index effects lie outside scope.
- **Prototype patches.** Root-cause diagnoses and diffs were produced by agents via code inspection, controlled input variants, and patch replay without review by `rustar` maintainers; 10 of `rustar`'s 813 unit tests fail under `ALL-rustar2.diff` because they assert pre-patch behavior.
- **Baseline overlap.** Out of the 119 prior baseline witnesses, fuzzing rediscovered 52 and partially confirmed 2; 49 cannot be expressed by the harness grammar, and 16 are expressible yet went unhit ([KNOWN_vs_FUZZ.tsv](KNOWN_vs_FUZZ.tsv)).
- **Single fuzzing pass.** Campaigns targeted unmodified `rustar` and were not re-run after patching [ALN-01](ALN-01/).
- **Constructed stress witness.** Witness [SOLO-16](SOLO-16/) originated from a randomized stress generator during Batch 8 verification rather than a fuzzer queue file.
