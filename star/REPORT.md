# Differential Fuzzing of STAR 2.7.11b and rustar-aligner 32fbbc1: Technical Report

Using five open-source mutation fuzzers alongside a binary-level concolic engine, we tested STAR `2.7.11b` against `rustar-aligner` `32fbbc1` to isolate behavioral divergences, benchmark fuzzer effectiveness, and compare end-to-end fuzzing against the prior 119-witness formal verification baseline. Harness architecture and reproduction commands appear in [`README.md`](README.md), while cluster verification protocols appear in [`METHODS.md`](METHODS.md).

## 1. Summary

- **107 root causes isolated, 54 absent from the prior 119-witness formal verification baseline.** Every entry ships a standalone witness directory (e.g., [`ALN-04/`](ALN-04/)), exact source locations in both codebases, and controlled perturbation checks; 82 carry a `rustar` patch, 13 carry a STAR-only patch (15 STAR patches total including two dual-patched IDs), and 12 remain unpatched. Under the prior baseline's one-fix-one-bug rule, these collapse into at most 83 distinct bugs ([`README.md#distinct-bugs`](README.md#distinct-bugs); full catalog in [`ROOT_CAUSES.md`](ROOT_CAUSES.md)).
- **One baseline defect (`Y4-1`, [ALN-01](ALN-01/)) dominates raw divergence volume.** Because `rustar` fails to cap `winBinNbits` at the index's `genomeChrBinNbits`, patching this single bug resolves 6,120 of 6,871 difference groups. Every index built with `--genomeChrBinNbits` below 16—recommended by the STAR manual for assemblies with numerous contigs—is affected. Worse yet, [ALN-01](ALN-01/) masked dozens of downstream defects: a second analysis round after fixing it uncovered 29 additional root causes.
- **Applying all patches makes 7,856 of 8,459 classes (93%) byte-identical.** Another 524 classes differ solely on two known unpatched behaviors (`Y10-2` and `Y10-5`), leaving 79 classes without patch-level confirmation (section 4).
- **Fuzzing engines diverge sharply and complement one another.** Out of 655 `align` groups, 353 surfaced in a single fuzzer only. Across that surface, `honggfuzz` led with 539 groups whereas coverage-guided AFL++ found the fewest (145)—fewer even than black-box AFL++ running with coverage feedback disabled (210). On the three raw-file surfaces, the SymQEMU concolic hybrid matched AFL++ signature counts and uncovered one unique STAR `SIGSEGV`.
- **Fuzzing and formal model checking overlap by less than half.** Out of the 119 baseline witnesses, 49 fall outside harness scope, 52 were rediscovered, 2 were partially confirmed, and 16 expressible triggers went unhit. Conversely, none of the 54 new root causes appeared in the 119-witness baseline.

## 2. Setup

| Aspect | Configuration |
|---|---|
| Target binaries | Production executables of STAR `2.7.11b` (stock Makefile, `g++`) and `rustar-aligner` `32fbbc1` (`cargo build --release`) |
| Harness flow | Decodes one fuzz buffer into a complete test case, runs both binaries, normalizes outputs, and distills mismatches into a signature |
| Surfaces | `align` (structured: genome world, read layout, 7 parameter slots, up to 12 reads), `solo` (STARsolo), `fastq`, `fasta`, `gtf` (raw file bytes) |
| Parameter space | 87 alignment parameters and 13 STARsolo parameters |
| Engines | AFL++ `5.04a`; black-box AFL++ (feedback disabled); LibAFL `0.16.1` (`libafl-fuzz`); libFuzzer (LLVM 20); honggfuzz; SymQEMU + AFL++ hybrid |
| Coverage feedback | Combined child edge bitmaps (STAR: 59,431 edges; `rustar`: 180,142 edges) plus one virtual edge per difference signature |
| Compute budget | Main campaign: 27 nodes × 16 CPUs × 2 h (0.8M–1.7M cases per node, ~90 ms per dual execution) |
| Confirmation | Every stored candidate replays on uninstrumented reference builds prior to minimization |

Supporting runs comprised a default-parameter campaign (5 nodes × 1 h), a concolic campaign (3 raw-file surfaces × 50 min), and an unreported harness-debugging pilot. Exact launch invocations live in [`code/scripts/campaigns.sh`](code/scripts/campaigns.sh).

## 3. Counts

Main campaign reduction stages:

| Triage Stage | Count | Definition |
|---|---|---|
| Raw signatures | 1,150,748 | Distinct mismatch signatures emitted across all fuzzer queues prior to deduplication |
| Cells | 463,956 | Aggregated by `(surface, layout, difference atoms, modified parameters, input features)` |
| Reference replays | 10,097 replays (242 unconfirmed) | Remaining 453,617 cells inherit confirmation from minimized parameter subsets |
| Groups | 6,871 | Unique `surface / layout [minimal parameter subset] + difference atoms` |
| Classes | 8,459 | Groups subdivided by structural features of each minimized reproducer |
| Root causes | 107 | Established via agent investigation of 578 reproducers (376 in Round 1, 202 in Round 2; section 5) |

Across surfaces, the 6,871 groups partition into `solo` (6,115), `align` (655), `gtf` (57), `fastq` (26), and `fasta` (18). Exactly 158 groups trigger under default CLI flags (`gtf` 57, `align` 33, `fastq` 26, `solo` 24, `fasta` 18). Excluding world `w3`'s `Y4-1` index, the dedicated default-parameter campaign produced 33 groups across 1,265 classes.

## 4. Patch matrix: how much the root causes explain

Minimized inputs from all 8,459 classes were replayed across incremental patch bundles (`code/tools/patch_matrix.py`; archived in `results/main_campaign/patch_matrix_first_patches.tsv.gz` and `patch_matrix_all_patches.tsv.gz`). A class counts as *resolved* once its original difference atoms disappear, and *identical* when every compared output matches verbatim.

| Build Pair | Included Patches | Classes Resolved | Groups Fully Resolved | Classes Identical |
|---|---|---|---|---|
| Reference | None | 0 | 0 | 0 |
| `rustar_O1` | `Y4-1` ([ALN-01](ALN-01/)) alone | 7,278 | 6,120 | 6,424 |
| `rustar_ALL11` | 11 early `rustar` patches | 7,530 | 6,222 | 6,864 |
| `rustar_ALLRS` | All 43 Round 1 `rustar` patches | 8,211 | 6,715 | 7,312 |
| `rustar_ALLRS` vs `STAR_fix` | Round 1 `rustar` + 7 Round 1 STAR patches | 8,236 | 6,733 | 7,365 |
| `rustar_ALL2` | All 67 `rustar` patches across both rounds | 8,332 | 6,812 | 7,777 |
| `rustar_ALL2` vs `STAR_fix2` | All 67 `rustar` + all 13 STAR patches | 8,376 | 6,838 | 7,852 |
| Campaign total | — | 8,459 | 6,871 | 8,459 |

Four classes match unpatched STAR under `rustar_ALL2` yet diverge slightly on an `AS` tag or log counter against `STAR_fix2` because STAR fix [ALN-55](ALN-55/) eliminates an out-of-bounds seed search that `rustar` fix [ALN-54](ALN-54/) faithfully emulated. Including those four, **7,856 classes (93%)** and 6,551 of 6,871 groups reach complete parity: `solo` 7,144 / 7,145, `align` 628 / 1,213, `gtf` 53 / 57, `fasta` 17 / 18, and `fastq` 14 / 26.

Residual discrepancies across the remaining 603 classes (`results/main_campaign/classes_still_different.tsv`) break down cleanly:

| Classes | Remaining Mismatch | Attribution Status |
|---|---|---|
| 524 | Isolated `-nan%` in `Log.final.out` (`Y10-2`) or swapped mate-record order (`Y10-5`) | Known unpatched behaviors matched by atom signature |
| 47 | `align` differences in `NH`, `AS`, `TLEN`, log counters, or single-side mapping | Active flags map to unpatched or partially patched causes: [ALN-08](ALN-08/) (`R1`), repeated tags in [ALN-30](ALN-30/), [ALN-41](ALN-41/), [ALN-43](ALN-43/), and [ALN-53](ALN-53/) |
| 18 | STAR crash or execution timeout | 13 timeouts stem from unbounded recursion in [ALN-53](ALN-53/); 4 GTF segfaults match [GTF-15](GTF-15/); 1 remains unexamined |
| 13 | Exit-code or `SEQ`/`QUAL` divergence (`fastq` 11, `fasta` 1, `solo` 1) | Matched by atom signature to unpatched causes [FASTA-05](FASTA-05/), [FASTQ-04](FASTQ-04/)–[FASTQ-07](FASTQ-07/), and [SOLO-07](SOLO-07/) |
| 1 | Non-reproducible on clean reference binaries | Unconfirmed |

Patch replay thus confirms 7,856 classes directly, parameter and atom matching accounts for 602 unpatched classes (78 beyond `Y10-2`/`Y10-5`), and 1 class failed confirmation. After Round 1 (`43 + 7` patches), 1,094 classes still differed—652 lacking any assigned cause. Selecting 202 representative Round 2 inputs by parameter signature (`solo` 83, `align` 119) yielded 29 root causes, 16 of them new.

## 5. Root causes

Every root cause in [`ROOT_CAUSES.md`](ROOT_CAUSES.md) ([`index.tsv`](index.tsv)) pairs a minimal witness in `<ID>/` with code-level diagnosis and perturbation experiments.

| Origin | `rustar` Bug or Missing Feature | STAR Defect | Both Faulty | Design / Strictness | Neither | Total |
|---|---|---|---|---|---|---|
| Known (in 119-witness baseline) | 38 | 9 | 0 | 6 | 0 | 53 |
| New in fuzzing study | 27 | 17 | 3 | 6 | 1 | 54 |

Grouped by subsystem, counts span parameter-dependent alignment (51 total, 23 new), GTF indexing (16 total, 10 new), STARsolo (15 total, 7 new), FASTQ parsing (10 total, 7 new), default-parameter alignment (8 total, 5 new), FASTA indexing (6 total, 2 new), and `Y4-1` (1). Round 1 contributed 78 root causes (38 new); Round 2 added 29 (16 new).

### High-Impact Findings for `rustar`

Default-parameter `rustar` bugs (new unless labeled known):

| ID | Behavioral Divergence | `rustar` Code Location |
|---|---|---|
| [ALN-04](ALN-04/) | Saturated anchor-seed window: STAR drops the read unconditionally, whereas `rustar` drops it only when the next seed is also an anchor, mapping extra reads | `src/align/stitch.rs`, capacity branch of `cluster_seeds` |
| [ALN-05](ALN-05/) | Equal-start seeds are re-sorted by length prior to stitching recursion, permuting primary and `HI` assignments on tied alignments in violation of `DIVERGENCE.md` §1.1 | `src/align/stitch.rs` L3278 |
| [ALN-09](ALN-09/) | Half-mapped pairs still write the unmapped mate's SAM record under `--outSAMunmapped None` | `src/io/sam.rs` |
| [ALN-10](ALN-10/) | Extending both read ends twice collapses two distinct soft-clipped alignments at the same locus into one (`NH:i:1` vs `2`) | `src/align/stitch.rs` |
| [ALN-02](ALN-02/) | Paired-end deduplication inspects mate 2 exons only, discarding valid pairs with distinct mate 1 splice junctions and lowering `NH` by 1 | `src/align/read_align.rs` L1150–1215 |
| [ALN-03](ALN-03/) | `nM` tag: STAR emits stale stitching mismatch counts while `rustar` recounts over final blocks (1–2 apart), altering `--outFilterMismatchNoverLmax` filtering | `src/align/stitch.rs` L2203 |
| [ALN-07](ALN-07/) (`X1-6`, known) | Splice-site position scanning scores ambiguous `N` bases differently from STAR | `src/align/score.rs` |
| [ALN-08](ALN-08/) (`R1`, known) | Single-mate alignments of paired reads route through a separate fallback path instead of STAR's shared multimapper pool | `src/align/read_align.rs` |

Broadest Round 2 findings (unmasked once `Y4-1` is patched):

| ID | Behavioral Divergence | Triggering Flags |
|---|---|---|
| [ALN-23](ALN-23/) | Clipping one mate to zero length leaves the entire pair unmapped in `rustar`, whereas STAR aligns or chimerically maps the remaining mate | `--clip3pNbases` / `--clip5pNbases` |
| [ALN-35](ALN-35/) | Half-mapped pairs bypass STAR's `writeSAM` rules: `--outSAMmultNmax` is ignored, mate-2-only pairs invert record order, and `KeepPairs` acts like `Within` | `--outSAMmultNmax`, `--outSAMunmapped` |
| [ALN-14](ALN-14/) (`F2`, known) | Minimum and maximum intron length filters reject annotated `sjdb` junctions that STAR exempts | `--alignIntronMin` / `--alignIntronMax` |
| [ALN-59](ALN-59/) | Identical alignments discovered in adjacent narrow windows are deduplicated by `rustar` yet retained per window by STAR (`NH:i:3`, `MAPQ` 1) | `--winBinNbits`, `--alignMatesGapMax` |
| [SOLO-09](SOLO-09/), [SOLO-10](SOLO-10/), [SOLO-11](SOLO-11/) (`Y13-1`–`Y13-3`, known) | `UniqueAndMult-*` matrices diverge on multi-gene UMI gene intersection versus union, zero-valued entries, and EM initialization/convergence thresholds | `--soloMultiMappers` |
| [SOLO-14](SOLO-14/) (`Y13-5`, known; Velocyto impact new) | Reads discarded by `MultiGeneUMI` keep raw UMIs in `rustar` instead of STAR's undefined marker, altering downstream Velocyto molecule counts | `--soloFeatures Velocyto` with `--soloUMIfiltering` |
| [ALN-53](ALN-53/) | Unbounded stitching recursion stalls STAR for tens of minutes, whereas `rustar` caps windows at 200 seeds and halts silently after 10M steps | `--seedPerWindowNmax` with `--seedSearchLmax` |
| [ALN-18](ALN-18/) (`Y7-6`, known), [ALN-19](ALN-19/) | `Chimeric.out.junction` computes soft clips from clipped rather than pre-clip length and swaps read name with read number | `--chimSegmentMin` |

Crashes, panics, and memory-safety bugs:

| ID | Program | Failure Mechanism |
|---|---|---|
| [FASTQ-03](FASTQ-03/) | `rustar` | Unequal FASTQ sequence and quality lengths trigger a panic at `src/io/fastq.rs:472`, a late SAM error, or silent output |
| [GTF-15](GTF-15/) | Both | Exon start coordinate beyond chromosome end causes out-of-bounds reads (`SIGSEGV`) in STAR and a panic at `src/junction/sjdb_insert.rs:234` in `rustar` |
| [ALN-57](ALN-57/) (`X1-2`, known) | `rustar` | Two-pass novel junction closer than `sjdbOverhang` to genome coordinate 0 aborts with `"donor underflows"` (requires no GTF) |
| [ALN-17](ALN-17/) | STAR | Hitting `--alignWindowsPerReadNmax` leaves slot `N-1` uninitialized, causing `SIGSEGV` or a `"BUG"` abort |
| [ALN-56](ALN-56/) | STAR | Effective `seedSearchStartLmax` of 0 triggers integer division by zero (`SIGFPE`) |
| [FASTA-05](FASTA-05/) | STAR | Reference FASTA lacking `A`/`C`/`G`/`T` bases aborts via `std::bad_alloc` |
| [FASTA-06](FASTA-06/) | STAR | `SAindex` generation on short references aborts with `"BUG: next index is smaller than previous"` |
| [SOLO-01](SOLO-01/) | STAR | Detecting zero cells prints uninitialized stack/heap counters into `Summary.csv` (varying across runs) |
| [ALN-58](ALN-58/) | STAR | Two-pass mode combined with `--outSJtype None` dereferences unallocated `chunkOutSJ` after pass 1 (`SIGSEGV`) |
| [ALN-52](ALN-52/) | STAR | Exceeding `--seedPerReadNmax` writes past `PC[]` bounds before checking capacity, crashing instead of exiting cleanly |
| [ALN-55](ALN-55/) | STAR | Extra backward `--seedSearchLmax` lookup hashes `SAindex` prefixes over `N` or mate spacers, reading out of bounds (`SIGSEGV`) |
| [ALN-27](ALN-27/) | STAR | Reads deferred by `--outFilterType BySJout` apply `--outQSconversionAdd` quality shifts twice |

Across GTF indexing ([GTF-01](GTF-01/) through [GTF-16](GTF-16/)), `rustar`'s parser diverged systematically from STAR on column delimiters, attribute quoting, exon-vs-transcript gene ownership, and out-of-range exons. Porting STAR's GTF semantics in a 677-line rewrite rendered all 52 non-crashing GTF reproducers byte-identical across every generated index table.

### Patch Bundles and Regression Checks

- [`patches/ALL-rustar2.diff`](patches/ALL-rustar2.diff) merges all 67 `rustar` patches across 22 files (`+2,131` / `-527` lines against `32fbbc1`). Four diffs ([ALN-17](ALN-17/), [SOLO-02](SOLO-02/), [SOLO-16](SOLO-16/), [ALN-37](ALN-37/)) emulate STAR quirks solely for attribution rather than upstream adoption.
- [`patches/ALL-STAR2.diff`](patches/ALL-STAR2.diff) merges all 13 STAR bug fixes across 14 files (`+54` / `-31` lines).
- [`patches/ALL-rustar.diff`](patches/ALL-rustar.diff) holds the 43 Round 1 `rustar` fixes; individual diffs reside at `<ID>/fix.diff` and `<ID>/fix_star.diff`.
- Round 2 caught and repaired subtle defects in Round 1 prototypes: [ALN-49](ALN-49/) had dropped annotated splice motifs on `sjdb` junctions, [ALN-08](ALN-08/) and [ALN-38](ALN-38/)/[ALN-39](ALN-39/) were incomplete, and [SOLO-03](SOLO-03/) addressed half of `Y13-6` (completed by [SOLO-15](SOLO-15/)). Where two Round 2 agents independently patched four overlapping causes, cross-testing on synthetic edge cases selected the implementation matching STAR.
- Running `rustar`'s 813 internal tests (`cargo test --release`; `code/scripts/patch_test.sh`) gives 0 unit failures unpatched, 9 under `ALL-rustar.diff`, and 10 under `ALL-rustar2.diff`: proper-pair flag (1), FASTA error handling (2), half-mapped records (3), `NH` count (1), `sjdb` underflow (1), SAM attribute presets (1), and `TLEN` mode 2 (1). Direct inspection of four failing assertions confirmed they encode pre-patch behavior; `rustar`'s single doctest fails both with and without patches.

## 6. Comparison of the fuzzers

Each engine ran for 2 hours on 16-CPU nodes (two nodes on `align`, one node per remaining surface). Counts below reflect confirmed, minimized difference groups (`results/main_campaign/fuzzer_comparison.txt`).

| Surface | Union | AFL++ | AFL++ (No Feedback) | LibAFL | libFuzzer | honggfuzz |
|---|---|---|---|---|---|---|
| `align` | 655 | 145 | 210 | 252 | 294 | 539 |
| `solo` | 6,115 | 73 | 212 | 500 | 1,634 | 5,792 |
| `gtf` | 57 | 49 | 44 | not run | 48 | 45 |
| `fastq` | 26 | 16 | 17 | not run | 17 | 25 |
| `fasta` | 18 | 18 | 18 | not run | 18 | 18 |

Single-engine exclusive groups on `align` totaled 261 for honggfuzz, 57 for libFuzzer, 17 for LibAFL, 16 for black-box AFL++, and 2 for coverage-guided AFL++. Partitioned by engine overlap (`1 / 2 / 3 / 4 / 5` fuzzers), the 655 `align` groups split into `353 / 99 / 43 / 40 / 120`.

Key takeaways:
1. **`honggfuzz` dominated structured surfaces.** Its massive `solo` lead mostly reflects [ALN-01](ALN-01/) (`Y4-1`) projected across distinct flag combinations and `Solo.out` matrices, measuring parameter-space exploration rather than unique bug count.
2. **Edge coverage feedback slowed group discovery.** Coverage-guided AFL++ explored ~9× more edges than black-box AFL++ yet found fewer groups (`align` 145 vs 210; `solo` 73 vs 212). Because divergences here stem primarily from flag combinations and read edits rather than deep control-flow branches, maintaining and mutating a bloated coverage queue diluted throughput (note: 1–2 nodes per engine without repeated trials preclude formal significance testing).
3. **Multi-engine ensembles outperform scaling a single fuzzer.** Over half of `align` groups (`353 / 655`) came from one engine alone.
4. **Signature normalization outweighs mutator tuning.** Before error strings were templated, `honggfuzz` and `libFuzzer` generated 114,000 spurious GTF signatures by mutating input text echoed verbatim inside error messages.
5. **Small raw-file grammars saturate rapidly.** Every engine hit all 18 `fasta` groups within minutes.

On raw-file surfaces, the SymQEMU `6e37dd2` + AFL++ hybrid ran 50 minutes per surface ([`code/concolic/README.md`](code/concolic/README.md)):

| Metric | `fastq` | `fasta` | `gtf` |
|---|---|---|---|
| Candidate files synthesized by SymQEMU | 48,987 | 10,874 | 13,536 |
| Retained by AFL++ for novel coverage | 1,000 | 507 | 629 |
| Confirmed difference signatures | 16 | 18 | 46 |

- Signature totals matched standalone AFL++ over the same 50-minute window while adding one unique GTF signature (a mid-parse STAR `SIGSEGV`) absent from all pure-fuzzer runs.
- Engineering overhead was substantial: upstream SymQEMU required 7 source patches (4 repairing TCG translation bugs) and executed ~0.5 runs/s per worker (2.4–77 s under emulation vs 15–95 ms natively, exceeding 300 s on `rustar` GTF parsing).
- Concolic execution was restricted to raw-file surfaces because `align` and `solo` decode structured byte records into intermediate files inside the harness, breaking direct byte-to-branch mapping.
- Compile-time SymCC proved unusable: `libstdc++` iostreams concretized every input byte in STAR, and `rustc` cannot load SymCC's LLVM pass.

## 7. Comparison with the model-checker results

In the prior 119-witness formal verification baseline, 103 witnesses originated from bounded model checkers (CBMC, Kani, and ESBMC applied to isolated function harnesses) and 16 came from differential testing.

| Fate of the 119 Prior Baseline Witnesses | Count |
|---|---|
| Outside fuzz harness input surfaces or flags | 49 |
| Rediscovered by fuzzing | 52 (43 in Round 1, 9 in Round 2; includes `F12` and `Y13-5`, initially thought unreachable) |
| Partially confirmed (mechanism observed in constructed variants or alternate triggers) | 2 (`Y5-6`, `Y14-1`) |
| Expressible by the harness yet unreached | 16 |

Rediscovery required verifying that a fuzzer reproducer triggered the exact code mechanism of the baseline witness rather than a superficial output symptom; per-witness outcomes appear in [`KNOWN_vs_FUZZ.tsv`](KNOWN_vs_FUZZ.tsv).

| Original Discovery Method | Baseline Total | Outside Scope | Rediscovered | Partial | Unreached |
|---|---|---|---|---|---|
| Bounded model checking | 103 | 49 | 38 | 2 | 14 |
| Differential testing | 16 | 0 | 14 | 0 | 2 |

Sixty-seven baseline witnesses eluded fuzzing for two distinct reasons:
- **Unmodeled harness surfaces (49).** Missing generators/comparators span WASP/VCF filtering (9), unmutated flags or auxiliary files (7), transcriptome BAM output (6), non-`CB_UMI_Simple` solo layouts (5), wiggle signal tracks (5), coordinate/unsorted BAM writers (4), haploid/diploid genome transformation (4), BAM duplicate marking (3), and miscellaneous modes (6).
- **Narrow mutation targets (16).** Witnesses `X1-3`, `F8`, `Y1-1`, `Y3-7`, `Y5-1`, `Y6-3`, `Y6-4`, `Y7-5`, `Y9-1`, `Y12-4`, `Y12-8`, `Y12-9`, `Y12-12`, `Y12-13`, `Y13-7`, and `Y15-4` require conjunctions rarely hit by random mutation—for instance, `Y6-3` demands ≥11 UMIs in one cell paired with a threshold fractional part `< 0.5`, `Y12-4` requires UTF-8 `U+00A0` inside a FASTA header, `Y12-9` needs capitalized `Exon`, and `Y12-13` requires `CRLF` line endings. Replaying the original `F8` and `Y1-1` witnesses confirms both bugs remain active even under `ALL-rustar2.diff`. Exhaustive solver enumeration hits narrow arithmetic/lexical guards effortlessly where random mutation misses.

Masking also delayed rediscovery: during Round 1, candidates resembling `Y1-1`, `Y7-5`, and `Y7-6` all collapsed into `Y4-1` ([ALN-01](ALN-01/)). Only after patching `Y4-1` did Round 2 uncover `Y7-6`, `F2`, `F9`, `Y5-3`, `Y9-4`, and `Y13-1` through `Y13-5`. Iterative fix-and-reanalyze passes are essential whenever a dominant bug floods differential output.

Conversely, end-to-end fuzzing uncovered **54 new root causes** missed by formal harnesses:
- **Cross-function state interactions.** Bugs such as [ALN-04](ALN-04/), [ALN-05](ALN-05/), [ALN-10](ALN-10/), [ALN-02](ALN-02/), [ALN-35](ALN-35/), and [ALN-59](ALN-59/) emerge across seed clustering, stitching, mate deduplication, and SAM serialization—invisible to single-function harnesses.
- **Unmodeled subsystems.** Seventeen new GTF and FASTQ parser discrepancies, STARsolo `SJ` matrices, `Summary.csv` formatting, `Chimeric.out.junction` writers, and cross-flag CLI validation had no formal models.
- **STAR undefined behavior and memory errors.** Hand-transcribing STAR C++ routines into clean C verification models inadvertently "repairs" out-of-bounds reads, uninitialized slots, and null dereferences (17 new STAR defects, 9 causing crashes).
- **Empirical severity measurement.** Formal verification recorded `Y4-1` as one bounded counterexample among 119; fuzzing demonstrated that `Y4-1` corrupts 6,120 of 6,871 difference groups.

| Dimension | Bounded Model Checking (119-Witness Baseline) | End-to-End Differential Fuzzing (This Study) |
|---|---|---|
| Verification target | Isolated single-function models (hand-written C translations on the STAR side) | Unmodified production executables run end to end |
| Preconditions | Hand-specified input bounds and structural invariants | None beyond generator grammar |
| Proves equivalence? | Yes, within bounded sizes (34 bounded equivalence proofs) | Never |
| False positives | Possible whenever hand-written models drift from production code | Zero (every candidate replays on reference binaries) |
| Diagnostic granularity | Pinpoints exact function and branch condition immediately | Emits raw input/output diffs requiring separate root-cause attribution (`1,150,748` signatures → `107` causes) |
| Coverage boundary | Functions selected for manual modeling | Surfaces and flag tables wired into the harness |
| Primary engineering cost | Authoring per-function models and harnesses | Post-campaign root-cause attribution |

Both approaches reinforce each other: differential fuzzing maps real-world failure modes and blast radius across full pipelines, whereas formal proofs establish exact agreement preconditions per routine—exemplified by the prior Rocq proof for `extendAlign`, whose exact boundary violation `H1` was independently rediscovered here as [ALN-12](ALN-12/).

## 8. How attribution was done

1. **Automated triage and minimization.** Raw signatures collapsed through `cell → group → class`, keeping one minimized input per class and propagating confirmation across parameter subsets.
2. **Round 1 agent investigations.** Six agents partitioned 376 minimized reproducers, inspecting STAR and `rustar` source trees, running controlled input perturbations, and authoring prototype patches ([`METHODS.md`](METHODS.md)).
3. **Round 1 patch matrix.** Replaying all 8,459 class reproducers across patched binaries scaled attribution from 376 inspected inputs to the entire campaign while cross-checking agent diagnoses.
4. **Round 2 residual investigations.** Three agents examined 202 inputs (`solo` 83, `align` 119) sampled from classes still diverging after Round 1, testing against unpatched `rustar` first to separate newly unmasked bugs from Round 1 patch regressions.
5. **Final patch matrix.** Re-running all 8,459 classes under `ALL-rustar2.diff` and `ALL-STAR2.diff` validated combined coverage.

Heuristic symptom matching (`code/tools/label.py`) proved unreliable—repeatedly misattributing `Y4-1` manifestations to `Y1-1`, `Y7-5`, or `Y7-6`—so every count in this report relies strictly on code-verified root-cause attribution. Across both rounds, 122 raw agent findings consolidated into 107 unique root causes.

## 9. Limits

- Synthetic reference worlds (5 genomes spanning kilobases to tens of kilobases), reads capped at 320 bp, at most 12 reads per test case, and single-threaded runs exclude large-cohort statistics, thread-scheduling nondeterminism, and gigabase-index boundary effects.
- Direct code investigation covered 578 reproducers; remaining classes rely on automated patch-matrix replay, and 602 unpatched classes are grouped by parameter/atom signatures rather than individual inspection.
- Marking a baseline witness "unreached" means it never surfaced among analyzed reproducers rather than proving absence from every raw fuzzer queue file.
- Fuzzer comparisons used 1–2 nodes per engine without repeated trials.
- Fuzzing ran exclusively against unpatched `rustar`; no fresh fuzzing campaign was run after fixing `Y4-1` ([ALN-01](ALN-01/)).
- Prototype patches have not undergone maintainer review, and 10 of `rustar`'s 813 unit tests fail because they assert pre-patch behavior (section 5).
- One STAR alignment input (`c192166`, [ALN-53](ALN-53/)) exceeded 3.5 hours without terminating, leaving its final STAR output unobserved.
