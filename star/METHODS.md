# Root-Cause Investigation Protocols (`METHODS.md`)

Root-cause attribution across the 578 minimized reproducers ran in eight Slurm cluster batches. Together, those eight protocols cover 105 of the 107 witness directories. Two early default-parameter witnesses—[ALN-09](ALN-09/) and [ALN-10](ALN-10/)—were established beforehand through direct code inspection and standalone patch replay. Whenever a witness `<ID>/README.md` cites build aliases, trace scripts, or cluster logs under `evidence/`, the corresponding batch section below documents how those artifacts were generated.

Every `rustar-aligner` test build across all eight batches compiled from commit `32fbbc1` via `cargo build --release` (adding `--offline --locked` on compute nodes), disabling link-time optimization (`lto=false`) and setting `codegen-units=16`. Before evaluating any candidate diff, an unpatched control build with those exact flags was checked against `rustar_ref`. Control outputs matched `rustar_ref` on every cell.

| Batch | Focus Area | Round | Count | Protocol Anchor |
|---|---|---|---|---|
| Batch 1 | Parameter and default alignment (61 cells) | Round 1 | 18 | [#batch-1-parameter-and-default-alignment](#batch-1-parameter-and-default-alignment) |
| Batch 2 | Default-parameter mapping (46 cells) | Round 1 | 3 | [#batch-2-default-parameter-mapping](#batch-2-default-parameter-mapping) |
| Batch 3 | Raw FASTA, FASTQ, and GTF files (101 cells) | Round 1 | 34 | [#batch-3-raw-fasta-fastq-and-gtf-surfaces](#batch-3-raw-fasta-fastq-and-gtf-surfaces) |
| Batch 4 | Parameter alignment set A (68 cells) | Round 1 | 12 | [#batch-4-parameter-alignment-set-a](#batch-4-parameter-alignment-set-a) |
| Batch 5 | Residual alignment set B (57 cases) | Round 2 | 16 | [#batch-5-residual-alignment-set-b](#batch-5-residual-alignment-set-b) |
| Batch 6 | Residual alignment set A | Round 2 | 6 | [#batch-6-residual-alignment-set-a](#batch-6-residual-alignment-set-a) |
| Batch 7 | STARsolo initial pass (55 cells) | Round 1 | 7 | [#batch-7-starsolo-round-1](#batch-7-starsolo-round-1) |
| Batch 8 | STARsolo residual pass (83 cases) | Round 2 | 9 | [#batch-8-starsolo-round-2](#batch-8-starsolo-round-2) |

---

## Batch 1: Parameter and Default Alignment

| Scope | Witness IDs (18) |
|---|---|
| Batch 1 | [ALN-01](ALN-01/), [ALN-02](ALN-02/), [ALN-03](ALN-03/), [ALN-36](ALN-36/), [ALN-38](ALN-38/), [ALN-39](ALN-39/), [ALN-40](ALN-40/), [ALN-41](ALN-41/), [ALN-42](ALN-42/), [ALN-43](ALN-43/), [ALN-45](ALN-45/), [ALN-46](ALN-46/), [ALN-48](ALN-48/), [ALN-49](ALN-49/), [ALN-50](ALN-50/), [ALN-51](ALN-51/), [ALN-54](ALN-54/), [ALN-56](ALN-56/) |

Unpatched control output matched `rustar_ref` across all 61 cells (`evidence/logs/all_ref.txt` versus `all_b0.txt`). Each candidate `rustar` diff compiled standalone and ran across all 61 cells under labels `B1`, `SB2` through `SB14`, `SB7a`, and `SB7b` (`evidence/scripts/single.sh`, `single2.sh`). Composite builds tested `SB79`, `ALLB` (all Batch 1 patches), and `ALL` (combining Batch 1 with six prior default-parameter patches: [ALN-04](ALN-04/), [ALN-05](ALN-05/), [ALN-07](ALN-07/), [ALN-08](ALN-08/), [ALN-09](ALN-09/), and [ALN-10](ALN-10/)).

Per-cell checks via `evidence/scripts/rc.sh` (`evidence/results.tsv`) compared exit codes, headerless `Aligned.out.sam` including record order, `SJ.out.tab`, `ReadsPerGene.out.tab`, and `Log.final.out` without timestamp or speed lines. Perturbation sweeps on unpatched binaries ran via `evidence/scripts/exp1.sh` (`evidence/logs/exp1.log`). To inspect internal alignment state, STAR compiled with `STAR_DBG` hooks (logging pieces, windows, window transcripts, `trMult`, and `mappedFilter`) while `rustar` ran with `--readNameFilter` (`evidence/scripts/dbg.sh`). For [ALN-56](ALN-56/), `evidence/patches/STAR-sig8.diff` was tested atop the instrumented STAR tree (`evidence/logs/sig8fix.txt`). Intermediate builds `C1` (`B1`–`B6`, with an early `B2` draft and only the first edit of `B5`), `C2` (`B1`–`B9`), and `C3` (`B1`–`B11`) also retain logs.

| Patch Alias | Witness | Patch Alias | Witness | Patch Alias | Witness |
|---|---|---|---|---|---|
| `B1` | [ALN-01](ALN-01/) | `B6` | [ALN-51](ALN-51/) | `B10` | [ALN-57](ALN-57/) |
| `B2` | [ALN-03](ALN-03/) | `B7a` | [ALN-38](ALN-38/) | `B11` | [ALN-54](ALN-54/) |
| `B3` | [ALN-50](ALN-50/) | `B7b` (`B7` = `a+b`) | [ALN-39](ALN-39/) | `B12` | [ALN-36](ALN-36/) |
| `B4` | [ALN-48](ALN-48/) | `B8` | [ALN-02](ALN-02/) | `B13` | [ALN-46](ALN-46/) |
| `B5` | [ALN-49](ALN-49/) | `B9` | [ALN-40](ALN-40/) | `B14` | [ALN-45](ALN-45/) |

---

## Batch 2: Default-Parameter Mapping

| Scope | Witness IDs (3) |
|---|---|
| Batch 2 | [ALN-04](ALN-04/), [ALN-05](ALN-05/), [ALN-07](ALN-07/) |

Inside `$HOME/scratch/star_rustar_fuzz/rc_map/`, Batch 2 tested 46 default-parameter cells (`evidence/cluster_logs/job_base.log`). Applying each `fix.diff` alone (`evidence/job_clean.sh`; `evidence/cluster_logs/status_clean_pA|pB|pC|ALL.txt`) resolved 19 cells for [ALN-04](ALN-04/), 22 for [ALN-05](ALN-05/), and 3 for [ALN-07](ALN-07/) (reducing `c001839` to `Y10-5`). Merging all three resolved 44 of 46 cells. Every diff modified only its own target cells.

Outputs compared via `evidence/runall.sh` included SAM records, `SJ.out.tab`, `ReadsPerGene.out.tab`, `Solo.out`, and `Log.final.out` minus timing, speed, and mismatch-rate lines. Trace builds applied `evidence/star_instrumentation.diff` (`STAR_DBG=1`) and `evidence/rustar_instrumentation_and_gated_fixes.diff` (`RUSTAR_DBG=1`, toggled via `RUSTAR_FIX=ABC`), archived in `evidence/traces_star_vs_rustar.tgz`. On the other 45 reproducers from the default-parameter campaign (`evidence/cluster_logs/job_other.log`), [ALN-04](ALN-04/) resolved `c004488`, [ALN-05](ALN-05/) changed nothing, and [ALN-07](ALN-07/) resolved 22 cells. Neither `rustar` unit tests nor real datasets were run here; binaries, diffs, logs, and scripts remain under `$HOME/scratch/star_rustar_fuzz/rc_map/`.

---

## Batch 3: Raw FASTA, FASTQ, and GTF Surfaces

| Scope | Witness IDs (34) |
|---|---|
| Alignment & FASTA | [ALN-06](ALN-06/), [ALN-57](ALN-57/), [FASTA-01](FASTA-01/), [FASTA-02](FASTA-02/), [FASTA-03](FASTA-03/), [FASTA-04](FASTA-04/), [FASTA-05](FASTA-05/), [FASTA-06](FASTA-06/) |
| FASTQ | [FASTQ-01](FASTQ-01/), [FASTQ-02](FASTQ-02/), [FASTQ-03](FASTQ-03/), [FASTQ-04](FASTQ-04/), [FASTQ-05](FASTQ-05/), [FASTQ-06](FASTQ-06/), [FASTQ-07](FASTQ-07/), [FASTQ-08](FASTQ-08/), [FASTQ-09](FASTQ-09/), [FASTQ-10](FASTQ-10/) |
| GTF | [GTF-01](GTF-01/), [GTF-02](GTF-02/), [GTF-03](GTF-03/), [GTF-04](GTF-04/), [GTF-05](GTF-05/), [GTF-06](GTF-06/), [GTF-07](GTF-07/), [GTF-08](GTF-08/), [GTF-09](GTF-09/), [GTF-10](GTF-10/), [GTF-11](GTF-11/), [GTF-12](GTF-12/), [GTF-13](GTF-13/), [GTF-14](GTF-14/), [GTF-15](GTF-15/), [GTF-16](GTF-16/) |

Executed under `$HOME/scratch/star_rustar_fuzz/rc_raw/`, Batch 3 covered 101 raw-file cells.

| Build Label | Configuration |
|---|---|
| `STAR_ref`, `rustar_ref` | Unmodified reference binaries; all 101 cells reproduce (`_support/out/sig_ref.txt`) |
| `base0` | Unpatched `rustar` `32fbbc1` (`lto=false, codegen-units=16`), matching `rustar_ref` across all 101 cells (`sig_base0.txt`) |
| `v_fasta`, `v_strip`, `v_val`, `v_gtf`, `v_bounds`, `v_pad` | Standalone `rustar` builds applying `fasta_bytes.diff`, `fq_strip.diff`, `fq_validate_standalone.diff`, `gtf_star_port.diff`, `sjdb_bounds.diff`, or `sjdb_donor_pad.diff` |
| `p1` | Combined `rustar` build merging `fasta_bytes`, `fq_strip`, `fq_validate`, `gtf_star_port`, `sjdb_bounds`, and `sjdb_donor_pad` |
| `STAR_fix` | STAR `2.7.11b` with `star_fasta_write_index`, `star_empty_sa`, `star_saindex_ind0`, and `star_fastq_line` |
| `STAR_asan` | STAR `2.7.11b` compiled under `clang` 20 (`-fsanitize=address -fsanitize-recover=address`), run across all cells (`out/asan_summary.txt`, `out/asan/`) |

Patched replays separated `rustar` parser differences from STAR defects:
- Running `p1` against `STAR_ref` (`sig_p1.txt`) made all 52 non-crashing GTF cells byte-identical across every index file. Cell `c387689` matched on error text, while `rustar` returned clean errors on the 4 STAR crash cells. Among FASTA inputs, `c387643`, `c387644`, `c387645`, and `c387658` agreed, leaving only STAR defects. On FASTQ inputs, only STAR bug [FASTQ-02](FASTQ-02/) and output-side behaviors ([FASTQ-04](FASTQ-04/), `R11`–`R14`, `R16`) remained.
- Comparing `p1` against `STAR_fix` (`sig_rustar_p1_vs_STAR_fix.txt`) yielded 65 identical cells, 19 mutual rejections (`c387675` differing in wording per [FASTQ-10](FASTQ-10/)), and 4 unpatched STAR crashes (`c387698`–`c387701`, [GTF-15](GTF-15/)). Thirteen cells remained distinct: `c387650` (all-`N` genome), `c387665` ([ALN-06](ALN-06/)), `c387668`–`c387672` ([FASTQ-05](FASTQ-05/)/`R12`), `c387679`–`c387680` ([FASTQ-04](FASTQ-04/)), `c387681` ([FASTQ-07](FASTQ-07/)), `c387682` ([FASTQ-05](FASTQ-05/)), `c387683` ([FASTQ-08](FASTQ-08/)), and `c387685` ([FASTQ-05](FASTQ-05/)).
- Replaying unpatched `rustar_ref` against `STAR_fix` (`sig_rustar_ref_vs_STAR_fix.txt`) made `c387642`, `c387651`, `c387652`, `c387653`, `c387656`, and `c387659` byte-identical, confirming STAR bugs [FASTA-01](FASTA-01/) and [FASTA-06](FASTA-06/) alone caused those six differences.

STAR crashes were diagnosed under Slurm using AddressSanitizer, `gdb`, and `valgrind`. Hand-built input probes (`fa_*`, `fq*`, `g*` via `_support/cl/e_*.sh` and `_support/out/exp_*`) tested individual edge cases. Alongside binary checks, a Python transcription (`_support/model/star_gtf.py`, mirroring `GTF.cpp` and `GTF_transcriptGeneSJ.cpp`) reproduced STAR's `exonInfo`, `transcriptInfo`, `geneInfo`, `exonGeTrInfo`, and `sjdbList.fromGTF` tables across all 57 GTF cells. Only primary-cause ordering in multi-defect GTF inputs (`_support/model/chain_gtf.py`, `attrib_gtf.py`), STAR's chunk buffer in `c387678`, and splitting `SAindex` diffs on `c387653`/`c387654`/`c387656`/`c387657` between [FASTA-01](FASTA-01/) and [FASTA-06](FASTA-06/) rely on model inference.

---

## Batch 4: Parameter Alignment Set A

| Scope | Witness IDs (12) |
|---|---|
| Batch 4 | [ALN-08](ALN-08/), [ALN-11](ALN-11/), [ALN-12](ALN-12/), [ALN-16](ALN-16/), [ALN-21](ALN-21/), [ALN-22](ALN-22/), [ALN-25](ALN-25/), [ALN-26](ALN-26/), [ALN-29](ALN-29/), [ALN-30](ALN-30/), [ALN-31](ALN-31/), [ALN-34](ALN-34/) |

Cluster runs inside `rc_parA/` tested 68 cells (`evidence/class_base.tsv` matching `class_ref.tsv`). Fourteen single-file cells (`c163032`, `c000004`, `c000059`, `c171460`, `c048209`, `c209483`, `c215508`, `c142563`, `c154558`, `c158298`, `c002316`, `c003963`, `c005818`, `c007755`) appeared as `PE` in `INDEX.tsv`, whereas `CELLS.tsv` records their actual single-read `run.sh` layout. Naive symptom rules guessed `F1`, `F5`, `Y5-7` (3 of 6 cells), `Y8-1`, and `Y15-1` accurately, while mislabeling 15 `Y1-1` cells and 2 `Y7-5` / `Y7-6` cells actually caused by [ALN-01](ALN-01/).

| Build Label | Included Patches | Purpose |
|---|---|---|
| `y41` | [ALN-01](ALN-01/) | Shared base for single-patch builds below |
| `e2e`, `e2eh1` | `y41` + [ALN-11](ALN-11/); `y41` + [ALN-11](ALN-11/) + [ALN-12](ALN-12/) | Forced end-extension verification |
| `stats0`, `f1`, `f5`, `y159`, `clamp0`, `winmax`, `pairdedup`, `f12`, `y81` | `y41` + one patch among [ALN-25](ALN-25/), `A5`, `A12`, `A14`, `A10`, `A6`, `A15`, `A7`, `A8` | Isolated root-cause checks |
| `known4` | `y41` + [ALN-29](ALN-29/), [ALN-30](ALN-30/), [ALN-21](ALN-21/) + [ALN-22](ALN-22/) (`evidence/patches/clipall.diff`) | Combined CLI, header, and adapter fixes |
| `alla`, `allb` | [ALN-04](ALN-04/), [ALN-05](ALN-05/), [ALN-07](ALN-07/)–[ALN-10](ALN-10/) + all Batch 4 diffs (`allb` adds [ALN-02](ALN-02/)) | Clean merge verification |

Comparisons against `STAR_ref` ran through `evidence/scripts/A_classify.sh` (plus one `-g` STAR build for `valgrind` on [ALN-17](ALN-17/)). Text diffs covered headerless `Aligned.out.sam`, `SJ.out.tab`, `Chimeric.out.junction`, `Unmapped.out.mate1/2` (`order` denoting line permutations), and `|` rows of `Log.final.out` without timestamps or speeds (`Log:nan` denoting `-nan%` versus `0.00%` alone).

---

## Batch 5: Residual Alignment Set B

| Scope | Witness IDs (16) |
|---|---|
| Batch 5 | [ALN-13](ALN-13/), [ALN-14](ALN-14/), [ALN-17](ALN-17/), [ALN-18](ALN-18/), [ALN-19](ALN-19/), [ALN-20](ALN-20/), [ALN-23](ALN-23/), [ALN-24](ALN-24/), [ALN-27](ALN-27/), [ALN-28](ALN-28/), [ALN-32](ALN-32/), [ALN-37](ALN-37/), [ALN-52](ALN-52/), [ALN-53](ALN-53/), [ALN-55](ALN-55/), [ALN-58](ALN-58/) |

In Round 2, a Slurm worker (`evidence/scripts/worker.sbatch`, `rr.sh`) staged source trees and 57 residual cases in node-local `/tmp`. Slow STAR runs ran in separate `long.sbatch` and `side.sbatch` jobs, keeping login nodes idle. Script `evidence/scripts/rc.sh` compared exit codes, headerless `Aligned.out.sam`, `SJ.out.tab`, `ReadsPerGene.out.tab`, `Chimeric.out.junction`, `Unmapped.out.mate*`, and filtered `Log.final.out` rows; `-n` normalized `-nan%` and sorted SAM lines to set `Y10-2` and `Y10-5` aside.

Built atop `rustar` `32fbbc1` + `ALL-rustar.diff` (`base`, matching `rustar_ALLRS` across all 57 cases), standalone binaries added one fix at a time: `y53` ([ALN-32](ALN-32/)), `f2` ([ALN-14](ALN-14/)), `y141` ([ALN-49](ALN-49/)), `y76` ([ALN-18](ALN-18/)), `chimname` ([ALN-19](ALN-19/)), `emptymate` ([ALN-23](ALN-23/) + [ALN-18](ALN-18/)), `parchk` ([ALN-20](ALN-20/) + [ALN-28](ALN-28/)), `y94a` ([ALN-24](ALN-24/)), `y94b` ([ALN-13](ALN-13/)), and `f6a` ([ALN-37](ALN-37/)), plus `ALLD` (all eleven) and `nocap` / `cap` for [ALN-53](ALN-53/). Across the 51 fast cases, each single-fix binary changed only its own root cause's cases (`evidence/logs/all_<build>_normq.txt` versus `all_base_normq.txt`). STAR builds included `STAR_g` (`-g` for `gdb`/`valgrind`), `STAR_dbg`, per-fix builds (`store`, `lmax`, `2pass`, `qs2`, `a6`), and `STAR_fixD` (`ALL-STAR.diff` plus all Batch 5 STAR patches), with logs in `evidence/logs/exp.txt` (`exp.sh`), `gdb_backtraces.txt`, `star_windows_valgrind.txt`, `long_*.txt`, `slow*.txt`, and `evidence/slow.tsv`.

| `rustar` Patch | Witness | `rustar` Patch | Witness | STAR / Probe Patch | Witness |
|---|---|---|---|---|---|
| `D_f2` | [ALN-14](ALN-14/) | `D_y94a` | [ALN-24](ALN-24/) | `S_delstat` | [ALN-14](ALN-14/) |
| `D_y53` | [ALN-32](ALN-32/) | `D_y94b` | [ALN-13](ALN-13/) | `S_qs2` | [ALN-27](ALN-27/) |
| `D_y76` | [ALN-18](ALN-18/) | `D_f6a` | [ALN-37](ALN-37/) | `S_2pass` | [ALN-58](ALN-58/) |
| `D_chimname` | [ALN-19](ALN-19/) | `D_chimpeov` | [ALN-20](ALN-20/) | `S_store` | [ALN-52](ALN-52/) |
| `D_emptymate` | [ALN-23](ALN-23/) | `D_bysjnone` | [ALN-28](ALN-28/) | `S_lmax` | [ALN-55](ALN-55/) |
| `D_y141` | [ALN-49](ALN-49/) | `ALL` (`ALL-resalignB.diff`) | All 11 above | `S_a6` / `X_nocap`, `X_cap` | [ALN-17](ALN-17/) / [ALN-53](ALN-53/) |

---

## Batch 6: Residual Alignment Set A

| Scope | Witness IDs (6) |
|---|---|
| Batch 6 | [ALN-15](ALN-15/), [ALN-33](ALN-33/), [ALN-35](ALN-35/), [ALN-44](ALN-44/), [ALN-47](ALN-47/), [ALN-59](ALN-59/) |

Slurm jobs under `$SRF/rc_res_alignA/` built all binaries in `/tmp` and compared exit codes, ordered headerless `Aligned.out.sam`, `SJ.out.tab`, `Chimeric.out.junction`, `ReadsPerGene.out.tab`, `Unmapped.out.mate*`, and `|` rows of `Log.final.out` (`Log:nan` marking isolated `-nan%`).

| Build Label | Included Patches |
|---|---|
| `c1` ... `c8`, `c10` | `ALL-rustar.diff` plus one individual patch from Batch 6 |
| `RB` | `ALL-rustar.diff` plus [ALN-35](ALN-35/) through [ALN-44](ALN-44/) |
| `RC` | `ALL-rustar.diff` plus `ALL-resalignA.diff` (all nine patches in this batch workspace) |
| `RBdbg` | `RB` instrumented to print paired-end working transcripts |
| `STAR_dbg` | STAR `2.7.11b` with `rc_map/patches/star_instrumentation.diff` |
| `STAR_c9` | STAR `2.7.11b` patched with [`ALN-15/fix_star.diff`](ALN-15/fix_star.diff) |

Nine experimental steps verified attribution and full-campaign regressions:

| Step Tag | Procedure and Output |
|---|---|
| `s01_base` | Baseline replay of every case under `rustar_ref` and `rustar_ALLRS` |
| `s02_drop` | Leave-one-out and keep-one-only parameter minimization against `rustar_ALLRS` |
| `s03_trace` | Execution traces from `STAR_dbg` and `rustar` |
| `s04_matrix`, `s08_matrix2` | Full matrix of cases across single-patch builds, `RB`, and `RC` |
| `s05_exp`, `s06_known`, `s07_exp2` | Input/parameter variants plus baseline witnesses `F2`, `F9`, `Y9-4`, `Y5-6`, `Y1-1`, and `F8` |
| `s09_which` | Ablation pinpointing which Round 1 patch unmasked [ALN-35](ALN-35/) |
| `s10_starc9` | Verification of all cases and [ALN-15](ALN-15/) variants comparing `STAR_c9` against `RC` |
| `regress_RC.tsv`, `regress_RC_solo.tsv` | Full-campaign replay across 1,213 `align` classes and 7,145 `solo` + 26 `fastq` classes |

---

## Batch 7: STARsolo Round 1

| Scope | Witness IDs (7) |
|---|---|
| Batch 7 | [SOLO-01](SOLO-01/), [SOLO-02](SOLO-02/), [SOLO-03](SOLO-03/), [SOLO-04](SOLO-04/), [SOLO-05](SOLO-05/), [SOLO-06](SOLO-06/), [SOLO-08](SOLO-08/) |

Cluster runs inside `$HOME/scratch/star_rustar_fuzz/rc_solo/` tested 55 STARsolo cells (`evidence/cluster_logs/cmp_base.txt` matching `cmp_ref.txt`), comparing headerless SAM alignments and the complete `Solo.out` tree. Because STAR writes `SJ/raw/features.tsv` as a symlink to `SJ.out.tab`, symlink notices in `cmp_*.txt` were paired with direct `SJ.out.tab` checks; all 62 runs with [ALN-01](ALN-01/) patched or neutralized matched, while unpatched runs differed only on `c418541`.

- Stripping `--solo*` flags yielded identical SAM alignments with or without STARsolo across all 53 runnable cells (`nosolo.txt`).
- Passing `--winBinNbits 10` (`cmp_wb10.txt`), re-indexing with `--genomeChrBinNbits 18` (`cmp_cb18.txt`), or applying [`ALN-01/fix.diff`](ALN-01/fix.diff) (`cmp_O1.txt`) made SAM records identical across all 53 runnable cells and resolved `Solo.out` on 43 cells.
- Combining each STARsolo patch individually with [ALN-01](ALN-01/) across all 55 cells changed only its own target cells (`cmp_O1O3.txt`, `cmp_O1O4.txt`, `cmp_O1O5.txt`, `cmp_O1O7.txt`, `cmp_O1O9.txt`).
- Applying all six Round 1 `rustar` solo patches (`evidence/patches/rustar_all_six.diff`, `cmp_ALL.txt`) left only four [SOLO-01](SOLO-01/) cells, `c446569` ([SOLO-05](SOLO-05/)), `c388668` ([SOLO-07](SOLO-07/)), and mutual-error cell `c387960`.
- Testing against `STAR_fix` (`cmp_FIXBOTH.txt`) rendered 53 cells identical alongside exit-status cells `c387960` and `c388668`. Against unpatched `rustar`, `STAR_fix` (`cmp_STARFIX.txt`) altered only `c388700`, `c450348`, and `c446569`.
- Thirty-four synthetic variants modifying reads, barcodes, UMIs, whitelists, or flags (`evidence/scripts/mkexp.py`, `evidence/experiment_inputs.tgz`, all with `--winBinNbits 10`) ran under `exp_base.txt`, `exp_ALL.txt`, and `exp_FIXBOTH.txt`.

---

## Batch 8: STARsolo Round 2

| Scope | Witness IDs (9) |
|---|---|
| Batch 8 | [SOLO-07](SOLO-07/), [SOLO-09](SOLO-09/), [SOLO-10](SOLO-10/), [SOLO-11](SOLO-11/), [SOLO-12](SOLO-12/), [SOLO-13](SOLO-13/), [SOLO-14](SOLO-14/), [SOLO-15](SOLO-15/), [SOLO-16](SOLO-16/) |

Across 83 residual STARsolo cases (`sum_a0.txt` matching `sum_allrs.txt` in `evidence/cluster_logs/sum_<tag>.txt`), comparisons checked headerless SAM output, full `Solo.out` hierarchies, and `SJ/raw/features.tsv` against STAR's `SJ.out.tab`.

| Build Configuration (`attribution.tsv`) | Identical to STAR (of 83) |
|---|---|
| `rustar_ref` (unpatched) | 0 |
| `rustar_O1` ([ALN-01](ALN-01/) alone) | 0 |
| `rustar_ALLRS` = `rustar_A0` (43 Round 1 patches) | 0 |
| 43 patches + single patch ([SOLO-09](SOLO-09/) / `P2` / `P3` / `P4` / `P5` / `P6` / `P7`) | 17 / 19 / 10 / 1 / 5 / 24 / 1 |
| 43 patches + [SOLO-09](SOLO-09/)..[SOLO-15](SOLO-15/) minus one (`P1` / `P2` / `P3` / `P4` / `P5` / `P6` / `P7`) | 63 / 58 / 70 / 81 / 77 / 57 / 81 |
| 43 patches + [SOLO-09](SOLO-09/) through [SOLO-15](SOLO-15/) (`rustar_ALLP`) | 82 |
| 43 patches + [SOLO-09](SOLO-09/) through [SOLO-16](SOLO-16/) (`rustar_ALLP8`) | 82 |
| 43 patches + `ALL-ressolo.diff` (`rustar_FINAL`) | 82 |

Attribution assigned a case to `RC-Pk` whenever dropping `Pk` restored a mismatch. Standalone builds for [SOLO-09](SOLO-09/) and `P3` through `P7` changed `Solo.out` on their exact attributed counts (`19, 12, 1, 5, 25, 1`) and nowhere else. Adding [SOLO-10](SOLO-10/) (`P2`) alone modified 35 cases: 22 of its 24 cases plus 13 [SOLO-09](SOLO-09/)/[SOLO-11](SOLO-11/) cases where removing the `1e-9` cutoff exposed zeros from unpatched EM or union logic. Its final two cases (`c459075` and `c463386`) resolved once [SOLO-11](SOLO-11/) supplied exact EM zeros.

Four additional checks confirmed the STARsolo patches:
- Standalone baseline witnesses `Y13-1/` through `Y13-6/` dropped from `3 / 1 / 2 / 4 / 5 / 0` differing lines on `rustar_A0` (`known_A0.txt`) to `0 / 0 / 0 / 0 / 0 / 0` on `rustar_FINAL` (`known_FINAL.txt`).
- Across 53 constructed variants and 4 probes (`evidence/scripts/mkexp.py`, `evidence/experiment_inputs.tgz`), 21 negative controls matched on the 43-patch base while all 53 matched with [SOLO-09](SOLO-09/) through [SOLO-16](SOLO-16/).
- Over 2,436 random stress cases—96 in set 1, 300 in set 2, 40 multi-method `--soloMultiMappers` cases in set 3, and 2,000 in set 4 (40–250 reads across 1–4 cells; `mkexp.py`, `mkstress.py`, `mkexp3.py`)—matches rose from 47 of 436 (sets 1–3 on 43 patches) to 2,434 of 2,436 with [SOLO-09](SOLO-09/)–[SOLO-15](SOLO-15/), reaching all 2,436 once [SOLO-16](SOLO-16/) was added.
- Module tests (`cargo test --release --lib solo::`) passed all 108 `solo` unit tests on both `A0` and `ALLP8` (`unittest_A0.txt`, `unittest_ALLP8.txt`); out-of-scope items appear in `UNEXPLAINED.tsv`.
