# ALN-17 — Uninitialized Overflow Window Slot at `--alignWindowsPerReadNmax` Causes STAR `SIGSEGV`, Exit `101`, or `N - 1` Usable Windows

When a read creates `N` alignment windows (`N = --alignWindowsPerReadNmax`), STAR 2.7.11b writes the `N`-th window into array slot `N - 1`, clamps `nW = N - 1`, and never initializes or resets slot `N - 1`'s seed counters. Subsequent seeds landing in that bin read uninitialized or stale heap counters—causing `SIGSEGV` (signal `11`), fatal exit `101` (`"BUG: iA>=P.seedPerWindowNmax in stitchPieces"`), or silent alignment across at most `N - 1` windows—whereas `rustar-aligner` (`32fbbc1`) safely stitches the first `N` non-empty windows.

## Quick Reproduction and File Layout

Execute `run.sh` on witness `c188700` (`--alignWindowsPerReadNmax 0`):

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are created. Unmodified STAR crashes with `Segmentation fault` (exit `139`), while `rustar` exits `0` (`observed/run.log`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
./run.sh: line 9: 1860845 Segmentation fault      (core dumped) $STAR --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn reads_1.fq reads_2.fq --alignWindowsPerReadNmax 0 --genomeDir out/star/idx --outFil
star exit=139
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
```

| Path | Role |
|---|---|
| `genome.fa`, `reads_1.fq`, `reads_2.fq` | Reference FASTA and paired-end inputs decoded from `case.bin` (`c188700`) |
| `run.sh`, `observed/` | Execution harness and recorded `run.log` plus patched-build logs |
| `fix_star.diff` | Memory-safe STAR 2.7.11b patch (`patch -p1`) allocating the overflow slot and dropping its seeds |
| `fix.diff` | Optional `rustar-aligner` sink-window emulation (`32fbbc1`; **not recommended** for production) |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, Valgrind/GDB traces, and structured witness metadata |

## Build Matrix and Defect Classification

| STAR | rustar | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: STAR crashes during mapping (signal `11`), `rustar` exits `0` |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Differs: STAR crashes (signal `11`), `rustar` exits `0` |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Differs: STAR crashes (signal `11`), `rustar` exits `0` |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, modulo `-nan%` in `Log.final.out` (`Y10-2`) |

Comparison rules follow [`../METHODS.md`](../METHODS.md).

- **Defect attribution:** Memory-safety and off-by-one defect in STAR 2.7.11b (`rustar-aligner`'s "first `N` windows" behavior is the clean implementation of `--alignWindowsPerReadNmax`).
- **Formal baseline status:** **New** root cause, absent from the 119-witness formal baseline (`DATAPOINTS.md`, `DIVERGENCE.md`, and `README.md`).
- **Standalone patch check:** Building [`fix_star.diff`](fix_star.diff) / [`fix.diff`](fix.diff) standalone on `STAR 2.7.11b` / `rustar 32fbbc1` across all 107 witnesses removes `c188700`'s divergence; see [`../dedup/`](../dedup/). Note that [`fix.diff`](fix.diff) merely emulates surviving STAR runs (`N - 1` usable windows) for differential attribution and is not a recommended `rustar` change.

## Root-Cause Walkthrough

Inside STAR 2.7.11b:
- During setup (`source/ReadAlign.cpp` L31–38), per-window arrays `WC`, `nWA`, `nWAP`, `WALrec`, `WlastAnchor`, and `WA` are heap-allocated with `N` entries and left uninitialized.
- When creating a window (`source/ReadAlign_createExtendWindowsWithAlign.cpp` L64–73), STAR writes into slot `nW` (L65–68), increments `++nW`, and tests `if (nW >= N) { nW = N - 1; return TOO_MANY_WINDOWS; }`. With `N = 0`, lines 66–68 write past a zero-length allocation and `nW` underflows to `2^64 - 1`. For `N >= 1`, the `N`-th window stays parked in slot `N - 1` and referenced by `winBin`, even though `nW` reports only `0 .. N - 2`.
- Returning `TOO_MANY_WINDOWS` (`source/ReadAlign_stitchPieces.cpp` L76–89) breaks only out of the current seed's locus loop. Subsequent seeds continue creating or overwriting slot `N - 1`.
- Window initialization (`source/ReadAlign_stitchPieces.cpp` L96–118) zeroes `nWA[iWin] = 0`, `WALrec[iWin] = 0`, and `WlastAnchor[iWin] = -1` strictly for `iWin < nW`. Slot `N - 1` remains uninitialized on read 0 and stale across later reads.
- Seed assignment (`source/ReadAlign_assignAlignToWindow.cpp` L8–15) dereferences `WALrec[N - 1]` and iterates `iA < nWA[N - 1]` over `WA[N - 1]`. Whenever the garbage counter satisfies `nWA[iW] >= P.seedPerWindowNmax` (L102–104), STAR aborts with exit `101` (`"BUG: iA>=P.seedPerWindowNmax in stitchPieces"`).
- Finally, `source/ReadAlign_stitchPieces.cpp` (L269) stitches only `iW < nW`, capping usable windows at `N - 1`.

Meanwhile, `rustar-aligner` (`src/align/read_align.rs` L403–405 via `clusters.truncate(params.align_windows_per_read_nmax)` for single-end, and L802 via `clusters.iter().take(...)` for pairs) constructs all clusters cleanly and stitches the first `N` non-empty windows.

## Campaign Evidence: Valgrind, GDB, and Patches

Two fuzzing analyses verified `ALN-17` across 9 affected cells (`../results/analysed_reproducers.tsv`, `cells.txt`):

### 1. Initial Three Crash and Semantic Cells (`c188700 c361086 c344638`)
(A fourth `--alignWindowsPerReadNmax` cell, `c163032`, is governed by [`ALN-01`](../ALN-01/) alone and matches once `ALN-01` is applied.)
- **Paired-end `c188700` (`w0`, `N = 0`):** `STAR_ref` crashes (`SIGSEGV` at `N = 0, 1`; exits `0` at `N = 2, 3, 10`), whereas `rustar` exits `0` unmapped.
- **Single-end `c361086` (`w2`, `N = 2`):** `STAR_ref` crashes (`SIGSEGV` at `N = 1, 2`; exits `0` at `N = 3, 4, 10`).
- **Multi-contig `c344638` (SE, `w3`, `N = 2`, co-occurs with [`ALN-01`](../ALN-01/)):** `STAR_ref` has only `1` usable window, leaving `r0` `"too short"` while mapping `r1` (exits `101` at `N = 1`, `0` at `N = 2, 3`, `SIGSEGV` at `N = 4, 5, 10`; `c163032` exits `101` at `N = 1`, `0` at `2, 3, 10`, `SIGSEGV` at `4`). With `ALN-01` fixed (build `y41`), `rustar` uses 2 windows and maps both `r0` and `r1` at `N = 2` while agreeing at `N = 3`.

Running STAR 2.7.11b (`-g -O3`) under Valgrind (`evidence/star_valgrind.log`) pinpoints both memory errors:
- On `c188700` (`N = 0`), Valgrind catches `Invalid write of size 8` in `ReadAlign::createExtendWindowsWithAlign` (`ReadAlign_createExtendWindowsWithAlign.cpp:67`, 16 bytes past a 0-byte block from `ReadAlign.cpp:31`) followed by `Invalid read` in `stitchPieces` (`ReadAlign_stitchPieces.cpp:117`).
- On `c361086` and `c344638` (`N = 2`), Valgrind reports `Conditional jump or move depends on uninitialised value(s)` inside `ReadAlign::assignAlignToWindow` (`ReadAlign_stitchPieces.cpp:178`, originating at `ReadAlign.cpp:32` `nWA` and `:35`)—even when `c344638` exits `0`.

Emulation build `winmax` (`fix.diff` layered on `ALN-01`, turning window `N` into an unstitched sink that keeps its bins, absorbs assigned seeds, and stops scanning the current seed's loci) matches every surviving `STAR_ref` run in `evidence/variants.log` (`c344638` `N = 2, 3`; `c163032` `N = 2, 3, 10`; `c361086` `N = 3, 4, 10`; `c188700` `N = 2, 3, 10`).

### 2. Six Residual Crash Cells and Memory-Safe STAR Patch (`c188701 c188005 c188064 c187950 c188106 c360645`)
Six residual `SIGSEGV` cases run with `N = 0, 1, 5` (`c188106` at `N = 5` also requires `--twopassMode Basic`; clip flags in four cases are irrelevant, and `c360645` stops afterward with `"too many pieces"` due to `--seedPerReadNmax 10`). GDB backtraces (`evidence/logs/gdb_backtraces.txt`) confirm identical crash sites: `c188701` (`N = 0`) faults at `ReadAlign_stitchPieces.cpp:100` (`iWin = 14`, wrapped `nW`), while `c188005` and `c360645` (`N = 1`) fault at `ReadAlign_assignAlignToWindow.cpp:16` (`iW = 0`, `iA = 14244` and `10208`).

[`fix_star.diff`](fix_star.diff) allocates `+1` element in `ReadAlign.cpp`, clamps `nW = N > 0 ? N - 1 : 0` at `ReadAlign_createExtendWindowsWithAlign.cpp` L71, and drops seeds targeting `iW >= nW` at `ReadAlign_assignAlignToWindow.cpp` L10 before reading any slot counter. Built as `STAR_a6` against `rustar_ALLRS` (`evidence/logs/exp.txt`, section `ALN-17`), `c188701, c188005, c188064, c187950, c188106` become completely identical across SAM, `SJ.out.tab`, and `Log.final.out`, and both aligners stop with `"too many pieces"` on `c360645` (STAR exit `103`, `rustar` exit `1`).

## Practical Relevance and Remediation

Short reads rarely hit the default `10000`-window ceiling, but users lowering `--alignWindowsPerReadNmax` for speed or aligning long repetitive reads can hit crashes or exit `101`. STAR should either apply [`fix_star.diff`](fix_star.diff) or reject window creation cleanly before writing `winBin`/`WC` while refusing `N < 2`; `rustar` needs at most a validation check rejecting `--alignWindowsPerReadNmax 0`.
