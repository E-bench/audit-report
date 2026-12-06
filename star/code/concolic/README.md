# Concolic Hybrid Execution: SymQEMU + AFL++

Recorded on an x86-64 Oracle Linux 9.6 compute node (16 CPUs, 2026-11-14), these notes document binary-level concolic execution pairing SymQEMU with AFL++, covering tool selection, upstream translator fixes, queue synchronization, and `concolic1` campaign metrics.

## Overview

Binary-level concolic execution runs under **SymQEMU**, which translates guest x86-64 instructions through QEMU user-mode TCG ops into the SymCC runtime backed by QSYM and Z3. Operating directly on unmodified `STAR_ref` and `rustar_ref` binaries, SymQEMU traces raw file inputs and emits a mutated candidate for each input-dependent branch negated by Z3. Surviving STAR and `rustar` required seven patches against upstream SymQEMU `master`—one header guard, two syscall hooks, and four TCG translation fixes.

During hybrid runs, `conc_helper.py` pulls novel queue entries from 11 fuzzing AFL++ workers (`srf_afl`), executes both aligners under SymQEMU, and stages solver outputs for a dedicated 12th AFL++ **importer** instance. That importer evaluates every solver file through the differential harness and retains coverage-increasing inputs where the fuzzing workers sync them automatically. Across three 3,000-second runs (`concolic1` on `fastq`, `fasta`, and `gtf`), SymQEMU synthesized `48,987` / `10,874` / `13,536` candidate files, AFL++ retained `1,000` / `507` / `629` for new coverage, and the harness recorded `16` / `18` / `46` difference signatures—matching standalone AFL++ counts while isolating one unique STAR GTF `SIGSEGV` unseen in any pure-fuzzer archive.

## Directory Contents

| File | Role |
|---|---|
| `build.sh` | Compiles patched SymQEMU in `/tmp` and installs the binary, shared libraries, and patched source tarball into `$SRF/concolic/` |
| `patches/apply_patches.py` | Applies exact-match source patches (`P0`–`P6`), aborting immediately on context drift |
| `conc_helper.py` | Coordinates queue polling, SymQEMU worker execution, deduplication, and importer batch delivery |
| `import_only_mutator.c` | Zero-mutation AFL++ custom mutator enabling low-latency sync in the dedicated importer |
| `campaign.sh` | Launches a single-node 16-CPU hybrid campaign (`ENGINE=concolic`) |
| `summarize.py` | Extracts summary tables directly from archived campaign tarballs |
| `README.md` | Documentation of build steps, patches, design trade-offs, and campaign results |

Installed build artifacts (outside git) reside at `$SRF/concolic/bin/symqemu-x86_64`, `$SRF/concolic/lib/{libSymCCRtShared.so,libz3.so.4.13,srf_import_only.so}`, `$SRF/concolic/src/symqemu-6e37dd2c3b-srf.tar.gz`, and `$SRF/concolic/VERSIONS.txt`, with run archives stored under `$SRF/runs/concolic1/`.

## Tool Choice: Why SymQEMU Replaced SymCC

Both engines were benchmarked on a cluster compute node before launching campaigns.

**SymCC** (`github.com/eurecom-s3/symcc` @ `522c480`, 2026-10-29) officially targets LLVM 8–18 yet configured and compiled cleanly against cluster LLVM `19.1.7` and `20.1.6` modules. Using `sym++` with `SYMCC_REGULAR_LIBCXX=yes` (linking system `libstdc++`), we tested a 15-byte branching benchmark reading inputs once via `read(2)` and once via `std::ifstream` / `std::getline`—matching STAR's FASTQ, FASTA, and GTF readers:

```
raw read():  1 new input        iostream: 0 new inputs       (identical under LLVM 19 and LLVM 20)
```

Passing bytes through uninstrumented `libstdc++` iostreams strips symbolic expressions completely, matching the caveat in SymCC's `docs/C++.txt`. Recovering symbolic taint in STAR would require building an instrumented `libc++` from `llvm-project` via `sym++` and recompiling STAR, OpenMP regions, and bundled `htslib` with `clang`. Even then, `rustar-aligner` would remain completely dark because `rustc` cannot load SymCC's Clang pass and Rust's standard library stays uninstrumented. Consequently, compile-time SymCC was dropped.

**SymQEMU** (`github.com/eurecom-s3/symqemu` @ `6e37dd2`, 2025-05-05, built atop QEMU 9.1.1) instruments guest instructions dynamically. One binary translator covers `libstdc++` iostreams, Rust's `std`, and the exact uninstrumented `STAR_ref` and `rustar_ref` executables simultaneously.

Built-in AFL++ helpers (`custom_mutators/symqemu` and `symcc`) were unusable here because they invoke SymQEMU on `afl-fuzz`'s own target binary (`srf_afl`). User-mode QEMU does not trace across `fork`/`exec` into child `STAR` and `rustar` processes, and each aligner requires distinct CLI flags, motivating `conc_helper.py`.

## Building SymQEMU (`build.sh`)

```bash
concolic/build.sh          # ~40 minutes cold; 1 min 22 s in job 9102477 on node1724 with warm caches (16 CPUs, 48 GB RAM)
```

Job `9102477` (`node1724`, 18:59) produced the installed `$SRF/concolic` tree from a clean `/tmp` workspace including the smoke check; the three `concolic1` jobs ran an identical build compiled earlier inside development job `9096695` (16:52).

- **Sources:** SymQEMU `6e37dd2c3bace02997f358a7fb5d2b23bf4a5b59` (QEMU 9.1.1) with submodules `symcc-rt` `892f817` and `qsym` `ccd2f41`.
- **Solver & LLVM:** QSYM backend linked against static `libLLVMSupport` (`llvm::APInt` from module `llvm/19.1.7-ww7q`) and Z3 `4.13.4` unpacked from wheel `z3-solver==4.13.4.0`.
- **Host toolchain:** `gcc` `11.5.0`, system `glib` `2.68.4`, `python` `3.11.11`, `ninja` `1.12.1`, and QEMU's bundled `meson` `1.2.3`.
- **Configure flags:** `--target-list=x86_64-linux-user --disable-werror --disable-docs --disable-tools --disable-guest-agent --disable-capstone --symcc-rt-backend=qsym` alongside `--audio-drv-list= --disable-sdl` and remaining headless flags from upstream documentation.
- **Smoke check:** Running `cat -t` over `"test\n"` emitted 11 alternative inputs.

Two build obstacles required immediate fixes: Oracle Linux 9 headers already define `struct sched_attr` (`linux-user/syscall.c` redefinition, resolved by patch `P0`), and runtime dynamic linking expected exact sonames `libSymCCRtShared.so` and `libz3.so.4.13` beside the binary.

## Patches to SymQEMU and `symcc-rt` (`patches/apply_patches.py`)

| ID | File(s) | Defect Observed | Fix Applied |
|---|---|---|---|
| `P0` | `linux-user/syscall.c` | Redefinition error for `struct sched_attr` on Oracle Linux 9 | Guard QEMU definition when system headers already provide it |
| `P1` | `syscall.c`, `LibcWrappers.cpp` | Closing the input file descriptor is never reported to the runtime; subsequent files reusing that fd number inherit symbolic taint | Forward guest `close` syscalls to the symbolic runtime |
| `P2` | `syscall.c`, `LibcWrappers.cpp` | Upstream hooks taint `read` alone, whereas `rustar` sniffs initial magic bytes via `pread64` | Hook `pread64` to mark read bytes symbolic |
| `P3` | `accel/tcg/tcg-runtime-sym-vec.c` | Aborts after 3 s of STAR GTF parsing with `helper_sym_duplicate_value_into_vec: assertion failed (bits == 32 \|\| bits == 64)` on an 8-bit broadcast | Relax width assertion since loop logic already handles 8-bit and 16-bit elements |
| `P4` | `tcg/tcg-op-vec.c` | `dup_i64_vec` and `dup_i32_vec` pass `(vece, size)` into a helper expecting `(size, vece)` | Swap argument order |
| `P5` | `tcg/tcg-op.c` | Conditional moves call the symbolic helper before executing the move, passing the stale destination register as `is_taken` (corrupting path constraints and output expressions) and dereferencing `NULL` when only one value is symbolic (`QEMU internal SIGSEGV {code=MAPERR, addr=0x14}` on 4 of the first 6 runs across STAR and `rustar`) | Push branch constraints via instrumented `setcond` using true outcomes and select shadow expressions with a concrete `movcond` |
| `P6` | `tcg/tcg-op.c` | `negsetcond` emits raw TCG ops with no shadow update, leaving stale symbolic expressions | Expand `negsetcond` into instrumented `setcond` plus `neg` |

Patches `P3` through `P6` repair general upstream TCG bugs rather than aligner-specific behavior.

## Single-Seed Behavior on STAR and `rustar`

Whereas native execution finishes in 15–95 ms, single-seed runs under patched SymQEMU (job `9096695`, `node2329`, fresh QSYM bitmap) measured:

| Surface (Seed Size) | Target | Wall Time | Solver Outputs | Input Byte Positions Mutated |
|---|---|---|---|---|
| `fastq` (384 B) | STAR | 2.8 s | 281 | 130 of 384 |
| `fastq` (384 B) | `rustar` | 8.9 s | 366 (including 20 6-byte prefixes) | 244 of 384 |
| `fasta` (175 B) | STAR | 2.4 s | 157 | 67 of 175 |
| `fasta` (175 B) | `rustar` | 4.8 s | 158 | 172 of 175 |
| `gtf` (496 B) | STAR | 76.6 s | 461 | 160 of 496 |
| `gtf` (496 B) | `rustar` | > 300 s (killed) | 322 | 407 of 496 |

Guest syscalls `open`/`openat`, `read`, `lseek`, `close` (`P1`), and `pread64` (`P2`) mark bytes originating from `SYMCC_INPUT_FILE` as symbolic. Native `strace` logs confirm complete input coverage: STAR uses `read` exclusively (reopening FASTA twice and calling `lseek` once on GTF), `rustar` issues a 6-byte `pread64` header check for compression sniffing followed by `read`, and neither binary calls `mmap` on input files. Because Z3 materializes only bytes read up to the negated branch, `rustar`'s 6-byte compression check emits 6-byte files; `conc_helper.py` pads any short solver output with the unread tail of its parent seed.

## Hybrid Architecture (`conc_helper.py` and `campaign.sh`)

Each 16-CPU node partitions cores across three roles:

| Cores | Process | Responsibility |
|---|---|---|
| 11 | `afl-fuzz -M m0`, `-S s1..s10` in `$T/out` | Standard mutation workers matching `scripts/campaign.sh` schedules, MOpt settings, and `-V $DUR` |
| 1 | `afl-fuzz -M cimp` in `$T/outc` (importer) | Runs solver outputs through the differential harness, saves coverage-gaining files, and exposes `$T/out/cimp` via symlink so `m0` and `s1..s10` import interesting finds |
| 4 | SymQEMU workers (`CONC=4`) under `conc_helper.py` | Workers 0 & 2 run `STAR_ref`; workers 1 & 3 run `rustar_ref` |

Queue coordination proceeds in continuous 1-second cycles:
- Unseen files across `out/*/queue/id:*` enqueue one job per aligner, prioritizing initial seeds followed by `+cov` entries (newest first).
- Worker jobs invoke SymQEMU with the harness's exact target CLI (`runCase` in `srf_core.h`), setting `SYMCC_INPUT_FILE`, `SYMCC_OUTPUT_DIR`, `SYMCC_ENABLE_LINEARIZATION=1`, `SYMCC_AFL_COVERAGE_MAP=<work>/qsym_map_<program>` (a persistent per-program QSYM branch bitmap so each branch is solved at most once), and `setarch -R` for deterministic ASLR layout. Executions enforce `CONC_TIMEOUT=90` s and a 6 GB RSS cap while preserving partial solver outputs emitted prior to termination.
- Unique solver outputs (deduplicated by MD5, capped at 20,000 pending items, prioritizing full path-constraint solutions ahead of QSYM optimistic solves) publish in batches of up to 200 files under `outc/concolic/queue/id:NNNNNN,src:<instance>_<id>,<program>[,opt]`. Once `outc/cimp/.synced/concolic` confirms prior batch consumption, `conc_helper.py` sends `SIGUSR2` every 10 s until `cimp` ingests the new batch.
- Because `afl-fuzz` checks sync requests only between queue entries—and `SIGUSR1` skips straight to the next queue item inside `do ... while (skipped_fuzz)` in `afl-main.c` without syncing—the importer loads `import_only_mutator.c` with `AFL_CUSTOM_MUTATOR_ONLY=1`. Returning zero mutations after a 100 ms sleep finishes every queue cycle almost immediately so `SIGUSR2` syncs run without multi-minute stalls.
- Since `-V` tracks fuzzing time excluding pure import cycles, `conc_helper.py` halts workers at `DUR`, waits up to 60 s for the active batch, and sends `SIGINT` to `cimp`. Remaining undelivered files are tallied under `waiting_to_deliver`.
- Periodic telemetry (`conc_concolic_<surface>_<job>.json` and 10-minute snapshots in `stats_concolic_*.txt`) records `runs`, per-target exit categories (`ok`, `exit_nonzero`, `signal`, `timeout`, `mem_kill`), `gen_files`, `gen_optimistic`, `gen_unique`, `delivered`, `executed_by_afl`, `imported_by_afl` (`sync:concolic`), `imported_by_campaign` (`sync:cimp` in `m0`), `execs_per_sec`, and `execs_per_sec_per_worker`.

### Earlier Synchronization Prototypes

1. *Built-in AFL++ `symqemu`/`symcc` mutators:* Inapplicable because user-mode QEMU cannot follow child processes spawned inside `srf_afl`.
2. *`afl-fuzz -F <dir>` foreign sync:* Rejected because `-F` tracks directory `mtime` at 1-second resolution, permanently dropping files written within the same second as a scan while offering no consumption cursor. Emulating an AFL++ peer directory matches `symcc_fuzzing_helper` and exposes exact cursor progress.
3. *Using `m0` directly as importer:* Over a 240 s trial, `m0` never synced once because a single queue entry lasted the entire window. Adding `SIGUSR2` + `SIGUSR1` in a 300 s trial imported one 200-file batch (57 kept), then spent 357 of 541 s syncing 538 files from `s1..s10`, executing only 200 of 5,709 solver outputs.
4. *Dedicated importer with `SIGUSR2` + `SIGUSR1`:* In a 300 s trial, `SIGUSR1` repeatedly jumped to the next entry without triggering sync checks, stalling at 200 of 5,223 generated files.
5. *Final importer pairing `cimp` with `import_only_mutator.c`:* Executed 2,000 of 9,106 unique solver files (404 kept) in a 300 s `fastq` test. On `fasta`, a 150 s trial executed 1,322 files and kept 310 inside job `9096695`.

## Pre-Campaign Verification (`node2329`, Job `9096695`)

- Smoke check (`cat -t`): 11 solver outputs.
- Synthetic translator benchmark (`c01`): four guarded branches testing `cmov`, `setcc`/`neg` masks, `glibc` AVX2 `memchr` with a symbolic needle byte, and arithmetic constraints. Starting from a seed hitting none, three SymQEMU generations (`10`, `96`, and `789` files) triggered all four targets (`HIT_CMOV` 66, `HIT_NEGSETCOND` 415, `HIT_MEMCHR` 146, `HIT_ARITH` 40).
- Short 150–300 s end-to-end `concolic/campaign.sh` runs across `fastq`, `fasta`, and `gtf`, plus workstation unit tests of `conc_helper.py` padding, MD5 deduplication, cursor tracking, and batch handoff.

## Methodological Caveats

1. **Fixed file lengths and concrete environment.** Only raw input bytes are symbolic; CLI arguments, pre-built indexes, and `w1`'s `genome.fa` stay concrete, and Z3 preserves seed byte length (relying on AFL++ for length mutations).
2. **Uninstrumented C helpers.** Floating-point ops, several SSE/AVX integer lanes, string-comparison helpers, and division helpers fall back to concrete QEMU C helpers, dropping symbolic expressions on dependent downstream branches.
3. **Residual TCG translation gaps.** Only code surrounding `P3`–`P6` was audited. Any remaining stale-expression bug produces an input that misses its intended branch without causing false positives, since every finding is verified natively by the harness.
4. **Optimistic solves.** Roughly 40% of solver files come from QSYM's optimistic mode (negating the last branch without full path constraints) and queue behind full-path solutions.
5. **Multi-threaded guest state.** Even with `--runThreadN 1`, `rustar` spawns worker threads (4 on `fastq`, 1 on `genomeGenerate`), interleaving constraints inside QSYM's non-thread-safe global state.
6. **Execution timeouts.** Under the 90 s cap, `rustar` never finishes a full GTF parse (`b.gtf` still emits inputs past 150 s; STAR takes 70–77 s), though partial outputs generated prior to `SIGKILL` are retained.
7. **Compiler divergence.** SymQEMU traces `gcc` / `cargo --release` reference binaries (`STAR_ref`, `rustar_ref`), whereas AFL++ measures edge coverage on `afl-clang-fast++` / SanitizerCoverage binaries (`STAR_afl`, `rustar_afl`).
8. **Importer throughput ceiling.** Calibrating and running dual aligners caps `cimp` at 7–15 inputs/s, leaving late burst outputs on `fastq` queued under `waiting_to_deliver`.
9. **Local versus global novelty.** `imported_by_afl` measures novelty relative to `cimp`'s private bitmap rather than the 11 fuzzers, while `imported_by_campaign` lags until `m0` completes multi-minute queue entries.
10. **Core budget and deadline extension.** Allocating 5 cores to `cimp` and SymQEMU leaves 11 mutation workers instead of 16, and AFL++ 5.04a's `-V` timer excludes sync duration, extending wall time until the next 10-minute poll (up to `DUR + 900` s).

## Campaign `concolic1` Results

```bash
SURFACE=<s> TAG=concolic1 DUR=3000 NCPU=16 concolic/campaign.sh      # one 16-CPU node per surface
```

Archived under `$SRF/runs/concolic1/` with logs in `$SRF/concolic/logs/conc-<job>.log` and tabulated via `summarize.py $SRF/runs/concolic1`:

| Metric | `fastq` | `fasta` | `gtf` |
|---|---|---|---|
| Slurm job / node | `9099853` / `node2313` | `9099854` / `node2329` | `9102209` / `node2329` |
| Concolic runs (STAR + `rustar`) | 6,207 (4,069 + 2,138) | 6,557 (3,137 + 3,420) | 912 (834 + 78) |
| Aggregate throughput (4 workers, exec/s) | 2.06 | 2.19 | 0.30 |
| Per-worker throughput (exec/s) | 0.52 | 0.55 | 0.077 |
| Mean wall time per run, STAR / `rustar` | 1.5 s / 2.8 s | 1.9 s / 1.8 s | 7.2 s / 75 s |
| Distinct queue files observed | 6,311 | 3,825 | 4,643 |
| ... traced concolically, STAR / `rustar` | 4,071 / 2,140 | 3,139 / 3,422 | 836 / 80 |
| **Solver files generated** | **48,987** | **10,874** | **13,536** |
| ... unique payloads after MD5 dedup | 34,045 | 9,955 | 12,154 |
| ... QSYM optimistic outputs | 23,201 (47%) | 3,285 (30%) | 9,949 (73%) |
| Delivered and executed by AFL++ importer | 33,898 | 9,955 | 12,154 |
| Generated but unexecuted at shutdown | 147 | 0 | 0 |
| **Kept by AFL++ importer (`sync:concolic`)** | **1,000** | **507** | **629** |
| ... subsequently retained by `m0` (`sync:cimp`) | 288 | 122 | 196 |
| Queue items synced from `cimp` (`m0`, `s1`–`s5`, `s7`–`s10`; `s6`: 0) | 172–279 of 844–1,175 | 89–133 of 415–588 | 162–212 of 626–754 |
| **Difference signatures** (`find/` dirs; +1 including `START`) | **16** (17) | **18** (19) | **46** (47) |
| ... carrying a solver-generated example input | 6 | 7 | 14 |

Target exit outcomes under SymQEMU broke down as follows:

| Surface & Target | Clean Exit (`0`) | Nonzero Exit | Signal Crash | 90 s Timeout |
|---|---|---|---|---|
| `fastq` STAR | 1,936 | 2,133 (exit 104) | 0 | 0 |
| `fastq` `rustar` | 1,001 | 1,127 | 7 (`SIGSEGV` 4, `SIGABRT` 3) | 3 |
| `fasta` STAR | 2,943 | 148 | 46 (`SIGABRT`) | 0 |
| `fasta` `rustar` | 1,915 | 1,505 | 0 | 0 |
| `gtf` STAR | 802 | 5 | 27 (`SIGSEGV`) | 0 |
| `gtf` `rustar` | 0 | 16 | 0 | 62 |

- Signal exits on STAR reflect genuine target crashes reproduced natively by the harness (`std::bad_alloc` `SIGABRT` on empty genomes; `SIGSEGV` during `"processing annotations GTF"`).
- Sampled `rustar` signals on `fastq` (`QEMU internal SIGSEGV {code=MAPERR, addr=0x343349}` after `"Processed 3 reads"`) stem from an uninvestigated SymQEMU fault affecting 7 of 2,138 runs (0.3%).
- On `gtf`, `rustar` hit the 90 s cap on 62 runs and rejected 16 malformed files early, contributing solver outputs generated prior to timeout.
- End-of-job archive counts (`288` / `122` / `196` retained by `m0`) slightly exceed helper-shutdown JSON snapshots (`278` / `122` / `188`), while per-instance sync counts came from live queue checks 2–5 minutes past `DUR` (`s6` never synced from `cimp`). Backlog on `fastq` peaked near 6,900 pending files at minute 14 before draining to 147 by minute 45; `fasta` and `gtf` stayed real-time throughout.

### Assessment

End-to-end mechanics worked cleanly: AFL++ evaluated 99.6% of `fastq` solver files and 100% of `fasta` and `gtf` files, keeping 3–5% for novel coverage and populating 17–31% of active fuzzer queues (`s6` excepted). Within a 50-minute budget, total signature counts matched standalone 16-worker `ENGINE=afl` runs from `main1` (jobs `9100025`, `9100029`, `9100033`, which reached `16` / `17` / `44` at 3,000 s and `16` / `18` / `45` at 3,600 s versus `16` / `18` / `46` here), confirming that mutation alone rapidly saturates `fastq` and `fasta`.

Nevertheless, `concolic1` isolated one GTF signature absent from every `main1` and pilot archive (`afl`, `afl-blind`, `hfuzz`, `libfuzzer`, `pilot1`, `pilot2`): `gtf/SE [] exit:star=sig11,rustar=ok,smsg:... processing annotations GTF` (`find/ddaf2d75a645ac06`), where STAR segfaults mid-GTF parse while `rustar` completes indexing. That finding came from a 1,162-byte optimistic SymQEMU solve on STAR and replays cleanly on `STAR_ref` and `rustar_ref` via `srf_tool sig`, whereas pure fuzzers triggered STAR `SIGSEGV` with `rustar=ok` only later during suffix-array index completion. Across single runs per surface, a 1–2 signature spread remains well within ordinary run-to-run AFL++ variance (`main1` `afl` on `gtf` rose from 45 signatures at 3,600 s to 51 at 6,600 s).
