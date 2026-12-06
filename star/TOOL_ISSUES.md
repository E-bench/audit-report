# Third-Party Fuzzing and Concolic Tool Issues

Several upstream bugs surfaced during setup. While deploying five fuzzers and two symbolic executors on Oracle Linux 9.6, we hit translator crashes, lost taint through C++ streams, ignored timeout flags, and missing header dependencies. Instead of altering `STAR` or `rustar-aligner` to bypass broken tooling, we isolated every workaround inside our build scripts, campaign wrappers, or SymQEMU patch queue. No upstream bug reports have been filed yet.

| Tool (Version) | Observed Defect or Limitation | Mitigation Applied | Implementation Path |
|---|---|---|---|
| SymQEMU `6e37dd2` (QEMU 9.1.1) | Four upstream translator/runtime bugs (`P3`–`P6` below) plus three target-compatibility gaps (`P0`–`P2`) | Patched source tree during build | `code/concolic/patches/apply_patches.py` |
| SymCC `522c480` | Bytes read via `libstdc++` iostreams (used by STAR for FASTQ, FASTA, and GTF) become concrete: a test binary yields 0 new inputs via `std::ifstream` versus 1 via `read(2)`; `rustc` also cannot load SymCC's LLVM pass, leaving `rustar` uninstrumented | Replaced with binary-level SymQEMU | [`code/concolic/README.md`](code/concolic/README.md) ("Tool choice") |
| AFL++ `custom_mutators/symqemu`, `symcc` | Built-in helpers launch concolic execution on the fuzz harness command line, whereas user-mode QEMU does not follow child `STAR` and `rustar` processes spawned by the harness | Built dedicated external hybrid coordinator | `code/concolic/conc_helper.py` |
| LibAFL `libafl-fuzz` `0.16.1` | Per-run timeout reads `AFL_HANG_TMOUT` (100 ms default, roughly matching a single dual-aligner run) while ignoring `-t`, causing spurious timeouts across most inputs | Exported `AFL_HANG_TMOUT=120000` | `code/scripts/campaign.sh` |
| LibAFL `0.16.1` | Crate dependencies require a newer Rust compiler than `rustc` 1.92.0 | Installed isolated `rustup` `stable` toolchain | `code/scripts/build.sh` (step `libafl`) |
| honggfuzz `940b958` | Build requires `libunwind` compiled with `ptrace` headers (`libunwind-ptrace.h`), absent on the cluster image | Compiled private `libunwind` 1.8.1 static prefix | `code/scripts/build.sh` (step `hfuzz`) |
| honggfuzz `940b958` | One clean parallel compilation (`make -j16`) failed transiently while an immediate single-job build succeeded (failure log was not preserved) | Added automatic serial `make` fallback on parallel failure | `code/scripts/build.sh` (step `hfuzz`) |

## SymQEMU Source Patches

To run unmodified `STAR` and `rustar-aligner` binaries without internal emulator segfaults or lost symbolic state, `code/concolic/patches/apply_patches.py` applies seven patches automatically.

| ID | Modified File(s) | Failure Observed | Patch Summary |
|---|---|---|---|
| `P0` | `linux-user/syscall.c` | Compilation fails on Oracle Linux 9 due to duplicate `struct sched_attr` definition | Guard QEMU's fallback struct behind header feature check |
| `P1` | `syscall.c`, `LibcWrappers.cpp` | Symbolic runtime never receives `close` notifications, causing later files reusing that file descriptor number to be treated as symbolic input | Forward guest `close` syscalls into `SymCC` runtime |
| `P2` | `syscall.c`, `LibcWrappers.cpp` | Upstream hooks mark symbolic bytes only on `read`, whereas `rustar` inspects the initial 6 bytes via `pread64` | Add symbolic taint hook for `pread64` |
| `P3` | `accel/tcg/tcg-runtime-sym-vec.c` | Aborts after 3 s of STAR GTF parsing with `helper_sym_duplicate_value_into_vec: assertion failed (bits == 32 \|\| bits == 64)` on an 8-bit vector broadcast | Relax width assertion since implementation already supports 8-bit and 16-bit lanes |
| `P4` | `tcg/tcg-op-vec.c` | `dup_i64_vec` and `dup_i32_vec` pass `(vece, size)` into a helper expecting `(size, vece)` | Swap argument order at call sites |
| `P5` | `tcg/tcg-op.c` | Conditional moves invoke the symbolic helper prior to execution using the stale destination value as `is_taken` (pushing arbitrary path constraints and corrupting output expressions) and dereference `NULL` when only one operand is symbolic (`QEMU internal SIGSEGV {code=MAPERR, addr=0x14}` in 4 of the first 6 runs) | Emit instrumented `setcond` for true branch outcomes and select symbolic temporaries via concrete `movcond` |
| `P6` | `tcg/tcg-op.c` | Raw `negsetcond` TCG op lacks symbolic instrumentation, leaving stale shadow expressions | Lower `negsetcond` into instrumented `setcond` followed by `neg` |

Across those seven diffs, `P3` through `P6` fix general TCG translation bugs in upstream SymQEMU `master`. Full build steps, synthetic test harnesses, and campaign throughput figures appear in [`code/concolic/README.md`](code/concolic/README.md).
