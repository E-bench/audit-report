# ALN-52 — Heap Buffer Overflow in STAR `ReadAlign::storeAligns` Before Checking `seedPerReadNmax`

Whenever STAR 2.7.11b inserts a seed before the end of a full `PC` array (`nP == seedPerReadNmax`), `ReadAlign::storeAligns` shifts elements into `PC[seedPerReadNmax]` prior to testing `nP > P.seedPerReadNmax`, corrupting adjacent heap metadata and crashing with `SIGABRT` or `SIGSEGV` instead of exiting cleanly with code `103`. Absent from the 119-witness formal baseline—and distinct from [ALN-51](../ALN-51/) (`Y9-2`), which concerns piece counting rather than out-of-bounds indexing—this memory-safety defect belongs exclusively to STAR. No change is required in `rustar-aligner`. Fix [`fix_star.diff`](fix_star.diff) restores clean termination.

## Crash Mechanism & Debugger Evidence

In `../results/analysed_reproducers.tsv`, cells `c362616` and `c187892` (`cells.txt`, using `--seedPerReadNmax 5` instead of default `1000`) both print `"EXITING because of FATAL error: too many pieces pere read"`. Because unpatched `rustar_ref` differs earlier (`Y4-1` foremost), the exit-mode discrepancy stands out once `rustar` is patched: `rustar` exits cleanly with status `1`, whereas STAR dies with signal `6` (`c362616`, glibc abort inside `munmap_chunk`) or signal `11` (`c187892`, exit `139`).

- **During allocation (`source/ReadAlign.cpp` L30):** `PC=new uiPC[P.seedPerReadNmax];` reserves `5 * 64 = 320` bytes when `seedPerReadNmax == 5`.
- **Before checking the limit (`source/ReadAlign_storeAligns.cpp` L39–51):** entries move upward via `PC[ii+1]=PC[ii]` for `ii` up to `nP-1`—writing `PC[seedPerReadNmax]` whenever `nP == seedPerReadNmax` and insertion is non-terminal—prior to incrementing `nP++` and calling `exitWithError(...)` at L44–51.
- **Later, inside `exitWithError` (`source/ErrorWarning.cpp` L15):** formatting the timestamp via `timeMonthDayTime` triggers `free()` inside `tzset` on the corrupted heap chunk.

Running under debuggers confirms that the out-of-bounds write happens unconditionally even when allocator layout masks the crash:
- **Under `gdb` (`evidence/logs/gdb_backtraces.txt`):** `c362616` aborts along `malloc_printerr / munmap_chunk / free / tzset_internal / timeMonthDayTime / exitWithError / storeAligns (ReadAlign_storeAligns.cpp:50)`, while `c187892` segfaults inside `free()` on the identical stack.
- **With `valgrind` (`evidence/logs/star_windows_valgrind.txt`):** instrumentation reports `"Invalid write of size 8 at ReadAlign::storeAligns (ReadAlign_storeAligns.cpp:41) ... 0 bytes after a block of size 320 alloc'd ... ReadAlign.cpp:30"`.
- **Passing `--outSAMattributes NH HI AS nM NM MD jM jI XS MC` (`evidence/logs/exp.txt`, section ALN-52):** heap layout places allocator headers right behind `PC`; omitting `--outSAMattributes` lets STAR exit `103`, yet `valgrind` still flags the identical invalid write.

## Upstream Patch (`fix_star.diff`) & Build Matrix

Patch [`fix_star.diff`](fix_star.diff) (`patch -p1` on STAR 2.7.11b) checks `seedPerReadNmax` before shifting `PC` entries. Built standalone on STAR 2.7.11b (build `STAR_store`) and tested across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix_star.diff`](fix_star.diff) eliminates the crash on both `c362616` and `c187892`, returning clean fatal exit `103`.

Execute `./run.sh` to build indices and test `c187892` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Path | Contents |
|---|---|
| `genome.fa`, `annotation.gtf`, `reads_1.fq`, `reads_2.fq` | Genome, annotation, and mate FASTQs decoded from `case.bin` |
| `run.sh`, `fix_star.diff` | Driver script and STAR 2.7.11b bounds-check patch |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched logs, `gdb`/`valgrind` traces, and JSON metadata |

| STAR Build | rustar Build | Outcome (`c187892`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | STAR crashes (signal `11`, exit `139`), `rustar` exits with error (`1`) |
| `STAR_ref` | `rustar_ALLRS` (first 43 patches) | STAR crashes (signal `11`), `rustar` exits with error (`1`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | STAR crashes (signal `11`), `rustar` exits with error (`1`) |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Equivalent (both exit cleanly with a fatal error) |

Stock `observed/run.log` (dual-error runs, timings, `@PG`/`@CO`, `-nan%`, and mate order are excluded from diffing):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
./run.sh: line 9: 2357063 Segmentation fault      (core dumped) $STAR --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn reads_1.fq reads_2.fq --seedPerReadNmax 5 --seedSplitMin 2 --outSAMattributes NH HI
star exit=139
rustar exit=1
--- Aligned.out.sam (STAR < > rustar)
```
