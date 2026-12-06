# ALN-58 — Uninitialized `chunkOutSJ` Dereference in STAR Under `--twopassMode Basic --outSJtype None`

Combining `--twopassMode Basic` with `--outSJtype None` causes STAR 2.7.11b to segfault (`SIGSEGV`, signal 11, exit code `139`) right after printing `"started 1st pass mapping"`. Newly discovered outside the 119-witness formal baseline, this crash is a STAR bug: `rustar-aligner` executes both passes cleanly, writes `Aligned.out.sam`, and suppresses `SJ.out.tab` as requested. Because unpatched `rustar_ref` also fails on `case.bin` (`c188114`, `exit=2`) due to unrelated issues (`Y4-1` foremost), the clean pass-vs-crash divergence appears once `rustar`'s initial patch bundle (`rustar_ALLRS`) is applied.

## Observed Behavior and Reproduction

Launch `./run.sh` with paths to both executables:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Both indexing and mapping complete in seconds under `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, crash (signal 11), rustar ok, error exit |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, crash (signal 11), rustar ok, ok |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, crash (signal 11), rustar ok, ok |
| `STAR_fix2` | `rustar_ALL2` | same |

Here `_ref` designates stock binaries, `rustar_ALLRS` applies the first 43 `rustar` fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 `rustar` fixes, and `STAR_fix2` applies all 13 STAR fixes. Excluded from comparison: timing and progress logs, `@PG`/`@CO` headers, the `-nan%` line in `Log.final.out`, mate record order, and outputs when both binaries fail (see [`../METHODS.md`](../METHODS.md)).

Log recorded in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
./run.sh: line 9: 1884629 Segmentation fault      (core dumped) $STAR --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn reads_1.fq reads_2.fq --outSJtype None --twopassMode Basic --clip5pAfterAdapterNbas
star exit=139
rustar exit=2
--- Aligned.out.sam (STAR < > rustar)
grep: out/rustar/Aligned.out.sam: No such file or directory
```

## Pointer Lifecycle in STAR

Four analyzed reproducer cells (`cells.txt`, cataloged in `../results/analysed_reproducers.tsv`) hit this crash: `c188111`, `c188113`, `c188114`, and `c190294`. Although three of those cases also pass adapter-clipping flags (`clip3pAdapterMMp`, `clip3pAfterAdapterNbases`, `clip5pAfterAdapterNbases`), only `--twopassMode Basic` plus `--outSJtype None` are required.

Within STAR's chunk setup and first-pass teardown, three code sites interact fatally:

- Inside `source/ReadAlignChunk.cpp` (L66-71), `chunkOutSJ` is allocated only when `if (P.outSJ.yes)` holds; otherwise `RA->chunkOutSJ=NULL` is set while the chunk object's own `chunkOutSJ` member remains uninitialized.
- Once pass 1 finishes (`source/twoPassRunPass1.cpp` L73-74), STAR invokes `outputSJ(RAchunk1,P1)` unconditionally to harvest first-pass splice junctions.
- Line 29 of `source/outputSJ.cpp` (`sjChunks[ic]=RAchunk[ic]->chunkOutSJ->data;`) then dereferences that uninitialized pointer.

In `source/Parameters.cpp` (L1178-1182), STAR explicitly forbids pairing `--outSJtype None` with `BySJout` (`ALN-28`), yet performs no equivalent check or override for `--twopassMode Basic`.

## Diagnostics and Fix

- Backtraces from `gdb` (`evidence/logs/gdb_backtraces.txt`) pinpoint `SIGSEGV in outputSJ (outputSJ.cpp:29)` called from `twoPassRunPass1 (twoPassRunPass1.cpp:74)` on both `c188111` and `c190294`.
- Under `valgrind` (`evidence/logs/star_windows_valgrind.txt`), execution flags `"Use of uninitialised value of size 8 at outputSJ (outputSJ.cpp:29)"`.
- Passing either `--twopassMode Basic` or `--outSJtype None` by itself yields identical output across both aligners (`evidence/logs/mini_ALLRS.txt`).
- Applying [`fix_star.diff`](fix_star.diff) (`patch -p1` on STAR 2.7.11b) sets `P1.outSJ.yes=true` for pass 1 so first-pass junctions are collected regardless of `--outSJtype` (alternatively, STAR could reject the flag combination up front as it does for `BySJout`). Built standalone and run across all 107 witnesses, [`fix_star.diff`](fix_star.diff) removes this witness's divergence (see [`../dedup/`](../dedup/)), and build `STAR_2pass` matches `rustar_ALLRS` across all four cells (`evidence/logs/exp.txt`, section ALN-58). `rustar` already behaves identically to patched STAR and requires no edits.

## Repository Layout

| Item | Role |
|---|---|
| `annotation.gtf` | Reference gene annotation |
| `genome.fa` | Reference FASTA |
| `reads_1.fq` | Mate 1 reads |
| `reads_2.fq` | Mate 2 reads |
| `run.sh` | Indexes with each tool, runs paired-end two-pass alignment, and prints exit codes and diffs |
| `observed/` | Unpatched `run.log` and small output files, plus `run_<STAR build>_<rustar build>.log` patched logs |
| `fix_star.diff` | First-pass `P1.outSJ.yes=true` patch for STAR 2.7.11b (`patch -p1`) |
| `case.bin` | Original binary fuzz input (`c188114`) |
| `evidence/` | `gdb` backtraces, `valgrind` trace, and parameter isolation logs |
| `meta.json` | Machine-readable witness facts |
