# ALN-55 — Out-of-Bounds `SAi` Read in STAR Backward `--seedSearchLmax` Lookup

Newly uncovered during parameter-aware fuzzing, this witness sits outside the 119-witness formal baseline, though it stems from the read-start boundary quirk documented in `ALN-54`. Fault lies in STAR 2.7.11b, which terminates with `SIGSEGV` (signal 11, exit code `139`) during alignment. By contrast, `rustar-aligner` (`32fbbc1`) finishes cleanly. Because unpatched `rustar` diverges on `case.bin` (`c190301`) for independent reasons (`Y4-1` chief among them), the crash differential emerges clearly once the initial `rustar` patch set is applied.

Applying [`fix_star.diff`](fix_star.diff) (`patch -p1` against STAR 2.7.11b) resolves the segmentation fault. Tested standalone across all 107 campaign witnesses, that single patch eliminates this divergence (see [`../dedup/`](../dedup/)). No change is needed on the `rustar` side.

## Root Cause and Code Paths

Triggering the crash requires pairing `--seedSearchLmax` (`5` or higher) with `--seedSplitMin 1` on a read containing a short valid piece right after an `N` base or the paired-end mate spacer. In `source/ReadAlign_mapOneRead.cpp` (L81-87), STAR's supplemental `--seedSearchLmax` pass calculates its backward length as `seedLength = min(P.seedSearchLmax, Shift+1)`. That expression bounds the lookup by distance from read offset `0` rather than from `splitR[0][ip]`, the start of the current `N`-free piece.

Inside `source/ReadAlign_maxMappableLength2strands.cpp` (L23-38), STAR then packs an `SAindex` prefix across `min(gSAindexNbases, pieceLength)` bases using `ind1 += 3-Read1[0][pieceStart-ii]`. Whenever the piece is shorter than `min(seedSearchLmax, genomeSAindexNbases)` (these case indexes use `--genomeSAindexNbases 6`), the backward loop steps out of the piece onto a base code above `3` (`N` or the inter-mate spacer). Unsigned arithmetic wraps `ind1` to a huge integer. Line 42 subsequently indexes `SAi` far beyond allocated memory.

Ported in the `ALN-54` patch, `rustar` mirrors STAR's read-start bound for the supplemental search. However, its lookup safely tolerates non-ACGT codes outside the piece without faulting.

## Experimental Verification

Two analyzed reproducer cells (`cells.txt`, listed in `../results/analysed_reproducers.tsv`) expose this defect: `c190301` and `c187905` (full build nomenclature and audit methodology appear in [`../METHODS.md`](../METHODS.md)). While STAR dies with signal 11 and emits nothing, `rustar` maps `c190301` as `24M169N150M` (`chr1:5303`) and aborts cleanly on `c187905` with `"too many pieces"` (or reports alignments if `--seedPerReadNmax 2` is dropped, proving `--seedPerReadNmax` merely causes both tools to stop once STAR stops crashing).

- Under `gdb` (`evidence/logs/gdb_backtraces.txt`), `c190301` faults with `SIGSEGV in PackedArray::operator[] (ii=18446744073709550969)` called from `maxMappableLength2strands (pieceStartIn=175, pieceLengthIn=20, iDir=1, iFrag=1)` at `ReadAlign_maxMappableLength2strands.cpp:42` via `mapOneRead (ReadAlign_mapOneRead.cpp:86)`; `c187905` hits the exact same call chain (`pieceStartIn=2, pieceLengthIn=3`).
- Running `valgrind` reports `"Invalid read of size 8 ... (ReadAlign_maxMappableLength2strands.cpp:42)"`.
- Varying parameters on `c190301` (`evidence/logs/exp.txt`, section ALN-55) confirms the boundary: setting `--seedSplitMin` to `3, 5, 6, 7, 12` prevents the crash and yields identical alignments, whereas keeping `--seedSplitMin 1` succeeds at `--seedSearchLmax 1` and segfaults at `5, 6, 7, 20`.
- Compiling `STAR_lmax` with [`fix_star.diff`](fix_star.diff) clamps the backward limit to `Shift+1-splitR[0][ip]` (the piece start), making `c190301` match `rustar_ALLRS` identically and making both tools abort with `"too many pieces"` on `c187905` (or match apart from `-nan%`, `Y10-2`, without `--seedPerReadNmax`).

Two secondary questions remain unexercised by experiment. First, under default `--seedSplitMin 12` on a reference built with `--genomeSAindexNbases 14`, a 12- or 13-base piece following an `N` satisfies the same inequality in code, though no test genome of that scale was run. Second, clamping at `splitR[0][ip]` alters STAR's behavior on the `N`-spanning backward seed of `ALN-54` (a seed crossing a read `N` aligned over a genomic `N`); neither `c190301` nor `c187905` carries such a seed, and `STAR_lmax` was checked against `rustar_ALLRS` (which keeps the read-start bound) on these two cells alone.

## Reproducing and Observed Output

Execute `./run.sh` with paths to both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution finishes within seconds, populating `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, crash (signal 11), rustar ok, ok |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, crash (signal 11), rustar ok, ok |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, crash (signal 11), rustar ok, ok |
| `STAR_fix2` | `rustar_ALL2` | same |

Here `_ref` denotes unmodified binaries, `rustar_ALLRS` carries the initial 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` incorporates all 67 `rustar` fixes, and `STAR_fix2` includes all 13 STAR patches. Diffs ignore runtime logs, wall-clock timings, `@PG`/`@CO` lines, the `-nan%` row in `Log.final.out`, mate-record ordering, and outputs from runs where both tools exit nonzero.

Recorded output in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
./run.sh: line 9: 2358724 Segmentation fault      (core dumped) $STAR --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn reads_1.fq reads_2.fq --seedSearchLmax 20 --seedSplitMin 1 --genomeDir out/star/idx
star exit=139
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
0a1,2
> r0	73	chr1	5303	255	24M169N150M	*	0	0	AATAATGTGTCTGTTACTATCTACAGAAAGAGCTTGCGGCGGCTGACTTTTATATGCCATCAATTTGGACTGGCCTGTAAAGGCAGACTACAAGTGATCATCAAAGTTCAAAGTTAGCTCACGAAGATACTCTACTAGTCAATAGCGAGATTTATCGTCGTATCCAGAGTGGCT	IIIII
> r0	133	*	0	0	*	chr1	5303	0	A	I	NH:i:0	HI:i:0	AS:i:174	nM:i:0	uT:A:4
--- SJ.out.tab (STAR < > rustar)
grep: out/star/SJ.out.tab: No such file or directory
0a1
> chr1	5327	5495	1	1	1	1	0	24
```

## Directory Contents

| File | Description |
|---|---|
| `annotation.gtf` | Gene annotation input |
| `genome.fa` | Reference FASTA sequence |
| `reads_1.fq` | Forward mate FASTQ |
| `reads_2.fq` | Reverse mate FASTQ |
| `run.sh` | Generates indexes for both aligners, runs alignment, and prints exit codes plus output diffs |
| `observed/` | Baseline `run.log` and small output files from unmodified runs (indexes omitted), alongside `run_<STAR build>_<rustar build>.log` from patched builds |
| `fix_star.diff` | Patch for STAR 2.7.11b (`patch -p1`) |
| `case.bin` | Raw fuzzer test case decoded into the inputs above |
| `evidence/` | Backtraces, logs, and parameter-sweep tables |
| `meta.json` | Machine-readable metadata for this witness |
