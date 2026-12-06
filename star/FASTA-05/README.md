# FASTA-05 — Unsigned Underflow and `std::bad_alloc` (`SIGABRT`) in STAR on Genomes Without `A/C/G/T` Bases

Indexing a FASTA reference that contains zero `A`, `C`, `G`, or `T` bases causes STAR 2.7.11b to abort with `SIGABRT` (signal 6, exit code `134`) after printing `terminate called after throwing an instance of 'std::bad_alloc'`. Newly identified outside the 119-witness formal baseline (absent from both `DATAPOINTS.md` and `rustar`'s `DIVERGENCE.md`), this crash is a STAR defect. Meanwhile, `rustar-aligner` (`32fbbc1`) behaves defensibly: it rejects empty-contig inputs cleanly (`exit=1`) via [FASTA-03](../FASTA-03/) and indexes an all-`N` contig (`c387650`) with an empty suffix array (`exit=0`).

Because `raw.fa` here (`case.bin`, cell `c387648`) is a bare `>` header with no sequence, it also triggers [FASTA-03](../FASTA-03/) in `rustar`. Applying [`fix_star.diff`](fix_star.diff) (`patch -p1` on STAR 2.7.11b) makes STAR exit cleanly with code `104` and a diagnostic message whenever `nSA == 0`. Built standalone and tested across all 107 witnesses, [`fix_star.diff`](fix_star.diff) removes this witness's divergence (both tools exit with an error; see [`../dedup/`](../dedup/)). Optionally, `rustar` could also reject genomes lacking any `A/C/G/T` base rather than writing an empty `SA`.

## Unsigned Length Wrap in `PackedArray`

Four primary cells (`c387647 c387648 c387649 c387650` in `../results/analysed_reproducers.tsv`, zero secondary cells) hit this allocation wrap: `>c\nS` (`3e 63 0a 53`, `c387650`, encoding one `N` base) plus header-only inputs `>c` (`c387647`), `>` (`c387648`), and `>\x9c` (`c387649`).

- In STAR (`source/Genome_genomeGenerate.cpp`), lines 183-188 count `nSA` (positions carrying base codes `< 4`, yielding `0` here), lines 196-201 pass `nSA` into `SA.defineBits(GstrandBit+1,nSA)` and `SApass1.defineBits(...)`, and line 297 calls `SApass1.allocateArray()`.
- Inside `source/PackedArray.cpp` L13, `lengthByte=(length-1)*wordLength/8LLU+sizeof(uint)` evaluates unsigned `0 - 1`: `(2^64 - 1) * 33 / 8 + 8 = 0x2000000000000003` bytes. Line 32 (`new char[lengthByte]`) then throws an uncaught `std::bad_alloc`.
- In `rustar` (`src/genome/mod.rs` L324-334), zero-length chromosomes return a clean error while an all-`N` genome (`c387650`) builds an empty suffix array.

Real-world exposure is restricted to degenerate inputs — header-only FASTAs or completely `N`-masked references.

## Diagnostics and Verification

Experimental logs reside under `evidence/out/` (build conventions in [`../METHODS.md`](../METHODS.md)):

- Running an AddressSanitizer build of STAR 2.7.11b (`evidence/out/asan/c387650.log`, plus `c387647-649`) reports `requested allocation size 0x2000000000000003 ... #1 PackedArray::allocateArray() PackedArray.cpp:32:15 #2 Genome::genomeGenerate() Genome_genomeGenerate.cpp:297:17`.
- Capturing `STAR_ref` under `gdb` in a Slurm job (`evidence/out/gdb_star_ref.txt`) confirms `SIGABRT` across `__cxa_throw` <- `operator new` <- `PackedArray::allocateArray()` <- `Genome::genomeGenerate()`.
- Hand variations (`evidence/out/exp_e_fa1_*`) verify the single-base boundary: `>c\nN` and `>c\nNNNN\n` abort identically, whereas `>c\nNA` (adding one `A`) succeeds.
- Patched with [`fix_star.diff`](fix_star.diff), STAR exits `104` with a clean error message across all four cells.

## Reproduction and Observed Output

Execute `./run.sh` with both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution finishes within seconds under `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR crash (signal 6), rustar error exit |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR crash (signal 6), rustar error exit |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR crash (signal 6), rustar error exit |
| `STAR_fix2` | `rustar_ALL2` | same (both exit with an error) |

Builds: `_ref` denotes stock binaries; `rustar_ALLRS` applies the first 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` applies all 67 `rustar` patches; `STAR_fix2` applies all 13 STAR patches. Ignored during comparison: logs/timings, `@PG`/`@CO`, `Log.final.out`'s `-nan%` line, mate ordering, and file outputs when both programs exit nonzero.

Log recorded in `observed/run.log`:

```
./run.sh: line 7: 1888458 Aborted                 (core dumped) $STAR --runMode genomeGenerate --runThreadN 1 --genomeSAindexNbases 4 --genomeFastaFiles raw.fa --genomeDir out/star/idx --outFileNamePrefix out/star/ > out
star exit=134
rustar exit=1
differs: chrLength.txt
differs: chrNameLength.txt
differs: chrName.txt
differs: chrStart.txt
differs: Log.out
differs: SA_0
```

## Directory Layout

| File | Description |
|---|---|
| `raw.fa` | Degenerate FASTA input (`c387648`) |
| `run.sh` | Invokes `genomeGenerate` on both tools and prints exit codes plus file diffs |
| `observed/` | Unpatched `run.log` and small outputs, plus `run_<STAR build>_<rustar build>.log` logs |
| `fix_star.diff` | Guard exiting cleanly when `nSA == 0` in STAR 2.7.11b (`patch -p1`) |
| `case.bin` | Fuzz input decoded into `raw.fa` |
| `evidence/` | ASan logs, `gdb` trace, and hand-variation outputs (`evidence/out/`) |
| `meta.json` | Machine-readable witness metadata |
