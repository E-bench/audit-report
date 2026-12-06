# ALN-56 — Division by Zero (`SIGFPE`) in STAR When Effective `seedSearchStartLmax` Truncates to Zero

During read mapping, STAR 2.7.11b checks the raw parameter `P.seedSearchStartLmax` (`50`) for positivity before dividing by a locally scaled `seedSearchStartLmax` that can truncate to `0`. Zero causes an immediate `SIGFPE` (signal 8, exit code `136`). STAR prints no error message. Absent from the 119-witness formal baseline, this newly isolated crash is an unintended STAR defect. Meanwhile, `rustar-aligner` (`32fbbc1`) guards on the effective value instead and finishes normally.

## Guard Mismatch in Source

Inside `source/ReadAlign_mapOneRead.cpp`, lines 41-42 compute the effective spacing between seed search start points:

```cpp
uint seedSearchStartLmax=min(P.seedSearchStartLmax, (uint) (P.seedSearchStartLmaxOverLread*(Lread-1)));
```

Five lines later (L47), `Nstart` divides by `seedSearchStartLmax` while testing the unscaled parameter struct field:

```cpp
uint Nstart = P.seedSearchStartLmax>0 && seedSearchStartLmax<splitR[1][ip] ? splitR[1][ip]/seedSearchStartLmax+1 : 1;
```

In `rustar` (`src/align/seed.rs` L374-380 and L392-396), the equivalent calculation evaluates `if effective_start_lmax > 0 && effective_start_lmax < piece_len {...} else { 1 }`. Zero therefore maps cleanly to one search start.

Two parameter regimes drive `uint(seedSearchStartLmaxOverLread * (Lread-1))` to `0` while still entering the piece loop (which requires at least one `ACGT` run of length `>= seedSplitMin`, enforced by `qualitySplit` at `source/SequenceFuns.cpp` L433):

1. Small fractional scaling via `--seedSearchStartLmaxOverLread x` with `x * (Lread - 1) < 1`, where `Lread` equals single-end read length or `len1 + len2 + 1` for paired mates. Passing `0.01` triggers `SIGFPE` for reads up to 100 bases (`c365534`, decoded from `case.bin`, has a 100-base read; `c192118` pairs `1 + 26` bases for `Lread = 28`).
2. Single-base single-end reads (`Lread == 1`) paired with `--seedSplitMin` set to `0` or `1` (`c365560`). Under STAR's default `seedSplitMin = 12`, a 1-base read yields zero pieces and skips the loop altogether.

On production datasets, exposure is low because `--seedSearchStartLmaxOverLread` must sit below `1 / (Lread - 1)` (under `0.09` at default `seedSplitMin = 12`; for instance, `0.05` crashes on any 12-to-20-base read) or 1-bp reads must accompany `--seedSplitMin <= 1`. Still, a single qualifying read kills an entire STAR run rather than clamping or reporting an invalid setting.

## Parameter Sweeps and Patch Validation

Experiments across the three analyzed cells (`../results/analysed_reproducers.tsv`; build conventions in [`../METHODS.md`](../METHODS.md)) are recorded in `evidence/logs/exp1.log` and `evidence/logs/sig8fix.txt`. Unmodified `rustar` maps `c365534` (`100M`, `AS 98`), aligns mate 2 of `c192118` (`26M`), and leaves `c365560` unmapped.

| Test Configuration | STAR | rustar |
|---|---|---|
| `c365534` (SE, 100 bp), `--seedSearchStartLmaxOverLread` `0.01` / `0.0101` (`0.9999 -> 0`) | exit 136 | ok |
| `c365534`, `0.011` (`1.089 -> 1`), `0.02`, `0.5` | ok | identical to STAR |
| `c192118` (PE, `Lread = 28`), `0.01` / `0.0101` / `0.011` / `0.02` (`0.54 -> 0`) | exit 136 | ok |
| `c192118`, `0.5` (`13`) | ok | identical apart from `ALN-09` |
| `c365560` (1-bp read), `--seedSplitMin` `0` / `1` | exit 136 | ok |
| `c365560`, `--seedSplitMin` `2` / `12` | ok | identical |

Replacing `P.seedSearchStartLmax>0` with local `seedSearchStartLmax>0` on line 47 gives [`fix_star.diff`](fix_star.diff) (a one-token `patch -p1` change for STAR 2.7.11b). Built alone and tested across all 107 witnesses, [`fix_star.diff`](fix_star.diff) removes this divergence (see [`../dedup/`](../dedup/)). Patched STAR completes all three cells cleanly, matching unpatched `rustar` (`c365534` identical; `c192118` differing only on the `ALN-09` unmapped-mate line; `c365560` differing only on `-nan%`, `Y10-2`). Checked against fully patched `rustar` (`evidence/logs/sig8fix_vs_ALL.txt`), all three cells agree in `Aligned.out.sam`, `SJ.out.tab`, and `Log.final.out` save for that `-nan%` field. Nothing needs changing in `rustar`, apart from optionally noting that it accepts parameter values fatal to STAR.

## Running the Witness

Invoke `./run.sh` with both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs land under `out/star/` and `out/rustar/` in a few seconds.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, crash (signal 8), rustar ok, ok |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, crash (signal 8), rustar ok, ok |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, crash (signal 8), rustar ok, ok |
| `STAR_fix2` | `rustar_ALL2` | same |

Above, `_ref` indicates stock builds, `rustar_ALLRS` applies the first 43 `rustar` patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 `rustar` patches, and `STAR_fix2` carries all 13 STAR patches. Comparisons skip log messages, timings, `@PG`/`@CO` headers, `Log.final.out`'s `-nan%` line, mate order, and runs where both binaries fail.

Captured `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
./run.sh: line 9: 1320039 Floating point exception(core dumped) $STAR --runMode alignReads --runThreadN 1 --outSAMtype SAM --readFilesIn reads_1.fq --seedSearchStartLmaxOverLread 0.01 --genomeDir out/star/idx --outFileNa
star exit=136
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
0a1
> r0	0	chr1	9907	255	100M	*	0	0	CTAGGTACAGATTCACCTAAACAATGGCGCAGCAGTTCAACAGACTCGCAGACTCCACTCATGCTACCGAAAAATTGGTGATCTATAGGTCATGAGATAA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
```

## Included Artifacts

| Path | Purpose |
|---|---|
| `genome.fa` | Reference sequence |
| `reads_1.fq` | Single-end FASTQ reads |
| `run.sh` | Indexes `genome.fa` with both tools, executes read mapping, and diffs outputs |
| `observed/` | Unpatched `run.log` plus compact output files, alongside `run_<STAR build>_<rustar build>.log` logs |
| `fix_star.diff` | One-token fix for STAR 2.7.11b (`patch -p1`) |
| `case.bin` | Binary fuzz seed behind `genome.fa` and `reads_1.fq` |
| `evidence/` | Experiment logs (`exp1.log`, `sig8fix.txt`, `sig8fix_vs_ALL.txt`) |
| `meta.json` | Structured witness summary |
