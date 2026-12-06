# SOLO-11 — Coarse EM Initialization, `0.01` Pruning, and Early Stopping in STAR vs. Tight EM Convergence in rustar

Corresponding to **`Y13-3`** in the 119-witness formal baseline, `--soloMultiMappers EM` uses noticeably different Expectation-Maximization schedules in the two implementations. STAR 2.7.11b seeds gene weights with `unique + uniform`, zeroes shares below `0.01` prior to each iteration, and stops as soon as the largest single-gene delta falls below `0.01`. Conversely, `rustar-aligner` (`32fbbc1`) seeds weights from unique counts alone, never zeroes small weights, and iterates until summed gene changes drop below `1e-6`. Numerically, `rustar-aligner` lands closer to the true EM fixed point. Still, its entries diverge from STAR's output across third and fourth significant digits.

Unmodified binaries on witness `c423903` also differ because of earlier alignment discrepancies (`Y4-1` foremost). Applying the initial 43 patches (`../patches/ALL-rustar.diff`, build `rustar_ALLRS`) isolates `Solo.out/Gene/raw/UniqueAndMult-EM.mtx`. Across the 83 analyzed STARsolo reproducers (`cells.txt`, `../results/analysed_reproducers.tsv`; see [`../METHODS.md`](../METHODS.md)), 12 cases exhibit `SOLO-11`. Tested standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes this witness's difference, as does [`SOLO-16`](../SOLO-16/)'s patch.

## Iteration Mechanics in `collapseUMIall` vs. `distribute_multi`

Tracing `c427858`—one cell containing a unique read on `G11` (row 4) plus a multi-gene read spanning `G11` and `G18` (row 7)—shows how the two schedules diverge in `Gene/raw/UniqueAndMult-EM.mtx`:

```
STAR                 rustar_ALLRS (43 patches)
8 12 2               8 12 1
4 10 1.99219         4 10 2
7 10 0.0078125
```

STAR starts `(G11, G18)` at `unique + uniform = (1.5, 0.5)` and halves `G18` each pass (`0.25`, `0.125`, ..., `0.015625`, `0.0078125`), halting once the step from `0.015625` to `0.0078125` changes by less than `0.01`. Starting at `(1, 0)`, `rustar_ALLRS` assigns 100% of the multi-gene UMI to `G11` on round 1 and terminates immediately. Other cases exhibit tiny positive residuals in `rustar_ALLRS` where STAR writes `0` (`c459075`: `1 5 0` vs `1 5 8.62584e-08`, and `c463386` similarly), or two-molecule splits such as `2.98266` / `0.0173415` versus `3` (`cP3f`).

Code paths on each side:

- In STAR's `source/SoloFeature_collapseUMIall.cpp` (L448–503), `gEM1 = gEuniform + gEu` sets initial weights (L450–452); each pass resets accumulators to unique counts (L467), zeroes prior values `< 0.01` (L469–472), scales UMI shares via `norm1 = 1.0 / norm1` with no zero-sum guard (L474–484), and stops when max per-gene change `< 0.01` or `iterI > 100` (round 101) without zeroing the final pass's output (L486–496). Unique counts are subtracted at L501–502 and added back during matrix output (`SoloFeature_outputResults.cpp` L213).
- In `rustar-aligner`'s `src/solo/count.rs` (L878–911 at `32fbbc1`; L915–948 with `ALL-rustar.diff`), `MultiMethod::Em` inside `distribute_multi` starts at `theta = u` (`0` elsewhere), distributes zero-sum UMIs uniformly, performs no thresholding, and stops at summed delta `< 1e-6` or 100 iterations.

## Controlled EM Probes (`cP3a`–`cP3f`) and Patch Coupling

Constructed tests in `evidence/experiment_inputs.tgz` (`sum_xa0.txt`, `sum_xallp8.txt`) verify each stage of STAR's loop:

| Variant | Input setup | STAR | `rustar_ALLRS` | `rustar` + `SOLO-09`..`16` |
|---|---|---|---|---|
| `cP3a` | `c427858` (1 unique read on `G11`) | `G11`: 1.99219, `G18`: 0.0078125 | `G11`: 2 | matches STAR |
| `cP3b` | Move unique read to another cell (no unique count) | `G11`: 0.5, `G18`: 0.5 | same | same |
| `cP3c` | Add second unique read on `G11` (unique count `2`) | `G11`: 3, `G18`: 0 | `G11`: 3 | matches STAR |
| `cP3e` | `Uniform` instead of `EM` | `G11`: 1.5, `G18`: 0.5 | same | same |
| `cP3f` | Duplicate multi-gene read under second UMI (2 molecules) | `G11`: 2.98266, `G18`: 0.0173415 | `G11`: 3 | matches STAR |

In `cP3c`, `G18`'s share steps through `0.5`, `0.1667`, `0.0556`, `0.0185`, and `0.0062`; round 5 zeroes `0.0062` (`< 0.01`), stops with max change `0.0062`, and emits explicit `0` via [`SOLO-10`](../SOLO-10/). Without unique counts (`cP3b`), both implementations stay at `0.5 / 0.5`. Standalone baseline case `Y13-3/` drops from 2 differing entries under 43 patches to 0 under `SOLO-09`–`SOLO-16` (`known_A0.txt`, `known_ALLP8.txt`).

Patch [`fix.diff`](fix.diff) (applied atop `32fbbc1 + ../patches/ALL-rustar.diff`) ports STAR's exact EM loop—including `unique + uniform` seeding, `< 0.01` zeroing, `value * (1.0 / norm)` multiplication (producing `NaN` on zero `norm`, reachable only with `> 100` genes on one UMI and zero unique counts), `< 0.01` max-delta exit, and `unique + (new - unique)` recombination. Leave-one-out builds in the main README confirm that EM cases where STAR outputs `0` still require [`SOLO-10`](../SOLO-10/) to retain zero-valued lines. Every production `--soloMultiMappers EM` run exhibits this divergence across multi-gene families.

## Build Table and `observed/run.log` (First 40 Lines)

| STAR build | rustar build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Aligned.out.sam` (only STAR 5, only rustar 2); `Log.final.out` (`% of reads mapped to multiple loci`: 100.00% vs 50.00%, ...); `Solo.out/Gene/Features.stats`, `Summary.csv`, `filtered/matrix.mtx`, plus 3 more files |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/Gene/raw/UniqueAndMult-EM.mtx` |
| `STAR_ref` | `rustar_ALL2` | same, apart from `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | same, apart from `-nan%` in `Log.final.out` (`Y10-2`) |

Builds: `_ref` unmodified; `rustar_ALLRS` with 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 rustar patches; `STAR_fix2` with all 13 STAR fixes (logs, `@PG`/`@CO`, `-nan%`, mate order, and dual failures excluded).

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
diff -r out/star/Solo.out/Gene/Features.stats out/rustar/Solo.out/Gene/Features.stats
1c1
<                                         noUnmapped              0
---
>                                         noUnmapped              1
3,4c3,4
<                                       MultiFeature              1
<                        subMultiFeatureMultiGenomic              1
---
>                                       MultiFeature              0
>                        subMultiFeatureMultiGenomic              0
7,8c7,8
<                                         yesWLmatch              2
<                                 yessubWLmatchExact              2
---
>                                         yesWLmatch              1
>                                 yessubWLmatchExact              1
diff -r out/star/Solo.out/Gene/filtered/matrix.mtx out/rustar/Solo.out/Gene/filtered/matrix.mtx
4c4
< 4 1 1
---
> 7 1 1
diff -r out/star/Solo.out/Gene/raw/matrix.mtx out/rustar/Solo.out/Gene/raw/matrix.mtx
4c4
< 4 10 1
---
> 7 10 1
diff -r out/star/Solo.out/Gene/raw/UniqueAndMult-EM.mtx out/rustar/Solo.out/Gene/raw/UniqueAndMult-EM.mtx
3,5c3,4
< 8 12 2
< 4 10 1.99219
< 7 10 0.0078125
---
> 8 12 1
> 7 10 1
diff -r out/star/Solo.out/Gene/Summary.csv out/rustar/Solo.out/Gene/Summary.csv
```

## Reproduction Command and Directory Manifest

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Running `./run.sh` finishes in seconds and writes `out/star/` and `out/rustar/`.

| File | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Annotation GTF and genome FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI reads, cDNA reads, and whitelist |
| `run.sh` | Comparison script |
| `observed/` | Stock `run.log`, small output files, and patched logs |
| `fix.diff` | Patch for `rustar-aligner` `32fbbc1` after `../patches/ALL-rustar.diff` (`patch -p1`) |
| `case.bin` | Decoded fuzz seed (`c423903`) |
| `evidence/` | Variant archive (`experiment_inputs.tgz`) and cluster logs |
| `meta.json` | Structured witness metadata |
