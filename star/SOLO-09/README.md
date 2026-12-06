# SOLO-09 — Gene Intersection vs. Set Union Across Multi-Gene Reads Sharing One UMI

Recorded in the 119-witness formal baseline as **`Y13-1`**, this discrepancy governs how `--soloMultiMappers` (`Uniform`, `Rescue`, `PropUnique`, or `EM`) aggregates multiple multi-gene reads carrying an identical `(cell, UMI)`. STAR 2.7.11b retains only genes present on **every** read of that UMI—an explicit design choice noted in STAR's source comment `"find intersection of genes from each read"`—and drops the UMI altogether if those reads share zero common genes. `rustar-aligner` (`32fbbc1`) instead takes the union of candidate genes across all reads of the UMI. Empty intersections never occur there.

On unmodified binaries, witness input `c409841` also diverges due to earlier alignment differences (`Y4-1` foremost). Once the initial 43 patches (`../patches/ALL-rustar.diff`, build `rustar_ALLRS`) resolve those alignment differences, `Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx` isolates this multi-gene aggregation gap cleanly. Across the 83 analyzed STARsolo reproducers (`cells.txt`, `../results/analysed_reproducers.tsv`; see [`../METHODS.md`](../METHODS.md)), 19 cases trigger `SOLO-09`. Built standalone on `rustar-aligner` `32fbbc1 + ALL-rustar.diff` and evaluated across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes the difference; [`SOLO-16`](../SOLO-16/)'s patch also removes it because `SOLO-16` rewrites the same routine.

## Intersection Logic in STAR vs. `BTreeSet::extend` in rustar

In `source/SoloFeature_collapseUMIall.cpp` (L295–341), STAR sorts a cell's multi-gene records by `(UMI, read, gene)` at L295, counts distinct reads `nRumi` for each UMI (L319–323), and tallies `geneReadCount[g]` per candidate gene (L325–326). Only genes satisfying `geneReadCount == nRumi` enter the UMI's gene list (L328–341). Empty intersections are still stored, contributing zero weight during `Uniform`, `Rescue`, `PropUnique`, or `EM` redistribution (L361–367, L385–397, L417–430, L474–484). Conversely, `src/solo/count.rs` in `rustar-aligner` (L957–978 at `32fbbc1`; L996–1016 after `ALL-rustar.diff`) merges gene sets inside `build_multi_matrices`'s `cell_molecules` closure via `BTreeSet::extend`.

Concrete reproducer outcomes illustrate all three resulting shapes:

- Partial overlap (`c430873`, `--soloMultiMappers Uniform`): reads `r2` and `r3` share barcode and UMI, with `r2` mapping to two loci (`G11`, `G19`) and `r3` mapping to three loci (`G18`, `G11`, plus one intergenic locus). Within `Gene/raw/UniqueAndMult-Uniform.mtx`, STAR assigns `1` to `G11` (row 4) and omits `G18` (row 7) and `G19` (row 8); `rustar_ALLRS` assigns `0.333333` to all three rows.
- Disjoint gene sets (`c409441`, `c459476`, `c463515`, `c463579`, `c463625`, plus `Gene/` in `c459598`): STAR emits zero entries for the cell, whereas `rustar_ALLRS` writes 4 to 7 fractional entries of `1/n`.
- Coexisting unique-gene support (`c459131` with `6 5 1` vs `6 5 2`, and `c463468` with `10 5 1` vs `10 5 2`): STAR preserves the unique-gene count while dropping the disjoint multi-gene molecule.

## Perturbation Suite (`cP1a`–`cP1i`) and Patch Behavior

Constructed inputs in `evidence/experiment_inputs.tgz` (`evidence/cluster_logs/sum_xa0.txt` and `sum_xallp8.txt`) verify UMI sharing and method independence against `rustar_ALLRS`:

| Variant | Setup | STAR | `rustar_ALLRS` (43 patches) | `rustar` + `SOLO-09`..`16` |
|---|---|---|---|---|
| `cP1a` | `c430873` (`Uniform`) | `G11`: 1 | `G11`, `G18`, `G19`: 0.333333 each | matches STAR |
| `cP1b` | Give `r3` a separate UMI (two molecules) | `G11`: 1, `G18`: 0.5, `G19`: 0.5 | same | same |
| `cP1c` | Switch to `Rescue` | `G11`: 1 | three genes: 0.333333 each | matches STAR |
| `cP1d` | Switch to `PropUnique` | `G11`: 1 | three genes: 0.333333 each | matches STAR |
| `cP1e` | Switch to `EM` | `G11`: 1 | three genes: 0.333333 each | matches STAR |
| `cP1f` | `c409441` without UMI filter (`Rescue`; `Gene` `{G5,G18}` & `{G12,G13}`; `GeneFull` `{G5,G6,G18}` & `{G12,G13}`) | no entry | `Gene`: 4 entries of 0.25; `GeneFull`: 5 entries of 0.2 | matches STAR |
| `cP1g` | `cP1f` with distinct UMI on `r1` | each read split across its own genes | same | same |
| `cP1h` | `cP1a` plus duplicate `r2` on same UMI | `G11`: 1 | three genes: 0.333333 each | matches STAR |
| `cP1i` | Move duplicate `r2` into a second cell | cell 2: `G11` 0.5, `G19` 0.5; cell 1: `G11` 1 | cell 1: three genes 0.333333 | matches STAR |

Splitting the shared UMI (`cP1b`, `cP1g`) eliminates the discrepancy immediately, while `cP1c`–`cP1e` show identical behavior across every multi-mapper estimator. Running standalone baseline reproducer `Y13-1/` yields 3 differing entries under `rustar_ALLRS` and 0 with `SOLO-09`–`SOLO-16` (`evidence/cluster_logs/known_A0.txt`, `known_ALLP8.txt`).

Patch [`fix.diff`](fix.diff) (applied atop `32fbbc1 + ../patches/ALL-rustar.diff`, verified via single-patch and leave-one-out builds in the main README) counts distinct reads and per-gene hits per UMI, intersects candidate genes across reads, discards empty sets, and iterates UMIs in ascending order. On biological datasets, PCR duplicates from paralogous gene families frequently hit slightly different paralog subsets, affecting `UniqueAndMult-*.mtx` under every `--soloMultiMappers` mode.

## Build Matrix and First 40 Lines of `observed/run.log`

| STAR build | rustar build | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Aligned.out.sam` (only STAR 7, only rustar 2); `Log.final.out` (`% of reads mapped to multiple loci`: 100.00% vs 50.00%, ...); `Solo.out/Gene/Features.stats`, `Summary.csv`, `UMIperCellSorted.txt`, plus 7 more files |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx` |
| `STAR_ref` | `rustar_ALL2` | same, aside from `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | same, aside from `-nan%` in `Log.final.out` (`Y10-2`) |

Builds: `_ref` stock; `rustar_ALLRS` with 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 rustar patches; `STAR_fix2` with all 13 STAR patches (logs, `@PG`/`@CO`, `-nan%`, mate order, and dual failures excluded).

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
<                                       MultiFeature              2
<                        subMultiFeatureMultiGenomic              2
---
>                                       MultiFeature              0
>                        subMultiFeatureMultiGenomic              0
7,11c7,11
<                                         yesWLmatch              2
<                                 yessubWLmatchExact              2
<                        yessubWLmatch_UniqueFeature              0
<                                    yesCellBarcodes              0
<                                            yesUMIs              0
---
>                                         yesWLmatch              1
>                                 yessubWLmatchExact              1
>                        yessubWLmatch_UniqueFeature              1
>                                    yesCellBarcodes              1
>                                            yesUMIs              1
Only in out/rustar/Solo.out/Gene: filtered
diff -r out/star/Solo.out/Gene/raw/matrix.mtx out/rustar/Solo.out/Gene/raw/matrix.mtx
3c3,4
< 8 12 0
---
> 8 12 1
> 7 10 1
diff -r out/star/Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx out/rustar/Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx
4c4
< 4 10 1
---
> 7 10 1
diff -r out/star/Solo.out/Gene/Summary.csv out/rustar/Solo.out/Gene/Summary.csv
```

## Local Execution and Files

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Running `./run.sh` writes `out/star/` and `out/rustar/` in seconds.

| File | Purpose |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF and genome sequence |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI FASTQ, cDNA FASTQ, and whitelist |
| `run.sh` | Harness runner |
| `observed/` | Stock `run.log`, small outputs, and patched logs |
| `fix.diff` | Patch for `rustar-aligner` `32fbbc1` atop `../patches/ALL-rustar.diff` (`patch -p1`) |
| `case.bin` | Decoded fuzz input (`c409841`) |
| `evidence/` | Variant archive (`experiment_inputs.tgz`) and cluster logs |
| `meta.json` | Structured witness record |
