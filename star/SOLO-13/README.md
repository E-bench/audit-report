# SOLO-13 — `NoDedup` Bypasses `MultiGeneUMI` Filtering in STAR While rustar Filters Prior to Counting

Cataloged as **`Y13-4`** in the 119-witness formal baseline, `--soloUMIdedup NoDedup` combined with `--soloUMIfiltering MultiGeneUMI` exposes an internal inconsistency in STAR 2.7.11b that `rustar-aligner` (`32fbbc1`) did not replicate. Before running its `MultiGeneUMI` filter loop, STAR snapshots each gene's raw read count `nR0` and later writes `nR0` directly into the `NoDedup` matrix slot. Filtering therefore leaves `NoDedup` counts untouched. Meanwhile, `rustar-aligner` filters multi-gene UMIs ahead of `dedup_count` under every deduplication mode—affecting `Gene`, `GeneFull`, and (once [`SOLO-04`](../SOLO-04/) in `ALL-rustar.diff` added junction filtering) `SJ` as well.

Whether STAR's pre-filter snapshot was deliberate or accidental remains a question for STAR's author. On unmodified binaries, witness `c431013` also diverges through earlier alignment bugs (`Y4-1` foremost); applying the first 43 patches (`../patches/ALL-rustar.diff`, build `rustar_ALLRS`) isolates `Solo.out/GeneFull/` differences cleanly. Five of the 83 second-round STARsolo cases (`cells.txt`, `../results/analysed_reproducers.tsv`; see [`../METHODS.md`](../METHODS.md)) hit `SOLO-13`. Built standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes this witness's difference completely.

## Pre-Filter `nR0` Snapshot vs. Pre-Count Filtering

Tracing `source/SoloFeature_collapseUMIall.cpp` in STAR (shared by `SJ` via `SoloFeature_processRecords.cpp`) shows why `NoDedup` ignores `MultiGeneUMI`:

1. Line 106 records `nR0`—the gene's raw read count—before any UMI filtering executes.
2. Lines 115–120 omit filtered UMIs while constructing the deduplication array and even skip marking read records under `NoDedup` (`if (typeMain != NoDedup) rGU1[iR] = -1`).
3. At L152–153, STAR assigns `if (pSolo.umiDedup.yes.NoDedup) countCellGeneUMI[...NoDedup] = nR0;`, bypassing the filtered UMI array that `Exact`, `1MM_CR`, `Directional`, and `1MM_All` consult at L155–175.

Conversely, `src/solo/count.rs` in `rustar-aligner` (L597–613 at `32fbbc1`; L624–640 with `ALL-rustar.diff`) invokes `filter_multi_gene_umi(genes, filtering)` inside `build_matrix_body` prior to `dedup_count` regardless of mode, and `ALL-rustar.diff` mirrors that call inside `build_sj_matrix` (L2172–2176).

In `c429003` (`--soloFeatures Gene GeneFull --soloMultiMappers PropUnique --soloUMIdedup NoDedup --soloUMIfiltering MultiGeneUMI`), reads `r0` (`G13`, 1 read) and `r1` (`G12`, 1 read) share barcode and UMI under `GeneFull`. STAR writes `5 5 1` and `6 5 1` in `GeneFull/raw/matrix.mtx`, `yesCellBarcodes 1` and `yesUMIs 2` in `Features.stats`, and 4 rows in `UniqueAndMult-PropUnique.mtx`; `rustar_ALLRS` writes zero matrix rows, `0, 0` in `Features.stats`, and only 2 multi-gene rows. Across `c408257`, `c414268`, and `c415575`, the same drop hits `Gene/`, cascading into `Summary.csv`, `UMIperCellSorted.txt`, `Gene/filtered/`, and `Velocyto/filtered/`. Cell calling shifts accordingly. Raw tallies drop everywhere.

## Experimental Matrix (`cP5a`–`cP5i`) and Patch Scope

Nine controlled probes (`evidence/experiment_inputs.tgz`; `sum_xa0.txt`, `sum_xallp8.txt`) verify deduplication modes and feature types:

| Variant | Setup | STAR | `rustar_ALLRS` | `rustar` + `SOLO-09`..`16` |
|---|---|---|---|---|
| `cP5a` | `c429003` (`GeneFull`, `NoDedup` + `MultiGeneUMI`) | `G12`: 1, `G13`: 1 | no entry | matches STAR |
| `cP5b` | `Exact` replacing `NoDedup` | no entry | same | same |
| `cP5c` | Default `1MM_All` | no entry | same | same |
| `cP5d` | `NoDedup` without `--soloUMIfiltering` | `G12`: 1, `G13`: 1 | same | same |
| `cP5i` | Add second `r0` read on same UMI (`G13` 2 reads, `G12` 1) | `G12`: 1, `G13`: 2 | `G13`: 2 | matches STAR |
| `cP5e` | `SJ`: `c459614` with `NoDedup` + `MultiGeneUMI` (2 junctions) | both junctions: 1 | no entry | matches STAR |
| `cP5f` | `cP5e` with `Exact` | no entry | same | same |
| `cP5g` | `c408257` (`Gene` + `Velocyto`) | `Gene`: 3 entries, 2 cells | 1 entry, 1 cell | matches STAR |
| `cP5h` | `cP5g` with `Exact` | 1 entry | same | same |

Every deduplication mode other than `NoDedup` filters identically in both aligners (`cP5b`, `cP5c`, `cP5f`, `cP5h`), whereas under `NoDedup` STAR preserves minority-gene reads too (`cP5i`). Standalone baseline case `Y13-4/` drops from 4 differing entries under 43 patches to 0 under `SOLO-09`–`SOLO-16` (`known_A0.txt`, `known_ALLP8.txt`).

Patch [`fix.diff`](fix.diff) introduces `nodedup_filtering` to disable UMI filtering during count generation in `build_matrix_body` and `build_sj_matrix` when pairing `NoDedup` with `MultiGeneUMI`, while still passing unique-gene UMIs to the multi-gene pass (matching STAR's `umiGeneMapCount` population in [`SOLO-03`](../SOLO-03/)). Left untouched are `MultiGeneUMI_All` (`rustar-aligner` intentional divergence 1.2 in `DIVERGENCE.md`; probes `cV3`, `cV4` in `sum_za0.txt`) and `MultiGeneUMI_CR` (valid in STAR only alongside `1MM_CR`). Only workflows requesting raw `NoDedup` read tallies together with `MultiGeneUMI` are affected.

## Build Matrix and `observed/run.log` (First 40 Lines)

| STAR build | rustar build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Aligned.out.sam` (only STAR 4, only rustar 2); `Log.final.out` (`% of reads unmapped: too short`: 0.00% vs 33.33%, ...); `Solo.out/Gene/Features.stats`, `Summary.csv`, `raw/UniqueAndMult-Uniform.mtx`, plus 5 more files |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/GeneFull/Features.stats`, `Summary.csv`, `raw/UniqueAndMult-Uniform.mtx`, `raw/matrix.mtx` |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Builds: `_ref` stock; `rustar_ALLRS` with 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 rustar patches; `STAR_fix2` with all 13 STAR fixes (logs, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate order, and dual failures excluded).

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
diff -r out/star/Solo.out/Gene/raw/matrix.mtx out/rustar/Solo.out/Gene/raw/matrix.mtx
4c4
< 6 5 1
---
> 1 5 1
diff -r out/star/Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx out/rustar/Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx
3,6c3,4
< 8 12 3
< 6 5 1
< 4 10 0.5
< 7 10 0.5
---
> 8 12 1
> 1 5 1
diff -r out/star/Solo.out/Gene/Summary.csv out/rustar/Solo.out/Gene/Summary.csv
6,8c6,8
< Reads Mapped to Genome: Unique+Multiple,1
< Reads Mapped to Genome: Unique,0.666667
< Reads Mapped to Gene: Unique+Multiple Gene,0.666667
```

## Running Witness `c431013` and Directory Layout

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Running `./run.sh` completes in seconds and populates `out/star/` and `out/rustar/`.

| Item | Purpose |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF and FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI reads, cDNA reads, and whitelist |
| `run.sh` | Automated comparison runner |
| `observed/` | Baseline `run.log`, small output files, and patched logs |
| `fix.diff` | Patch for `rustar-aligner` `32fbbc1` atop `../patches/ALL-rustar.diff` (`patch -p1`) |
| `case.bin` | Binary fuzz input (`c431013`) |
| `evidence/` | Variant archive (`experiment_inputs.tgz`) and cluster logs |
| `meta.json` | Structured metadata |
