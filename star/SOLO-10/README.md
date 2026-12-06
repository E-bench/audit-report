# SOLO-10 — Explicit Zero Entries in STAR UniqueAndMult Matrices vs. `1e-9` Pruning in rustar

Matched to **`Y13-2`** in the 119-witness formal baseline, this output difference occurs under `--soloMultiMappers PropUnique` or `EM`—the two estimators capable of assigning a candidate gene an exact weight of `0`. STAR 2.7.11b writes a MatrixMarket line (and increments the header's non-zero entry count) for every candidate gene touched by a cell's multi-gene UMIs, even when that gene's computed weight equals `0`. Meanwhile, `rustar-aligner` (`32fbbc1`) drops entries at or below `1e-9`. Non-zero values match. Row counts differ.

With unmodified binaries, witness `c428878` also diverges because of earlier alignment bugs (`Y4-1` chief among them). Once the initial 43 patches (`../patches/ALL-rustar.diff`, build `rustar_ALLRS`) are applied, only `Solo.out/Gene/raw/UniqueAndMult-PropUnique.mtx` differs. Out of 83 second-round reproducer cells (`cells.txt`, `../results/analysed_reproducers.tsv`; see [`../METHODS.md`](../METHODS.md)), 24 involve `SOLO-10`. Built standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) eliminates this witness's difference.

## Sparse Matrix Serialization in Both Aligners

In witness `c428878` (`--soloMultiMappers PropUnique`), cell 10 holds one read mapping uniquely to `G11` (row 4) and a second read mapping across `G11` and `G12` (row 5). Because `G11` carries all unique support, `PropUnique` assigns 100% of the multi-gene UMI to `G11` and `0` to `G12`, yielding `Gene/raw/UniqueAndMult-PropUnique.mtx`:

```
STAR                 rustar_ALLRS (43 patches)
8 12 2               8 12 1
4 10 2               4 10 2
5 10 0
```

Tracing matrix emission explains why STAR emits `5 10 0`:

- In STAR's `source/SoloFeature_collapseUMIall.cpp`, `genesM` accumulates every gene appearing in any multi-gene UMI of the cell (L345–358), and L512–532 writes one `countMatMult` entry per `genesM` member regardless of magnitude. During output in `source/SoloFeature_outputResults.cpp` (L181–223), unique and multi-gene entries merge by gene (`g1 > g2` emits the multi-gene share alone at L205–206; `g1 == g2` emits `c1 + c2` at L213) without checking for zero, incrementing `nCellGeneEntries` at L221 for the header at L234.
- In `rustar-aligner`'s `src/solo/count.rs` (L993–996 at `32fbbc1`; L1037–1040 with `ALL-rustar.diff`), the `flush` closure of `build_multi_matrices` filters entries through `counts.into_iter().filter(|&(_, v)| v > 1e-9)`.

## Experimental Variants (`cP2a`–`cP2e`, `cP3c`, `cP3d`) and Patch Details

Probes in `evidence/experiment_inputs.tgz` (`sum_xa0.txt`, `sum_xallp8.txt`) confirm which estimators can produce zero-valued entries:

| Variant | Configuration | STAR | `rustar_ALLRS` | `rustar` + `SOLO-09`..`16` |
|---|---|---|---|---|
| `cP2a` | `c428878` (`PropUnique`) | `G11`: 2, `G12`: 0 | `G11`: 2 | matches STAR |
| `cP2b` | `Uniform` | `G11`: 1.5, `G12`: 0.5 | same | same |
| `cP2c` | `Rescue` | `G11`: 1.75, `G12`: 0.25 | same | same |
| `cP2d` | Move unique read to another cell (zero unique support) | `G11`: 0.5, `G12`: 0.5 | same | same |
| `cP2e` | Assign distinct UMI to unique read | `G11`: 2, `G12`: 0 | `G11`: 2 | matches STAR |
| `cP3d` | `PropUnique`, unique count `2` | `G11`: 3, `G18`: 0 | `G11`: 3 | matches STAR |
| `cP3c` | `EM`, unique count `2` | `G11`: 3, `G18`: 0 | `G11`: 3 | matches STAR (requires [`SOLO-11`](../SOLO-11/) too) |

Neither `Uniform` (`cP2b`) nor `Rescue` (`cP2c`) ever assigns zero to a candidate gene, and `PropUnique` falls back to uniform weights when unique counts are absent (`cP2d`). Standalone baseline reproducer `Y13-2/` drops from 1 differing entry under the 43 patches to 0 under `SOLO-09`–`SOLO-16` (`known_A0.txt`, `known_ALLP8.txt`).

Applying [`fix.diff`](fix.diff) (atop `32fbbc1 + ../patches/ALL-rustar.diff`) removes the `v > 1e-9` filter so every gene with unique counts or membership in a multi-gene UMI set receives a line. Genes carrying unique counts exclusively are formatted as integers matching STAR (`c1`, `SoloFeature_outputResults.cpp` L203—only observable above `999,999` UMIs where 6-digit float formatting switches to scientific notation). By itself, `SOLO-10` does not align `EM` cases (`c459075`, `c463386`), where `rustar-aligner`'s tighter EM iteration leaves `8.62584e-08` or sub-`1e-9` residuals instead of STAR's exact `0`; those require [`SOLO-11`](../SOLO-11/). Downstream sparse-matrix loaders ignore explicit zeros, so only file sizes, header entry counts, and byte-exact comparisons notice.

## Build Outcomes and `observed/run.log` Excerpt

| STAR build | rustar build | Comparison outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Aligned.out.sam` (only STAR 5, only rustar 2); `Log.final.out` (`% of reads unmapped: too short`: 0.00% vs 50.00%, ...); `Solo.out/Gene/Features.stats`, `Summary.csv`, `raw/UniqueAndMult-PropUnique.mtx`, plus 1 more file |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/Gene/raw/UniqueAndMult-PropUnique.mtx` |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Here `_ref` is stock, `rustar_ALLRS` includes 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 rustar patches, and `STAR_fix2` includes all 13 STAR fixes (logs, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate order, and dual failures omitted).

First 40 lines of `observed/run.log`:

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
7,11c7,11
<                                         yesWLmatch              2
<                                 yessubWLmatchExact              2
<                        yessubWLmatch_UniqueFeature              1
<                                    yesCellBarcodes              1
<                                            yesUMIs              1
---
>                                         yesWLmatch              1
>                                 yessubWLmatchExact              1
>                        yessubWLmatch_UniqueFeature              0
>                                    yesCellBarcodes              0
>                                            yesUMIs              0
diff -r out/star/Solo.out/Gene/raw/matrix.mtx out/rustar/Solo.out/Gene/raw/matrix.mtx
3,4c3
< 8 12 1
< 4 10 1
---
> 8 12 0
diff -r out/star/Solo.out/Gene/raw/UniqueAndMult-PropUnique.mtx out/rustar/Solo.out/Gene/raw/UniqueAndMult-PropUnique.mtx
4,5c4,5
< 4 10 2
< 5 10 0
---
> 4 10 0.5
> 5 10 0.5
diff -r out/star/Solo.out/Gene/Summary.csv out/rustar/Solo.out/Gene/Summary.csv
3c3
< Sequencing Saturation,0
---
> Sequencing Saturation,-nan
6,9c6,9
```

## Running the Witness and Bundle Layout

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Executing `./run.sh` builds indices and writes `out/star/` and `out/rustar/`.

| Entry | Contents |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF and genome FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI reads, cDNA reads, and whitelist |
| `run.sh` | Comparison runner |
| `observed/` | Stock `run.log`, small output files, and patched logs |
| `fix.diff` | `rustar-aligner` patch atop `32fbbc1 + ../patches/ALL-rustar.diff` (`patch -p1`) |
| `case.bin` | Binary fuzz input (`c428878`) |
| `evidence/` | Experiment inputs (`experiment_inputs.tgz`) and cluster logs |
| `meta.json` | Structured metadata |
