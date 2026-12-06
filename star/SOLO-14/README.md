# SOLO-14 — Filtered UMI Clearing and Post-Filter Correction in `readInfo` Propagate into Velocyto Matrices

Underlying mechanism **`Y13-5`** in the 119-witness formal baseline previously documented how `MultiGeneUMI` filtering sets rejected reads' SAM tags to `UB:Z:-` in STAR 2.7.11b while `rustar-aligner` (`32fbbc1`) preserves the raw or unfiltered-corrected UMI. Here that same `readInfo` divergence surfaces inside `--soloFeatures Gene Velocyto` (a feature combination absent from the 119-witness baseline). Because Velocyto runs no barcode or UMI deduplication pass of its own—pulling `(cell, UMI)` straight from Gene `readInfo`, skipping undefined entries, and intersecting transcript sets per `(cell, UMI)`—its `spliced`, `unspliced`, and `ambiguous` matrices diverge even when Gene matrices match identically.

Unmodified runs on witness `c423740` also differ due to earlier alignment bugs (`Y4-1` chief among them). Once the first 43 patches (`../patches/ALL-rustar.diff`, build `rustar_ALLRS`) are applied, all remaining differences sit inside `Solo.out/Velocyto/`. Out of 83 second-round STARsolo reproducers (`cells.txt`, `../results/analysed_reproducers.tsv`; see [`../METHODS.md`](../METHODS.md)), 25 hit `SOLO-14` under `--soloUMIfiltering MultiGeneUMI` (any `--soloUMIdedup` except `NoDedup`) or `MultiGeneUMI_CR` (with `1MM_CR`). Tested standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) eliminates this witness's difference.

## Three Ways `readInfo` Alters Velocyto Molecules

Across analyzed reproducers, stale `readInfo` UMIs distort Velocyto counts in three distinct directions while leaving `Gene/` matrices identical:

1. Extra molecules in `rustar-aligner` (`c423242`): read `r2` (unique locus in `G11`) and read `r3` (multi-mapper hitting single gene `G12`) share barcode and UMI with 1 read apiece, so `MultiGeneUMI` removes both. STAR overwrites both `readInfo` UMIs with `-1` and skips `r2` in Velocyto (`spliced.mtx` holds 1 entry), whereas `rustar_ALLRS` retains `r2`'s UMI and writes an extra `4 10 1` entry.
2. Missing molecules in `rustar-aligner` (`c422144`, `c393540`): exonic reads `r0` (`G19`) and `r2` (`G12`) share barcode and UMI with purely intronic read `r1` (unassigned in `Gene`). Filtering clears `r0` and `r2` to `-1` in STAR, leaving `r1` alone to contribute `unspliced 1` for `G19`. In `rustar_ALLRS`, all three reads stay grouped under one `(cell, UMI)` whose transcript intersection is empty, producing zero counts.
3. Shifted counts on active genes: in `c394432`, `G11` `spliced` is `1` in STAR versus `2` in `rustar_ALLRS` (mechanism 1). In `c427885`, filtered single-read `r2` (`G19`) shares its UMI with two `G11` reads, so STAR drops `r2` (`spliced 2` on `G11`) while `rustar_ALLRS` intersects `r2` and empties that molecule (`spliced 1`). Meanwhile, in `c408740`, one of two intronic `G5` UMIs collides with filtered `G11` and `G19` reads (`unspliced 2` in STAR vs `1` in `rustar_ALLRS`). Summary statistics shift too. Both `Velocyto/Features.stats` (`yesUMIs`, `yesCellBarcodes`), `Summary.csv` (`Sequencing Saturation` `-nan` vs `-inf`), and the `raw/` and `filtered/` matrices change.

## Source Implementation on Both Sides

Comparing `collapseUMIall` and `build_matrix_body` pinpoints both halves of the mechanism:

- Within STAR's `source/SoloFeature_collapseUMIall.cpp`, L115–120 excludes `(UMI, gene)` pairs killed by `MultiGeneUMI` while building each gene's UMI array and overwrites their read UMIs with `(uintUMI)-1` (except under `NoDedup`). Lines 190–199 then map surviving `readInfo` UMIs through `umiCorrected[iG]`, which was computed solely over surviving UMIs. Under `MultiGeneUMI_CR` (L250–268), each read's within-gene corrected UMI survives only if present in `geneUmiHash[iG]`; otherwise it becomes `-1`. Downstream, `source/SoloFeature_countVelocyto.cpp` skips reads with undefined cell or UMI (L33–38), intersects transcripts per `(cell, UMI)` (L43–77), and counts non-empty single-gene intersections (L97–136).
- Within `rustar-aligner`'s `src/solo/count.rs` (L617–643 at `32fbbc1`; L644–671 with `ALL-rustar.diff`), `build_matrix_body` constructs `per_gene` from unfiltered `umi_genes`, builds correction maps on that unfiltered set, and assigns every read `corrections...unwrap_or(r.umi)`. Although `count_velocyto` (L2159–2223 at `32fbbc1`; L2250–2314 with `ALL-rustar.diff`) ports `countVelocyto` faithfully, its input UMIs differ.

## Perturbation Suite (`cP6a`–`cP6l`) and Patch Mechanics

Twelve experiments in `evidence/experiment_inputs.tgz` (`sum_xa0.txt`, `sum_xallp8.txt`) exercise both `-1` clearing and post-filter 1MM correction:

| Variant | Scenario | STAR Velocyto | `rustar_ALLRS` | `rustar` + `SOLO-09`..`16` |
|---|---|---|---|---|
| `cP6a` | `c423242` (`MultiGeneUMI`, `1MM_All`) | `G11` in cell 2 | `G11` in cells 2 & 10 | matches STAR |
| `cP6b` | Omit `--soloUMIfiltering` | `G11` in cells 2 & 10 | same | same |
| `cP6c` | Give `r3` a different UMI | `G11` in cells 2 & 10 | same | same |
| `cP6e` | `--soloUMIdedup Exact` | `G11` in cell 2 | cells 2 & 10 | matches STAR |
| `cP6f` | `--soloUMIdedup 1MM_Directional` | `G11` in cell 2 | cells 2 & 10 | matches STAR |
| `cP6d` | `--soloUMIdedup NoDedup` (STAR leaves reads unmarked) | `G11` in cells 2 & 10 | same (Gene differs via [`SOLO-13`](../SOLO-13/)) | matches STAR |
| `cP6g` | `c422144` (intronic `r1` + filtered exonic reads) | `G19` unspliced: 1 | nothing | matches STAR |
| `cP6h` | `c419978` (`MultiGeneUMI_CR` + `1MM_CR`, `G11` & `G12` 1 read each) | nothing | `G11` in cell 10 | matches STAR |
| `cP6i` | `cP6h` with distinct UMI on `r2` | `G11` in cell 10 | same | same |
| `cP6j` | `cP6h` switched to `MultiGeneUMI` + default dedup | nothing | `G11` in cell 10 | matches STAR |
| `cP6k` | `G6`: `U1` (2 reads) + 1-MM `U2` (1 read); `G11`: `U1` (3 reads); `MultiGeneUMI` | `G6`: 1, `G11`: 1 | nothing | matches STAR |
| `cP6l` | `cP6k` without UMI filter | nothing | nothing | same |

Probe `cP6k` isolates post-filter UMI correction: `MultiGeneUMI` deletes `U1` from `G6` (2 reads vs 3 on `G11`), leaving `U2` uncollapsed in STAR as its own `G6` molecule while `G11` keeps `U1`. Unfiltered correction in `rustar_ALLRS` collapses `U2 -> U1` inside `G6`, merges all six reads onto `(cell, U1)`, and yields an empty `{G6, G11}` transcript intersection (matching unfiltered `cP6l`). Standalone `Y13-5/` sorted-BAM `UB` tags drop from 5 differing reads under 43 patches to 0 under `SOLO-09`–`SOLO-16` (`known_A0.txt`, `known_ALLP8.txt`).

Patch [`fix.diff`](fix.diff) builds `per_gene` from surviving UMIs under `MultiGeneUMI` (when not `NoDedup`) and sets filtered reads to `u64::MAX` (already skipped by `count_velocyto` and printed as `UB:Z:-` in `src/io/sam.rs`); under `MultiGeneUMI_CR`, a new `multi_gene_umi_cr_winners` helper exposes surviving `(corrected UMI, gene)` pairs and marks losing reads `u64::MAX` (`MultiGeneUMI_All` remains untouched as an intentional divergence). Every real-world CellRanger-style `--soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR` Velocyto or BAM-tagging run is affected.

## Build Table and `observed/run.log` Excerpt

| STAR build | rustar build | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Aligned.out.sam` (only STAR 4, only rustar 2); `Log.final.out` (`% of reads unmapped: too short`: 0.00% vs 33.33%, ...); `Solo.out/Gene/Features.stats`, `Summary.csv`, `filtered/matrix.mtx`, plus 8 more files |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/Velocyto/Features.stats`, `Summary.csv`, `filtered/ambiguous.mtx`, `filtered/spliced.mtx`, `filtered/unspliced.mtx`, plus 3 more files |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Builds: `_ref` stock; `rustar_ALLRS` with 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 rustar patches; `STAR_fix2` with all 13 STAR fixes (logs, `@PG`/`@CO`, `-nan%`, mate order, and dual failures omitted).

First 40 lines of `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
diff -r out/star/Solo.out/Gene/Features.stats out/rustar/Solo.out/Gene/Features.stats
1,2c1,2
<                                         noUnmapped              0
<                                        noNoFeature              0
---
>                                         noUnmapped              1
>                                        noNoFeature              1
7,9c7,9
<                                         yesWLmatch              3
<                                 yessubWLmatchExact              2
<                        yessubWLmatch_UniqueFeature              3
---
>                                         yesWLmatch              1
>                                 yessubWLmatchExact              1
>                        yessubWLmatch_UniqueFeature              1
diff -r out/star/Solo.out/Gene/filtered/matrix.mtx out/rustar/Solo.out/Gene/filtered/matrix.mtx
4c4
< 4 1 1
---
> 1 1 1
diff -r out/star/Solo.out/Gene/raw/matrix.mtx out/rustar/Solo.out/Gene/raw/matrix.mtx
4c4
< 4 10 1
---
> 1 10 1
diff -r out/star/Solo.out/Gene/raw/UniqueAndMult-EM.mtx out/rustar/Solo.out/Gene/raw/UniqueAndMult-EM.mtx
4c4
< 4 10 1
---
> 1 10 1
diff -r out/star/Solo.out/Gene/Summary.csv out/rustar/Solo.out/Gene/Summary.csv
3c3
< Sequencing Saturation,0.666667
---
> Sequencing Saturation,0
6,9c6,9
```

## Reproduction and Bundle Files

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Running `./run.sh` generates `out/star/` and `out/rustar/` in seconds.

| Path | Contents |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference annotation and genome FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI reads, cDNA reads, and whitelist |
| `run.sh` | Automated runner |
| `observed/` | Stock `run.log`, small output files, and patched logs |
| `fix.diff` | Patch for `rustar-aligner` `32fbbc1` atop `../patches/ALL-rustar.diff` (`patch -p1`) |
| `case.bin` | Decoded fuzz input (`c423740`) |
| `evidence/` | Variant archive (`experiment_inputs.tgz`) and cluster logs |
| `meta.json` | Structured witness metadata |
