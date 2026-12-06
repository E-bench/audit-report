# SOLO-15 — Skipping Multi-Gene UMIs Matching `1MM_CR`-Corrected Unique-Gene UMIs Under `MultiGeneUMI_CR`

Representing the `MultiGeneUMI_CR` half of **`Y13-6`** in the 119-witness formal baseline, this witness completes the partial port introduced in [`SOLO-03`](../SOLO-03/). Earlier patch [`SOLO-03`](../SOLO-03/) (bundled inside `../patches/ALL-rustar.diff`) forwarded raw unique-gene UMIs to the multi-gene pass for `MultiGeneUMI` and `MultiGeneUMI_All` while explicitly leaving `MultiGeneUMI_CR` uncovered. Under `--soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR` paired with `--soloMultiMappers` (any estimator), STAR 2.7.11b inserts **within-gene `1MM_CR`-corrected** unique-gene UMIs into `umiGeneMapCount` and skips matching multi-gene UMIs. Neither stock `rustar-aligner` (`32fbbc1`) nor `rustar_ALLRS` performs that check.

Witness `c459614` (`--soloMultiMappers Uniform --soloUMIdedup 1MM_CR --soloUMIfiltering MultiGeneUMI_CR`, 1 of the 83 analyzed cases in `cells.txt` and `../results/analysed_reproducers.tsv`) isolates `Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx` once `ALL-rustar.diff` is applied. Unpatched `rustar_ref` also differs on `SJ` via [`SOLO-04`](../SOLO-04/) (and across the wider batch via `Y4-1`). Built standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes this witness's difference. Only `UniqueAndMult` matrices change.

## Corrected vs. Raw UMI Keys in Both Codebases

Within `c459614`, cell 5 holds read `r1` mapping across 14 loci in four genes (rows 1, 4, 9, and 13) plus read `r2` mapping uniquely to row 9's gene with the exact same barcode and UMI. Inside `Gene/raw/UniqueAndMult-Uniform.mtx`, STAR skips `r1` and writes `9 5 1` alone (`13 12 2`), whereas `rustar_ALLRS` distributes `r1` across all four rows (`1 5 0.25`, `4 5 0.25`, `9 5 1.25`, `13 5 0.25`, header `13 12 5`).

Code inspection highlights why `MultiGeneUMI_CR` cannot simply reuse raw UMI keys. Corrected keys govern lookup:

- In STAR's `source/SoloFeature_collapseUMIall.cpp` (L134–148), `MultiGeneUMI_CR` runs `umiArrayCorrect_CR` within each gene that has unique reads and inserts the **corrected** UMI into `umiGeneMapCount` (L144–146). By contrast, `MultiGeneUMI` and `MultiGeneUMI_All` insert raw UMIs (L57–60, L79–82). During the multi-gene pass at L302–317, any UMI matching a key of `umiGeneMapCount` sets `skipUMI`.
- In `rustar-aligner`'s `src/solo/count.rs` after `ALL-rustar.diff`, `collect_umis` is enabled only for `MultiGeneUmi` and `MultiGeneUmiAll` (L540–543) and gathers raw keys from `umi_genes` (L691–695). Stock `32fbbc1` (L957–972) never consulted unique-gene UMIs at all.

## Perturbation Checks (`cP7a`–`cP7e`) and Patch Design

Five variants in `evidence/experiment_inputs.tgz` (`sum_xa0.txt`, `sum_xallp8.txt`) verify both skipping and corrected-key behavior:

| Variant | Configuration | STAR | `rustar_ALLRS` | `rustar` + `SOLO-09`..`16` |
|---|---|---|---|---|
| `cP7a` | `c459614` (`Uniform`, `1MM_CR` + `MultiGeneUMI_CR`) | row 9: 1 | rows 1, 4, 13: 0.25; row 9: 1.25 | matches STAR |
| `cP7b` | Assign separate UMI to `r1` | rows 1, 4, 13: 0.25; row 9: 1.25 | same | same |
| `cP7e` | `EM` replacing `Uniform` | row 9: 1 | row 9: 2 | matches STAR |
| `cP7c` | Row 9 unique reads: `X` (2 reads) + 1-MM `X2` (1 read); multi-gene read carries `X2` (`MultiGeneUMI_CR`) | rows 1, 4, 13: 0.25; row 9: 1.25 | same | same |
| `cP7d` | `cP7c` switched to `MultiGeneUMI` | row 9: 1 | same | same |

Variants `cP7c` and `cP7d` prove that STAR keys `umiGeneMapCount` by corrected UMIs under `MultiGeneUMI_CR`. Because `X2` collapses onto `X` inside row 9, `umiGeneMapCount` holds `{X}` alone and the `X2` multi-gene read is **not** skipped (`cP7c`), whereas raw keys `{X, X2}` under `MultiGeneUMI` skip it (`cP7d`). A naive patch collecting raw UMIs for `_CR` would break `cP7c`.

Patch [`fix.diff`](fix.diff) enables `collect_umis` for `MultiGeneUmiCr` and computes per-gene `1MM_CR`-corrected keys via `corrected_umis_cr` (reusing `cellranger_1mm_map`). Because `multi_gene_umi_cr_counts` already performs that correction, an upstream integration should return the corrected key set directly from `multi_gene_umi_cr_counts` rather than recomputing it. CellRanger-style `--soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR` pipelines with `--soloMultiMappers` hit this path, affecting `UniqueAndMult-*.mtx` exclusively.

## Observed Log and Build Comparison

`observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
diff -r out/star/Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx out/rustar/Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx
3c3
< 13 12 2
---
> 13 12 5
5c5,8
< 9 5 1
---
> 1 5 0.25
> 4 5 0.25
> 9 5 1.25
> 13 5 0.25
diff -r out/star/Solo.out/SJ/Features.stats out/rustar/Solo.out/SJ/Features.stats
10,11c10,11
<                                    yesCellBarcodes              0
<                                            yesUMIs              0
---
>                                    yesCellBarcodes              1
>                                            yesUMIs              2
diff -r out/star/Solo.out/SJ/raw/matrix.mtx out/rustar/Solo.out/SJ/raw/matrix.mtx
3c3,5
< 3 12 0
---
> 3 12 2
> 1 4 1
> 2 4 1
diff -r out/star/Solo.out/SJ/Summary.csv out/rustar/Solo.out/SJ/Summary.csv
3c3
< Sequencing Saturation,1
---
> Sequencing Saturation,0
```

| STAR build | rustar build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx`; `Solo.out/SJ/Features.stats`, `Summary.csv`, `raw/matrix.mtx` |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/Gene/raw/UniqueAndMult-Uniform.mtx` |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Conventions (see [`../METHODS.md`](../METHODS.md)): `_ref` stock; `rustar_ALLRS` with 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 rustar patches; `STAR_fix2` with all 13 STAR patches (logs, `@PG`/`@CO`, `-nan%`, mate order, and dual failures omitted).

## Running Witness `c459614` and Files

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `./run.sh` writes `out/star/` and `out/rustar/`.

| File | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference annotation and FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI FASTQ, cDNA FASTQ, and whitelist |
| `run.sh` | Comparison runner |
| `observed/` | Baseline `run.log`, small output files, and patched logs |
| `fix.diff` | Patch for `rustar-aligner` `32fbbc1` atop `../patches/ALL-rustar.diff` (`patch -p1`) |
| `case.bin` | Binary fuzz input (`c459614`) |
| `evidence/` | Variant inputs (`experiment_inputs.tgz`) and cluster logs |
| `meta.json` | Structured witness metadata |
