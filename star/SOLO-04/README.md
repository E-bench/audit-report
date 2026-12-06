# SOLO-04 — Multi-Gene UMI Filtering Applied to Splice Junctions in STAR vs. Unfiltered SJ Counts in rustar

Requesting `--soloFeatures SJ` (or `Gene SJ`) together with `--soloUMIfiltering MultiGeneUMI` exposes a behavioral split absent from the 119-witness formal baseline (where `Y13-4` through `Y13-6` concern gene matrices only). Whenever a single read spans two or more splice junctions listed in `SJ.out.tab`, STAR 2.7.11b emits one feature record per junction under the same UMI and routes `SJ` through its gene-level UMI collision filter—wiping out both junction counts unless another read breaks the tie. `rustar-aligner` (`32fbbc1`) never passes the filtering flag to its junction builder. Consequently, `rustar-aligner` retains both junction entries.

Whether STAR's behavior makes biological sense is questionable, since one multi-intron read does not represent a cross-gene UMI collision. Even so, `rustar-aligner` diverges from STAR by ignoring `--soloUMIfiltering` on `SJ`. Witness input `c463737` also contains [`ALN-01`](../ALN-01/), while a second reproducer (`c441737`) combines this discrepancy with [`SOLO-06`](../SOLO-06/). Built standalone on `rustar-aligner` `32fbbc1` and tested across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) eliminates this witness's difference completely.

## Junction Record Flow in Both Codebases

In witness `c463737` (cataloged in `../results/analysed_reproducers.tsv`; build conventions in [`../METHODS.md`](../METHODS.md)), one read carrying an exact whitelist barcode spans three introns (`187M558N60M29N39M212N14M`), two of which survive into `SJ.out.tab`. Under unmodified binaries, STAR writes header `2 12 0` with zero rows in `Solo.out/SJ/raw/matrix.mtx`, `yesCellBarcodes 0` and `yesUMIs 0` in `SJ/Features.stats`, and `Sequencing Saturation,1` in `SJ/Summary.csv`. Meanwhile, `rustar-aligner` writes `2 12 2` (`1 2 1` and `2 2 1`), `yesCellBarcodes 1`, `yesUMIs 2`, and `Sequencing Saturation,0`.

Source inspection explains why STAR discards multi-intron UMIs:

- Within STAR, `source/SoloReadFeature_record.cpp` (L248–257) writes a separate record per junction stamped with the read's UMI, and `source/SoloFeature_processRecords.cpp` (L50–55) sends `SJ` through `countCBgeneUMI` and `collapseUMIall` just like `Gene`. Inside `source/SoloFeature_collapseUMIall.cpp` (L57–77), any UMI seen across multiple features has non-maximal features zeroed—and when the maximum read support is `1`, every feature is zeroed and skipped at L116–120. Under `MultiGeneUMI_CR` (L203–238), strict maxima govern and ties vanish everywhere.
- Within `rustar-aligner`, `src/solo/count.rs` (L1906–1915) invokes `build_sj_matrix` without forwarding `filtering`, deduplicating solely per `(cell, junction)` at L2078–2092, whereas gene counting applies the filter at L593–603.

## Controlled Perturbations (B0–B8) and Patch Trade-Offs

Six variants derived from `c463737` (`exp_base.txt`) isolate the interaction between multi-junction reads and UMI filtering modes:

| Variant | Configuration | STAR `SJ` entries | rustar `SJ` entries |
|---|---|---|---|
| `B0` | Original (`MultiGeneUMI`) | none | `J1`: 1, `J2`: 1 |
| `B1` | Omit `--soloUMIfiltering` | `J1`: 1, `J2`: 1 | identical |
| `B3` | Trim read to cross one junction only | `J1`: 1 | identical |
| `B2` | Add second read (same CB & UMI) crossing `J1` only | `J1`: 1 (2 reads beat 1) | `J1`: 1, `J2`: 1 |
| `B8` | `MultiGeneUMI_CR` + `1MM_CR` | none | `J1`: 1, `J2`: 1 |
| `B7` | `MultiGeneUMI_All` | `J1`: 1, `J2`: 1 | identical |

Applying [`fix.diff`](fix.diff) wires both `MultiGeneUMI` and `MultiGeneUMI_CR` into `build_sj_matrix`. Once patched (`cmp_O1O5.txt`, `exp_ALL.txt`), `c463737`, `B0`–`B3`, and `B8` match STAR identically, `c441737` matches aside from [`SOLO-06`](../SOLO-06/), and no other cell shifts. Notice what happens on `B7` (`MultiGeneUMI_All`): patched `rustar-aligner` removes both junction counts while STAR keeps them, because `rustar-aligner`'s intentional divergence 1.2 (making `MultiGeneUMI_All` actually filter) now governs `SJ` too.

Real pipelines using CellRanger-like flags alongside `--soloFeatures Gene SJ` lose junction counts in STAR whenever a molecule crosses multiple splice sites without tie-breaking coverage; gene matrices remain untouched. Maintainers can merge [`fix.diff`](fix.diff) for strict STAR parity or keep `rustar-aligner`'s unfiltered `SJ` matrix and record the design choice in `DIVERGENCE.md`.

## Harness Log and Build Matrix

`observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
diff -r out/star/Solo.out/SJ/Features.stats out/rustar/Solo.out/SJ/Features.stats
10,11c10,11
<                                    yesCellBarcodes              0
<                                            yesUMIs              0
---
>                                    yesCellBarcodes              1
>                                            yesUMIs              2
diff -r out/star/Solo.out/SJ/raw/matrix.mtx out/rustar/Solo.out/SJ/raw/matrix.mtx
3c3,5
< 2 12 0
---
> 2 12 2
> 1 2 1
> 2 2 1
diff -r out/star/Solo.out/SJ/Summary.csv out/rustar/Solo.out/SJ/Summary.csv
3c3
< Sequencing Saturation,1
---
> Sequencing Saturation,0
```

| STAR build | rustar build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Solo.out/SJ/Features.stats`, `Solo.out/SJ/Summary.csv`, `Solo.out/SJ/raw/matrix.mtx` |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Here `_ref` designates stock binaries, `rustar_ALLRS` includes the first 43 rustar patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 rustar patches, and `STAR_fix2` includes all 13 STAR fixes (logs, timings, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate order, and dual failures are not compared).

## Reproducing Locally

Run `./run.sh` to generate `out/star/` and `out/rustar/` in a few seconds:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| File / Directory | Role |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF and genome sequence |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI reads, cDNA reads, and barcode whitelist |
| `run.sh` | Automated index + STARsolo comparison script |
| `observed/` | Baseline `run.log`, small output files, and patched build logs |
| `fix.diff` | `rustar-aligner` `32fbbc1` patch (`patch -p1`) |
| `case.bin` | Fuzzer binary input seed |
| `evidence/` | Variant logs (`exp_base.txt`, `cmp_O1O5.txt`, `exp_ALL.txt`) |
| `meta.json` | Machine-readable metadata |
