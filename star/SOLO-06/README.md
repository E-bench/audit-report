# SOLO-06 — Unrequested Solo.out/Gene/ Directory Emitted by rustar Under --soloFeatures SJ

Whenever `--soloFeatures SJ` is invoked without `Gene` or `GeneFull`, `rustar-aligner` (`32fbbc1`) writes a complete `Solo.out/Gene/` output tree (`Features.stats`, `Summary.csv`, `UMIperCellSorted.txt`, `raw/`, plus `filtered/` whenever a cell is called) alongside `Solo.out/SJ/`. STAR 2.7.11b writes `Solo.out/SJ/` and `Barcodes.stats` alone. No `Gene/` directory appears. Absent from the 119-witness formal baseline (and `DATAPOINTS.md`, though noticed earlier during fuzzing), this unrequested directory is a `rustar-aligner` bug. Only splice-junction tables belong there.

Witness input `c441737` (also reproduced in `c446569`) simultaneously triggers [`ALN-01`](../ALN-01/) and [`SOLO-04`](../SOLO-04/). Consequently, testing [`fix.diff`](fix.diff) standalone on `rustar-aligner` `32fbbc1` across all 107 witnesses (see [`../dedup/`](../dedup/)) removes `Solo.out/Gene/` yet leaves [`SOLO-04`](../SOLO-04/)'s `SJ` count difference intact until both patches are combined.

## Fallback Feature Construction vs. Requested Outputs

Comparing feature initialization in both aligners reveals how the fallback leaks to disk:

- STAR reads `--soloFeatures` verbatim from the command line in `source/ParametersSolo.cpp` (L207–221) and allocates and writes one `SoloFeature` per requested entry in `source/Solo.cpp` (L16–18, L81–82).
- `rustar-aligner` parses `ctx.features` in `src/solo/mod.rs` (L1593–1606) using `SoloFeature::from_str` (`src/solo/gene.rs` L63–70), which recognizes only `Gene` and `GeneFull`. When neither is present on the command line, `ctx.features` defaults to `vec![SoloFeature::Gene]`, and the output loop in `src/solo/count.rs` (L1605–1609) unconditionally serializes a directory for every element of `ctx.features`.

## Experimental Checks and Patch Verification

Probes across analyzed reproducers (`../results/analysed_reproducers.tsv`; build conventions in [`../METHODS.md`](../METHODS.md)) confirm the exact boundary of the bug:

- Running `--soloFeatures SJ` alone on `c463737` with or without UMI filtering (`B4`, `B5` in `exp_base.txt`), as well as on `A0`–`A3`, consistently reports `Only in rustar/Solo.out: Gene`. Passing `--soloFeatures Gene SJ` (`c463737`, `A4`) produces no spurious directory.
- Testing `--soloFeatures Velocyto` by itself (`B6`) causes STAR to segfault (exit `139`) while `rustar-aligner` exits cleanly with `"Velocyto requires Gene"` (`src/params/mod.rs` L2434); dual-error runs are not counted as divergences.
- Applying [`fix.diff`](fix.diff) still collapses an unrequested fallback feature internally when `readInfo` is needed, while suppressing disk output for features absent from `--soloFeatures`. With [`fix.diff`](fix.diff), `Gene/` disappears on both `c441737` and `c446569`; pairing it with [`SOLO-04`](../SOLO-04/) (`cmp_O1O7.txt`, `cmp_ALL.txt`) makes `c441737` match STAR identically without affecting any other cell.

Every production run requesting `--soloFeatures SJ` alone hits this bug, paying unnecessary gene-counting overhead and leaving behind a `Gene/` folder easily mistaken for requested output. Either merge [`fix.diff`](fix.diff) or allocate the internal `Gene` recorder solely when `Velocyto` or `CB`/`UB` SAM tags depend on it.

## Observed Diff and Build Table

`observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
Only in out/rustar/Solo.out: Gene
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
> 1 5 1
> 2 5 1
diff -r out/star/Solo.out/SJ/Summary.csv out/rustar/Solo.out/SJ/Summary.csv
3c3
< Sequencing Saturation,1
---
> Sequencing Saturation,0
```

| STAR build | rustar build | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Solo.out/Gene/Features.stats`, `Summary.csv`, `UMIperCellSorted.txt`, `filtered/barcodes.tsv`, `filtered/features.tsv`, plus 7 more files |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Builds: `_ref` unmodified; `rustar_ALLRS` with the initial 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 rustar patches; `STAR_fix2` with all 13 STAR fixes. Runtime logs, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate record order, and dual failures are ignored.

## Running and Files

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `./run.sh` populates `out/star/` and `out/rustar/`.

| Path | Contents |
|---|---|
| `annotation.gtf`, `genome.fa` | Annotation GTF and reference FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI reads, cDNA reads, and whitelist |
| `run.sh` | Harness runner |
| `observed/` | Unmodified `run.log`, small output files, and patched logs |
| `fix.diff` | Patch for `rustar-aligner` `32fbbc1` (`patch -p1`) |
| `case.bin` | Binary fuzz input |
| `evidence/` | Cluster comparison logs (`exp_base.txt`, `cmp_O1O7.txt`, `cmp_ALL.txt`) |
| `meta.json` | Structured metadata |
