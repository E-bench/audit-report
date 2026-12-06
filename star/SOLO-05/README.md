# SOLO-05 — Out-of-Bounds Row 4294967295 in STAR SJ Matrix When binarySearch2 Returns -2

In STAR 2.7.11b, `binarySearch2` returns `-2` rather than `-1` whenever a read crosses a splice junction absent from `SJ.out.tab` whose donor coordinate matches the very last junction start coordinate in `SJ.out.tab`. Cast to `uint32` (`0xFFFFFFFE`) and checked only against `(uint32)-1`, that sentinel survives as a spurious feature and writes row `4294967295` into `Solo.out/SJ/raw/matrix.mtx`. Standard MatrixMarket readers reject the resulting file immediately because row `4294967295` exceeds the matrix header's row dimension. `rustar-aligner` (`32fbbc1`) drops unlisted junctions cleanly.

Not present in the 119-witness formal baseline, this STAR defect appears in witness `c446569` (`--soloFeatures SJ`, accompanied by `--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts` so its `N`-containing barcode matches). Input `c446569` also triggers [`ALN-01`](../ALN-01/) and [`SOLO-06`](../SOLO-06/). Because unpatched `rustar-aligner` emits an extra `Solo.out/Gene/` tree via [`SOLO-06`](../SOLO-06/), building [`fix_star.diff`](fix_star.diff) standalone on STAR 2.7.11b across all 107 witnesses (see [`../dedup/`](../dedup/)) does not clear the full witness diff until `SOLO-06` is also applied.

## Execution and Build Comparison

Launch both aligners through `./run.sh`, writing results to `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| STAR build | rustar build | Comparison summary |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Solo.out/Gene/Features.stats`, `Summary.csv`, `raw/barcodes.tsv`, `raw/features.tsv`, `raw/matrix.mtx`, plus 3 more files |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/SJ/Features.stats`, `Solo.out/SJ/Summary.csv`, `Solo.out/SJ/raw/matrix.mtx` |
| `STAR_ref` | `rustar_ALL2` | differs: `Solo.out/SJ/Features.stats`, `Solo.out/SJ/Summary.csv`, `Solo.out/SJ/raw/matrix.mtx` |
| `STAR_fix2` | `rustar_ALL2` | same |

Build labels follow [`../METHODS.md`](../METHODS.md): `_ref` denotes unmodified binaries, `rustar_ALLRS` applies the first 43 rustar patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 rustar patches, and `STAR_fix2` applies all 13 STAR patches. Logs, timings, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate ordering, and mutual error exits are omitted from diffs.

Captured diff in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
Only in out/rustar/Solo.out: Gene
diff -r out/star/Solo.out/SJ/Features.stats out/rustar/Solo.out/SJ/Features.stats
7c7
<                                         yesWLmatch              1
---
>                                         yesWLmatch              0
10,11c10,11
<                                    yesCellBarcodes              1
<                                            yesUMIs              1
---
>                                    yesCellBarcodes              0
>                                            yesUMIs              0
diff -r out/star/Solo.out/SJ/raw/matrix.mtx out/rustar/Solo.out/SJ/raw/matrix.mtx
3,4c3
< 1 12 1
< 4294967295 12 1
---
> 1 12 0
diff -r out/star/Solo.out/SJ/Summary.csv out/rustar/Solo.out/SJ/Summary.csv
3c3
< Sequencing Saturation,-inf
---
> Sequencing Saturation,-nan
```

## How `-2` Becomes Matrix Row `4294967295`

Within `c446569` (`../results/analysed_reproducers.tsv`), `SJ.out.tab` contains a single junction, `ctg19:101-220` (giving `features.tsv` 1 row). Uniquely mapped read `r1` carries a valid barcode and UMI across non-canonical intron `ctg19:101-270`, which has single-read support and was filtered out of `SJ.out.tab`. Because `101` equals the final donor coordinate in `SJ.out.tab`, STAR's lookup misfires:

1. After `source/binarySearch2.cpp` (L26–43) locates donor `101` at index `i3`, its forward scan `for (jj=i3; jj<N; jj++)` returns `-1` only upon encountering a strictly larger start coordinate. When the matching start sits at the end of `SJ.out.tab`, the loop finishes at `jj == N` and returns **`-2`**.
2. `source/soloInputFeatureUMI.cpp` (L26) casts `-2` to `uint32` (`0xFFFFFFFE`).
3. `source/SoloReadFeature_inputRecords.cpp` (L24–28, L31) tests solely for `(uint32)-1`, accepting `0xFFFFFFFE` as a valid feature; L122–126 then increments multi-gene counters (leaving `yessubWLmatch_UniqueFeature` at `0`) because `0xFFFFFFFE` exceeds `geneMultMark`.
4. Finally, `source/SoloFeature_outputResults.cpp` (L127) prints `feature + 1`, emitting `4294967295 12 1` alongside `Sequencing Saturation,-inf`.

By contrast, `rustar-aligner` queries `row.get(&(intron_start, intron_end))` in `src/solo/count.rs` (L2081; table built at L1879–1905) and skips any intron missing from `SJ.out.tab`.

## Donor-Position Experiments (A0–A4) and Fix

Five perturbations of `c446569` (`exp_base.txt`) confirm that only the final donor coordinate in `SJ.out.tab` triggers the bug:

| Variant | Modification | STAR `SJ` matrix | rustar `SJ` matrix |
|---|---|---|---|
| `A0` | Original (`r1` donor `101` = last start in table) | row `4294967295` | no entry |
| `A4` | Same input with `--soloFeatures Gene SJ` | row `4294967295` | no entry |
| `A1` | Shift `r1` donor to `91` (below first start) | no entry | identical |
| `A2` | Shift `r1` donor to `111` (above last start) | no entry | identical |
| `A3` | Remove `r0` (leaving `SJ.out.tab` empty) | no entry | identical |

Patching STAR 2.7.11b with [`fix_star.diff`](fix_star.diff) (`star_fix.diff` / `STAR_fix` in `cmp_FIXBOTH.txt` and `exp_FIXBOTH.txt`; 3 lines in `source/soloInputFeatureUMI.cpp` mapping any negative lookup result to "no feature") makes STAR's `SJ` output match `rustar-aligner` across `c446569`, `A0`, and `A4`. Although only one donor coordinate per run is vulnerable, hitting it corrupts `matrix.mtx` for downstream tools. Nothing needs changing in `rustar-aligner`.

## Directory Manifest

| Entry | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference annotation and FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI FASTQ, cDNA FASTQ, and whitelist |
| `run.sh` | Reproduction runner |
| `observed/` | Unmodified `run.log`, small outputs, and patched logs |
| `fix_star.diff` | 3-line STAR 2.7.11b patch (`patch -p1`) |
| `case.bin` | Decoded fuzz seed |
| `evidence/` | Experiment logs |
| `meta.json` | Structured witness metadata |
