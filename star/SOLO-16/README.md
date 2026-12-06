# SOLO-16 — Sixth-Digit Rounding Ties in `UniqueAndMult` Matrices Driven by `std::unordered_map` Bucket Order in STAR

Neither aligner commits a numerical error here. Both compute the same Expectation-Maximization (or `Rescue`) normalization sums in IEEE-754 double precision and differ by at most 1 ULP, flipping the sixth printed digit only on an exact decimal tie. Absent from the 119-witness formal baseline and `ROOT_CAUSES.md`, this residual difference surfaced in **0 of the 83** fuzz reproducers (`../results/analysed_reproducers.tsv`). Across 2,436 synthetic stress cases, only **2** (`cS046` and `cT21_1614`) showed it once [`SOLO-09`](../SOLO-09/) through [`SOLO-15`](../SOLO-15/) made every other output byte-identical. Neither `Uniform` (no sum across genes) nor `PropUnique` (integer sums) can trigger it.

Because STAR 2.7.11b iterates a `std::unordered_map<uint32, uint32>` when building each UMI's gene vector, its rounding tie-breaks depend on the C++ standard library's hash-table layout (`libstdc++` under Linux `g++`). Emulation patch [`fix.diff`](fix.diff) replicates `libstdc++` bucket linking purely for parity verification. Merging hash-bucket emulation upstream is **not** recommended. On unmodified or 43-patch builds (`rustar_ref`, `rustar_ALLRS`), stress case `cS046` also differs through earlier multi-mapper items (and across broader inputs unpatched `rustar` differs via `Y4-1`). Because [`fix.diff`](fix.diff) rewrites the functions modified by [`SOLO-09`](../SOLO-09/) and [`SOLO-11`](../SOLO-11/), testing it standalone on `32fbbc1 + ../patches/ALL-rustar.diff` across all 107 witnesses (see [`../dedup/`](../dedup/)) resolves `SOLO-09` and `SOLO-11` while still requiring `SOLO-10` and `SOLO-12`–`SOLO-15` on `cS046`.

## Exact Tie in `cS046` and `libstdc++` Bucket Iteration

Stress case `cS046` (80 reads; `--soloMultiMappers EM --soloFeatures Gene GeneFull --soloUMIdedup 1MM_CR --soloStrand Unstranded --soloCBmatchWLtype 1MM_multi_pseudocounts --soloCellFilter None`) places four multi-gene UMIs into cell 4—two hitting `{G6, G7}` and two hitting `{G4, G6, G7, G9, G13}`—with zero unique reads on those five genes. Once `SOLO-09`–`SOLO-15` are applied, `Gene/raw/UniqueAndMult-EM.mtx` differs by one unit in the last digit on rows 6 and 7:

```
STAR             rustar (with SOLO-09..15)
6 4 1.99063      6 4 1.99062
7 4 1.99063      7 4 1.99062
```

Mathematically, STAR's sixth and final EM round leaves exact share `1.990625` for `G6` and `G7` (and `0.00625` for `G4`, `G9`, `G13`), landing squarely on a 6-digit tie. During that final round, summing `0.0125`, `1.98125`, `1.98125`, `0.0125`, and `0.0125` produces either exact `4.0` or the `double` immediately below `4.0` depending on summation order:

- In STAR's `source/SoloFeature_collapseUMIall.cpp`, `std::unordered_map<uint32, uint32> geneReadCount` (L297) is `clear()`ed per UMI (L310) and populated via `geneReadCount[g1]++` in sorted `(read, gene)` order (L325–326). Next, L334–340 copies matching genes by map iteration, and `EM` (L474–477) or `Rescue` (L385–388) sums `norm1` sequentially. Under Linux `libstdc++`, integer keys hash to themselves (`value % bucket_count`), new keys prepend to their bucket chain (or to the head of the global list when empty), and `clear()` retains allocated buckets. Bucket counts jump from `1` to `13` on first insertion and rehash to the next prime above `2 * count` (`29, 59, 127, ...`). Inserting `4, 6, 7, 9, 13` into 13 buckets yields iteration order `13, 9, 7, 6, 4`.
- In `rustar-aligner`, `SOLO-09` collects genes from a `BTreeMap` (and stock `32fbbc1` `src/solo/count.rs` L957–972 uses a `BTreeSet`), summing in ascending order `4, 6, 7, 9, 13`.

## Order vs. Arithmetic Ablation Across 2,436 Stress Cases

Two changes in `src/solo/count.rs` were tested separately and together across four stress sets (`evidence/cluster_logs/sum_xallp.txt`, `sum_x8a.txt`, `sum_x8b.txt`, `sum_xallp8.txt` for set 1; `sum_wallp.txt`, `sum_w8a.txt`, `sum_w8b.txt`, `sum_wallp8.txt` for set 4; `sum_final1.txt`–`sum_final4.txt`; build conventions in [`../METHODS.md`](../METHODS.md)):

| Build | `cS046` (set 1) | `cT21_1614` (set 4) | Remaining 2,434 stress cases & 53 variants |
|---|---|---|---|
| `rustar_ALLP` (43 patches + `SOLO-09`..`15`) | differs (2 rows, last digit) | differs (`1.99063` vs `1.99062`) | identical |
| `rustar_P8a` (+ STAR arithmetic only, ascending order) | differs | differs | identical (sets 1 & 4) |
| `rustar_P8b` (+ `libstdc++` order emulation only) | identical | identical | identical (sets 1 & 4) |
| `rustar_ALLP8` / `rustar_FINAL` (+ both) | identical | identical | identical (all 4 sets; sets 2 & 3 with 340 cases already matched) |

Summation order alone explains both observed cases:

1. **Iteration order (`fix_order_only.diff` / `rustar_P8b`):** `GeneReadCount` models `libstdc++` bucket counts, prime growth, and chain insertion while sorting multi-gene records stably so reads preserve input arrival order.
2. **Operation-for-operation arithmetic (`fix_arithmetic_only.diff` / `rustar_P8a`):** `distribute_multi` accumulates multi-gene shares separately before adding unique counts (`c1 + c2`) and computes `value * (1.0 / norm)` rather than `value / norm`, preventing theoretical ULP mismatches by construction. Together they form `fix_on_P1-P7.diff` (inside `ALL-ressolo.diff`), whereas bundled [`fix.diff`](fix.diff) applies directly atop `32fbbc1 + ../patches/ALL-rustar.diff`.

Three caveats bound this emulation. First, STAR compiled against macOS `libc++` iterates buckets differently (untested), and the patch's prime table stops at `3,469` buckets. Growth past 13 buckets (`>= 14` genes on one UMI) was not exercised either. Finally, multi-threaded runs (`--runThreadN > 1`) can permute record arrival order before collation, whereas all tests here ran with `--runThreadN 1`. Real-world relevance is negligible outside byte-exact regression checks on `UniqueAndMult-EM.mtx` and `UniqueAndMult-Rescue.mtx`.

## Build Matrix and `observed/run.log` (First 40 Lines)

| STAR build | rustar build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Solo.out/Gene/raw/UniqueAndMult-EM.mtx`, `Solo.out/GeneFull/raw/UniqueAndMult-EM.mtx` |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/Gene/raw/UniqueAndMult-EM.mtx`, `Solo.out/GeneFull/raw/UniqueAndMult-EM.mtx` |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Builds: `_ref` stock; `rustar_ALLRS` with 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 rustar patches; `STAR_fix2` with all 13 STAR fixes (logs, `@PG`/`@CO`, `-nan%`, mate order, and dual failures excluded).

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
diff -r out/star/Solo.out/Gene/raw/UniqueAndMult-EM.mtx out/rustar/Solo.out/Gene/raw/UniqueAndMult-EM.mtx
3,10c3,9
< 26 12 51
< 1 4 1
< 2 4 1
< 4 4 0.00625
< 6 4 1.99063
< 7 4 1.99063
< 8 4 1
< 9 4 0.00625
---
> 26 12 52
> 1 4 1.49999
> 2 4 1.49999
> 4 4 3.21638e-05
> 6 4 2.3596
> 7 4 2.3596
> 8 4 1.43845
12,14c11,12
< 13 4 0.00625
< 14 4 0.5
< 15 4 0.5
---
> 14 4 0.921164
> 15 4 0.921164
16,21c14,18
< 1 5 1.5
< 2 5 1.5
< 4 5 1.99347
< 5 5 0.00653007
< 6 5 0
< 7 5 0
---
> 1 5 2.33333
> 2 5 2.33333
> 4 5 2.33333
```

## Running Stress Case `cS046` and Bundle Contents

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Executing `./run.sh` builds indices and writes `out/star/` and `out/rustar/` in seconds.

| Entry | Role |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference annotation and genome FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Synthetic 80-read stress FASTQs (`cS046`) and whitelist |
| `run.sh` | Comparison runner |
| `observed/` | Stock `run.log`, small output files, and patched logs |
| `fix.diff` | Emulation patch for `rustar-aligner` `32fbbc1` atop `../patches/ALL-rustar.diff` (`patch -p1`) |
| `evidence/` | Cluster logs (`sum_x*.txt`, `sum_w*.txt`, `sum_final*.txt`) |
| `meta.json` | Structured metadata (`cS046`, constructed stress case rather than decoded `case.bin`) |
