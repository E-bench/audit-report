# SOLO-01 — Uninitialized Heap Counters in STARsolo Summary.csv When Zero Barcodes Match

When STARsolo runs with active cell filtering (`--soloCellFilter` other than `None`, defaulting to `CellRanger2.2` under `--soloType CB_UMI_Simple`) and zero whitelist barcodes receive mapped feature reads (`nCB == 0`), STAR 2.7.11b formats uninitialized heap bytes into lines 10–20 of `Solo.out/Gene/Summary.csv`. Conversely, `rustar-aligner` (`32fbbc1`) emits deterministic zeros and `-nan`. Absent from the 119-witness formal baseline (`DATAPOINTS.md` entries `Y6-x` and `Y13-x` cover unrelated STARsolo behaviors, and `DIVERGENCE.md` omits it), this defect touches summary reporting alone. Alignments match identically.

Applying [`fix_star.diff`](fix_star.diff) (`patch -p1` on STAR 2.7.11b) zeroes the filtered-cell array prior to early return. Tested standalone across all 107 witnesses (see [`../dedup/`](../dedup/)), that 4-line patch removes the discrepancy completely. No `rustar-aligner` patch exists because indeterminate heap memory provides no canonical target to emulate.

## Observed Summary.csv Discrepancy

Across witness input `c004508`, every file under `Solo.out/` matches except lines 10–20 of `Solo.out/Gene/Summary.csv` (`Estimated Number of Cells` through `Total Gene Detected`). `observed/run.log` captures the divergence:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
diff -r out/star/Solo.out/Gene/Summary.csv out/rustar/Solo.out/Gene/Summary.csv
10,20c10,20
< Estimated Number of Cells,3471202396320837680
< Unique Reads in Cells Mapped to Gene,3472328296227680300
< Fraction of Unique Reads in Cells,inf
< Mean Reads per Cell,3472328296227680300
< Median Reads per Cell,3472328296227680304
< UMIs in Cells,3472328296227679280
< Mean UMI per Cell,3472328296160571440
< Median UMI per Cell,3472328296227418160
< Mean Gene per Cell,3471202396320837680
< Median Gene per Cell,3472323898181169200
< Total Gene Detected,3184097920075968560
---
> Estimated Number of Cells,0
> Unique Reads in Cells Mapped to Gene,0
> Fraction of Unique Reads in Cells,-nan
> Mean Reads per Cell,0
> Median Reads per Cell,0
> UMIs in Cells,0
> Mean UMI per Cell,0
> Median UMI per Cell,0
> Mean Gene per Cell,0
> Median Gene per Cell,0
> Total Gene Detected,0
```

Repeated executions on identical inputs reveal shifting ASCII-shaped heap remnants in STAR while `rustar-aligner` stays constant. Across login-node runs (`observed/`), `OBSERVED.txt`, and cluster batch logs (`evidence/cluster_logs/run_ref.txt` vs `run_b2_none.txt`, section `c004508`), STAR printed `67783173867442`, `3472328296227680304` (`0x3030303030303030`, ASCII `"00000000"`), `3472328279047811120`, `3472323898181169200`, and `3184097920075968560` (`0x2c30303030303030`, ASCII `"0000000,"`).

| STAR build | rustar build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Solo.out/Gene/Summary.csv` differs |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/Gene/Summary.csv` differs |
| `STAR_ref` | `rustar_ALL2` | differs: `Solo.out/Gene/Summary.csv` differs |
| `STAR_fix2` | `rustar_ALL2` | same |

Build suffixes follow [`../METHODS.md`](../METHODS.md): `_ref` denotes stock binaries, `rustar_ALLRS` adds the first 43 rustar patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 rustar patches, and `STAR_fix2` applies all 13 STAR fixes. Comparison scripts ignore runtime logs, `@PG`/`@CO` headers, the `-nan%` entry in `Log.final.out`, mate ordering, and dual-failure runs.

## Code Path in STAR and rustar-aligner

Tracing allocation through summary serialization pinpoints why `filteredCells` stays uninitialized:

- `source/SoloFilteredCells.h` (L6) declares `array<uint64,13> C;` without value initialization; only `reset()` (L25–30) clears those 13 integers.
- `source/SoloFeature.h` (L70) embeds `SoloFilteredCells filteredCells;` inside `SoloFeature`, instantiated on the heap with `new` in `source/Solo.cpp` (L18).
- `source/SoloFeature_sumThreads.cpp` (L81–87) computes `nCB` as the count of whitelist barcodes having `cbReadCount > 0`.
- `source/SoloFeature_cellFiltering.cpp` (L8–10) executes `if (pSolo.cellFilter.type[0]=="None" || nCB<1) return;`, bailing out before reaching `filteredCells.reset(nCB)` at L17 and L56.
- `source/SoloFeature_statsOutput.cpp` (L53–72) unconditionally writes all 11 summary fields from `filteredCells` whenever `cellFilter` is not `None`.

In `rustar-aligner`, `src/solo/count.rs` (L2353–2370 and L2462–2492) constructs cell statistics via `CellSummary::new`, returning zeroed counters whenever zero cells pass filtering.

## Reproducer Attribution Across Both Audit Rounds

Analyzed reproducer cells (`../results/analysed_reproducers.tsv`) surfaced this bug in two separate passes:

1. During the initial pass, `c004508` isolated the bug cleanly because its lone read carries an `N` base inside the UMI (`Barcodes.stats`: `noNinUMI 1`), leaving `nCB == 0`. Four other STARsolo witnesses from that batch (`c004491`, `c004492`, `c004494`, `c004496`) stemmed from alignment discrepancy `ALN-04` and produced identical `Solo.out/` trees once `ALN-04` was patched.
2. Independent second-round auditing attributed `c450348` solely to `SOLO-01`, alongside `c388700`, `c388795`, and `c410546` after resolving `ALN-01`. Because heap contents vary by feature layout, two-feature runs such as `c410797` happened to read zeroed heap memory and masked the symptom. Building STAR with [`fix_star.diff`](fix_star.diff) (`star_fix.diff` / `STAR_fix` in `evidence/cluster_logs/cmp_FIXBOTH.txt` and `cmp_STARFIX.txt`) made STAR print `0` and `-nan`, matching `rustar-aligner` across all four cells.

Production single-cell datasets contain called cells and avoid `nCB == 0` unless configured with a mismatched barcode whitelist, wrong chemistry, or empty toy FASTQs. Still, uninitialized output breaks automated byte-level regression harnesses unless lines 10–20 of `Summary.csv` are ignored when `yesCellBarcodes` equals `0`. Initializing `array<uint64,13> C{};` or calling `reset(0)` fixes STAR permanently, while `rustar-aligner` can note this non-emulated STAR bug in `DIVERGENCE.md`.

## Running the Witness Case

Execute `./run.sh` to index `genome.fa` and run both tools into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| File | Description |
|---|---|
| `annotation.gtf` | Gene annotation |
| `barcode.fq` | Cell barcode and UMI FASTQ (`N` in UMI) |
| `cdna.fq` | cDNA reads |
| `genome.fa` | Reference genome sequence |
| `whitelist.txt` | Allowed cell barcodes |
| `run.sh` | End-to-end reproduction script |
| `observed/` | Captured `run.log`, small output files, and patched build logs |
| `fix_star.diff` | 4-line STAR 2.7.11b fix (`patch -p1`) |
| `case.bin` | Original binary fuzz test case |
| `evidence/` | Cluster logs and verification outputs |
| `meta.json` | Machine-readable witness metadata |
