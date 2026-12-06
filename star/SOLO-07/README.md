# SOLO-07 — Missing GeneFull_Ex50pAS and GeneFull_ExonOverIntron Support in rustar-aligner

Passing `--soloFeatures GeneFull_Ex50pAS` (or `GeneFull_ExonOverIntron`) succeeds in STAR 2.7.11b, which exits `0` and writes `Solo.out/GeneFull_Ex50pAS/`, whereas `rustar-aligner` (`32fbbc1`) rejects the flag at startup with exit code `2`:

```
error: unsupported --soloFeatures 'GeneFull_Ex50pAS'; supported: Gene, GeneFull, SJ, Velocyto, Transcript3p
```

Not included in the 119-witness formal baseline (nor in `DATAPOINTS.md`, where `F12` catalogs other rejected flags), this witness reflects an unimplemented STARsolo feature in `rustar-aligner` that fails loudly rather than silently miscounting. Witness input `c388668` also triggers [`ALN-01`](../ALN-01/). No patch file is bundled here because full counting logic for both intronic gene-assignment rules must be implemented.

## Build Matrix and Harness Output

Because no patch in the current 67-patch rustar queue implements `GeneFull_Ex50pAS`, every tested build pair (see [`../METHODS.md`](../METHODS.md)) exhibits the same exit-code mismatch:

| STAR build | rustar build | Comparison outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, ok; rustar ok, error exit |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, ok; rustar ok, error exit |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, ok; rustar ok, error exit |
| `STAR_fix2` | `rustar_ALL2` | differs: exit: STAR ok, ok; rustar ok, error exit |

Here `_ref` denotes unmodified binaries, `rustar_ALLRS` applies the first 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 rustar patches, and `STAR_fix2` applies all 13 STAR fixes (with logs, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate order, and dual-failure runs omitted from comparison).

Recorded `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=2
diff: out/rustar/Solo.out: No such file or directory
```

## Source Locations and Audit Verification

Both independent audit rounds (`../results/analysed_reproducers.tsv`, including the initial pass under `fuzz/findings/analysis solo/SOLO-07/` and follow-up cluster runs in `evidence/cluster_logs/sum_ref.txt`, `sum_allrs.txt`, and `sum_FINAL.txt`) traced `c388668` to the same missing enum variants:

- STAR declares `GeneFull_Ex50pAS` and `GeneFull_ExonOverIntron` in `source/SoloFeatureTypes.h` (L8–9), parses them in `source/ParametersSolo.cpp` (L253–264), and records feature hits in `source/SoloReadFeature_record.cpp` (L80–83).
- `rustar-aligner` rejects both names during parameter validation in `src/params/mod.rs` (L2408–2420), and its `SoloFeature` enum in `src/solo/gene.rs` (L63–70) defines only `Gene` and `GeneFull`.

Three controlled runs in `exp_base.txt` bracket the behavior: `E0` (`GeneFull_Ex50pAS`) and `E1` (`GeneFull_ExonOverIntron`) exit `0` in STAR and `2` in `rustar-aligner`, while switching the same input to plain `GeneFull` (`E2`) allows both tools to complete with identical outputs apart from [`SOLO-01`](../SOLO-01/).

For single-nucleus RNA-seq workflows, practical impact is substantial. Both `GeneFull_Ex50pAS` and `GeneFull_ExonOverIntron` implement STARsolo's CellRanger-compatible intronic counting rules, so pipelines relying on those flags cannot run on `rustar-aligner`. Until full counting logic lands, documentation should list both modes as unsupported. Existing patches leave this behavior unchanged.

## Reproducing Witness `c388668`

Run `./run.sh` to build indices and invoke both binaries (`out/star/` and `out/rustar/`):

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| File | Role |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF and genome sequence |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI FASTQ, cDNA FASTQ, and whitelist |
| `run.sh` | Reproduction script printing exit codes and diffs |
| `observed/` | Baseline `run.log`, small outputs, and `run_<STAR build>_<rustar build>.log` files |
| `case.bin` | Raw fuzz seed |
| `evidence/` | Cluster logs (`exp_base.txt`, `sum_ref.txt`, `sum_allrs.txt`, `sum_FINAL.txt`) |
| `meta.json` | Structured metadata for `SOLO-07` |
