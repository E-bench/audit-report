# SOLO-03 — Multi-Gene UMIs Shared with Unique-Gene Reads Under MultiGeneUMI Filtering

Cataloged in the 119-witness formal baseline as **`Y13-6`**, this discrepancy arises when `--soloMultiMappers` runs alongside `--soloUMIfiltering MultiGeneUMI`. Whenever a cell contains both a unique-gene read and a multi-gene read carrying the identical UMI, STAR 2.7.11b skips that UMI during multi-gene redistribution (whether intentional or incidental is undocumented in STAR), whereas `rustar-aligner` (`32fbbc1`) omits that check and distributes the molecule.

Witness case `c459072` runs with `--soloMultiMappers EM --soloUMIfiltering MultiGeneUMI` and also exhibits [`ALN-01`](../ALN-01/), which reorders mate lines in `Aligned.out.sam`. Because of [`ALN-01`](../ALN-01/), applying [`fix.diff`](fix.diff) standalone on `rustar-aligner` `32fbbc1` across all 107 witnesses (see [`../dedup/`](../dedup/)) leaves the SAM ordering diff intact while resolving the STARsolo matrix difference.

## Reproduction and Build Comparison

Executing `./run.sh` indexes `genome.fa`, runs both aligners in seconds, and populates `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| STAR build | rustar build | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Aligned.out.sam` (only STAR 2, only rustar 2); `Solo.out/Gene/raw/UniqueAndMult-EM.mtx` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Build conventions follow [`../METHODS.md`](../METHODS.md): `_ref` denotes unmodified binaries, `rustar_ALLRS` applies the first 43 rustar patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 rustar patches, and `STAR_fix2` applies all 13 STAR patches. Excluded from harness diffs are logs, timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate record order, and dual-error exits.

Output captured in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
diff -r out/star/Solo.out/Gene/raw/UniqueAndMult-EM.mtx out/rustar/Solo.out/Gene/raw/UniqueAndMult-EM.mtx
4c4
< 4 10 1
---
> 4 10 2
```

## Code-Level Divergence

Within reproducer cell `c459072` (listed in `../results/analysed_reproducers.tsv`), one barcode holds two reads sharing a single UMI: read `r0` maps across two loci belonging to genes `G11` and `G4`, while read `r1` maps uniquely to `G11` (row 4, cell 10). Consequently, `Gene/raw/UniqueAndMult-EM.mtx` records `4 10 1` in STAR versus `4 10 2` in `rustar-aligner`.

Comparing both implementations shows where the lookup is missing:

- In STAR's `source/SoloFeature_collapseUMIall.cpp`, enabling `MultiGeneUMI` inserts every raw UMI from unique-gene reads of the current cell into `umiGeneMapCount` at L57–60 (with `MultiGeneUMI_All` handled at L79–82, and `MultiGeneUMI_CR` storing corrected UMIs at L144–146). Later, the multi-gene loop at L302–317 tests `umiGeneMapCount` and sets `skipUMI` whenever a match exists. When UMI filtering is disabled, `umiGeneMapCount` stays empty and nothing gets skipped.
- In `rustar-aligner`, `src/solo/count.rs` (L957–972) builds `cell_molecules` from all multi-gene records of the cell without consulting unique-gene UMIs.

## Experimental Probes (G0–G3) and Patch Scope

Four controlled variants of `c459072` run with `--winBinNbits 10` (`exp_base.txt`) demonstrate that skipping requires both active UMI filtering and a shared UMI:

| Variant | STAR (`UniqueAndMult`) | rustar (`UniqueAndMult`) |
|---|---|---|
| `G0` (original `c459072`) | `G11`: 1 | `G11`: 2 |
| `G3` (`Uniform` replacing `EM`) | `G11`: 1 | `G4`: 0.5, `G11`: 1.5 |
| `G1` (`--soloUMIfiltering` omitted) | `G4`: 0.0078125, `G11`: 1.99219 | `G11`: 2 |
| `G2` (`r1` assigned a distinct UMI) | `G4`: 0.0078125, `G11`: 1.99219 | `G11`: 2 |

Removing UMI filtering (`G1`) or assigning `r1` a separate UMI (`G2`) stops STAR from skipping `r0`. Only the EM threshold discrepancy remains (`Y13-3` / [`SOLO-11`](../SOLO-11/)). Both variants confirm the trigger.

Patch [`fix.diff`](fix.diff) forwards each cell's unique-gene UMIs into the multi-gene pass under `MultiGeneUMI` and `MultiGeneUMI_All`. Paired with the `ALN-01` fix (`cmp_O1O4.txt`, `exp_ALL.txt`), `c459072`, `G0`, and `G3` match STAR identically without altering any other witness. Extending that logic to corrected UMI keys under `MultiGeneUMI_CR` (common in CellRanger-style `--soloUMIfiltering MultiGeneUMI_CR --soloMultiMappers EM` workflows, affecting `UniqueAndMult-*.mtx` only) was left untested here and is supplied in [`SOLO-15`](../SOLO-15/).

## Bundle Contents

| Path | Purpose |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference gene model and genome FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Single-cell FASTQ inputs and whitelist |
| `run.sh` | Harness script running STAR and `rustar-aligner` |
| `observed/` | Unmodified `run.log`, small output matrices, and patched build logs |
| `fix.diff` | `rustar-aligner` `32fbbc1` patch (`patch -p1`) |
| `case.bin` | Binary fuzzer input seed |
| `evidence/` | Variant logs (`exp_base.txt`, `cmp_O1O4.txt`, `exp_ALL.txt`) |
| `meta.json` | Structured facts for `SOLO-03` |
