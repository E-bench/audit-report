# SOLO-02 — Odd-Length UMI Half-Swap Defect in STAR 1MM_All Deduplication

Under odd UMI lengths such as `--soloUMIlen 11` paired with `--soloUMIdedup 1MM_All` (the default deduplication mode), STAR 2.7.11b splits packed 2-bit UMIs mid-nucleotide during its second sorting pass. Consequently, STAR misses genuine 1-mismatch UMI pairs in the upper half when both bits of a nucleotide flip, and it erroneously collapses certain 2-mismatch pairs at adjacent bases. `rustar-aligner` (`32fbbc1`) instead performs an exact per-base Hamming-1 check. Known in the 119-witness formal baseline as **`Y6-2`** for missed 1-mismatch merges, this audit also uncovered the false 2-mismatch merge.

Witness input `c407768` also triggers [`ALN-01`](../ALN-01/). Because [`ALN-01`](../ALN-01/) alters `Aligned.out.sam`, compiling [`fix.diff`](fix.diff) alone on `rustar-aligner` `32fbbc1` across all 107 witnesses (see [`../dedup/`](../dedup/)) does not clear the full witness diff by itself. Note that [`fix.diff`](fix.diff) deliberately ports STAR's buggy bit-swap heuristic into `rustar-aligner` for bit-exact parity rather than fixing a `rustar-aligner` flaw.

## Bit-Boundary Split vs. Exact Hamming Check

Inside `source/ParametersSolo.cpp`, STAR defines `umiMaskLow = (1<<umiL)-1` (L291–292) and swaps UMI halves by shifting `umiL` bits in `umiSwapHalves` (L496–501). Graph deduplication in `source/SoloFeature_collapseUMI_Graph.cpp` runs two passes over sorted UMIs, invoking `umiSwapHalves` between them (L27–35), and tests candidate pairs in L89–95 only when their upper `umiL` bits match, accepting differences where `uuXor >> (ctz/2)*2 <= 3`. Whenever `umiL` is odd, the `umiL`-bit cut bisects a 2-bit base, placing swapped bases at odd bit offsets. Two failure modes result for UMIs sharing a cell and gene:

1. If two UMIs differ at a single base in positions `0` through `(L-1)/2` with both bits inverted (`A`<->`T` or `C`<->`G`), pass 1 rejects them because the difference lies in the upper half, and pass 2 rejects them because the swapped 2-bit XOR spans two even-aligned bit pairs.
2. Conversely, if two adjacent bases each flip one bit facing their shared boundary, swapping packs those two bits into a single aligned 2-bit slot so STAR merges a 2-mismatch pair.

Meanwhile, `src/solo/count.rs` in `rustar-aligner` evaluates exact basewise distances via `hamming1` (L145–157), called from `connected_components` (L215–246) and `graph_correction_map` (L300–324).

Two analyzed reproducers (`../results/analysed_reproducers.tsv`; see [`../METHODS.md`](../METHODS.md)) remain after fixing `ALN-01`, both configured with `--soloFeatures Gene Velocyto --soloUMIlen 11`:

- In `c407768`, two reads for the same cell and gene carry UMIs `TGCAGTACTTA` and `TGCAGAACTTA` (base 5, `T`/`A`). STAR writes `3 4 2` in `Gene/raw/matrix.mtx`, `yesUMIs 3`, and `Sequencing Saturation 0`; `rustar-aligner` writes `3 4 1`, `yesUMIs 2`, and `0.333333`, with matching shifts in `filtered/`, `UMIperCellSorted.txt`, and `Velocyto/*/spliced.mtx`.
- In `c419355`, UMIs `ATCGCGTAGGG` and `TTCGCGTAGGG` (base 0, `A`/`T`) produce Gene counts of `2` in STAR versus `1` in `rustar-aligner`. Because Velocyto reads corrected UMIs from Gene `readInfo` (`source/SoloFeature_collapseUMIall.cpp` L190–199), `rustar-aligner` collapses `TTCGCGTAGGG` onto `ATCGCGTAGGG`—a UMI also carried by a read in gene `G5`—emptying the molecule's transcript intersection so `G19` vanishes (STAR reports `spliced` `1`).

## Perturbation Matrix (F0–F6)

Targeted edits to `c407768` run with `--winBinNbits 10` (`evidence/cluster_logs/exp_base.txt`) verify both halves of the bit-alignment mechanism, including variant `F5` predicted by `evidence/scripts/mkexp.py`:

| Variant | UMI pair difference | STAR count | rustar count |
|---|---|---|---|
| `F0` | Base 5, `T`/`A` (both bits flipped) | 2 | 1 |
| `F3` | Base 0, `T`/`A` | 2 | 1 |
| `F4` | Base 0, `C`/`G` | 2 | 1 |
| `F2` | Base 5, `T`/`G` (single bit flipped) | 1 | 1 |
| `F1` | Base 10 (lower half), `A`/`T` | 1 | 1 |
| `F6` | `--soloUMIlen 10`, pair truncated to 10 nt | 1 | 1 |
| `F5` | Bases 0 and 1 (`TGCAGTACTTA` / `GACAGTACTTA`, two mismatches) | **1** | 2 |

Patching `rustar-aligner` with [`fix.diff`](fix.diff) introduces `graph_1mm` (matching `hamming1` on even UMI lengths while replicating STAR's two-pass shift on odd lengths). Combined with `ALN-01` (`cmp_O1O3.txt`, `exp_ALL.txt`), `c407768`, `c419355`, and `F0`–`F6` match STAR identically with zero changes elsewhere. Standard 10x Genomics assays use 10-nt or 12-nt UMIs, keeping real-world exposure low. Splitting UMI halves on an even bit boundary fixes STAR; `rustar-aligner` should retain `hamming1` and document the divergence unless bit-exact emulation is required.

## Build Outcomes and Harness Log

| STAR build | rustar build | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Aligned.out.sam` (only STAR 2, only rustar 3); `Solo.out/Gene/Features.stats`, `Summary.csv`, `UMIperCellSorted.txt`, `filtered/barcodes.tsv`, plus 5 more files |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Build tags: `_ref` (stock), `rustar_ALLRS` (initial 43 patches in `../patches/ALL-rustar.diff`), `rustar_ALL2` (all 67 rustar patches), and `STAR_fix2` (all 13 STAR patches). Logs, timings, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate ordering, and mutual error exits are excluded from comparison.

First 40 lines of `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
diff -r out/star/Solo.out/Gene/Features.stats out/rustar/Solo.out/Gene/Features.stats
2c2
<                                        noNoFeature              0
---
>                                        noNoFeature              1
7,11c7,11
<                                         yesWLmatch              3
<                                 yessubWLmatchExact              3
<                        yessubWLmatch_UniqueFeature              3
<                                    yesCellBarcodes              2
<                                            yesUMIs              3
---
>                                         yesWLmatch              2
>                                 yessubWLmatchExact              2
>                        yessubWLmatch_UniqueFeature              2
>                                    yesCellBarcodes              1
>                                            yesUMIs              1
diff -r out/star/Solo.out/Gene/filtered/barcodes.tsv out/rustar/Solo.out/Gene/filtered/barcodes.tsv
2d1
< TGGTCATTGACAACGT
diff -r out/star/Solo.out/Gene/filtered/matrix.mtx out/rustar/Solo.out/Gene/filtered/matrix.mtx
3,5c3,4
< 8 2 2
< 3 1 2
< 6 2 1
---
> 8 1 1
> 3 1 1
diff -r out/star/Solo.out/Gene/raw/matrix.mtx out/rustar/Solo.out/Gene/raw/matrix.mtx
3,5c3,4
< 8 12 2
< 3 4 2
< 6 10 1
---
> 8 12 1
> 3 4 1
```

## Witness Artifacts and Execution

Invoke `./run.sh` to build indices and write outputs under `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Entry | Contents |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference annotation and genome FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Paired barcode/UMI reads, cDNA reads, and barcode whitelist |
| `run.sh` | Comparison runner printing exit statuses and diffs |
| `observed/` | Stock `run.log`, small output tables, and patched `run_<STAR build>_<rustar build>.log` files |
| `fix.diff` | Parity emulation patch for `rustar-aligner` `32fbbc1` (`patch -p1`) |
| `case.bin` | Decoded fuzz input seed |
| `evidence/` | Scripts (`mkexp.py`) and cluster experiment logs |
| `meta.json` | Structured witness record |
