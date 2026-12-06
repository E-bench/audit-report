# ALN-50 — Stored Seeds Shorter Than `--seedMapMin` Discarded During Windowing

In STAR 2.7.11b, `--seedMapMin` only stops seed-chain continuation once too few unmapped read bases remain, whereas `rustar-aligner` (`32fbbc1`) also discards already-found seeds shorter than `seedMapMin` during window creation and assignment. Fault lies with `rustar-aligner`. Fix [`fix.diff`](fix.diff) removes both filters. Matched to **Y9-3** in the 119-witness formal baseline, this bug drops short internal exons and terminal read segments whenever `--seedMapMin` exceeds default `5`, while under default `5` only tiny genomes where a `< 5` bp seed maps within `seedMultimapNmax` loci are exposed.

## Exon Loss in `c163101` & Source Locations

Paired-end witness `c163101` (`../results/analysed_reproducers.tsv`, world `w0`, `--seedMapMin 20`, 12 bp mate 1 unmapped in both tools) also exhibits [ALN-09](../ALN-09/) on `rustar_ref`'s extra unmapped-mate SAM line. Inside mate 2, a 14 bp middle exon is covered by 12 bp and 11 bp pieces (`STAR_DBG` at `--seedMapMin 13`: `PC r=125 len=12` and `r=128 len=11`). Upstream retains both short pieces and stitches `[13,9363,112] [125,9795,14] [139,19826,174]` (`112M320N14M10017N174M`, `AS:i:289`, `nM:i:0`, `SJ.out.tab`: `chr1 9810 19826 1 1 0 1 0 14`). Skipping those pieces forces `rustar_ref` onto STAR's runner-up candidate `113M10337N187M` (`AS:i:281`, `nM:i:8`, `SJ.out.tab`: `chr1 9477 19813 2 2 0 1 0 113`), raising `Log.final.out` mismatch rate from `0.00%` to `2.67%`.

- **Upstream C++ (`source/ReadAlign_mapOneRead.cpp` L65, `source/ReadAlign_storeAligns.cpp` L17–51):** tests `while ( istart*Lstart + Lmapped + P.seedMapMin < splitR[1][ip] )` solely to terminate chain extension; `storeAligns` records every discovered piece regardless of length.
- **Rust port (`src/align/stitch.rs` L513, L653–655, L861–863):** sets `min_seed_length = params.seed_map_min` and skips shorter entries via `if full_length < min_seed_length { continue; }` during both window seeding and window assignment.

## Threshold Sweep & Patch (`fix.diff`)

Varying `--seedMapMin` in `evidence/logs/exp1.log` pinpoints the exact 12 bp cutoff: values `5` and `10` agree, whereas `13, 14, 15, 16, 20` all drop the middle exon. Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) deletes both `min_seed_length` filters in `src/align/stitch.rs`.

Because [ALN-09](../ALN-09/) still emits the unmapped-mate record in `c163101`, building [`fix.diff`](fix.diff) alone on `32fbbc1` across all 107 witnesses ([`../dedup/`](../dedup/)) does not clear `c163101` by itself. In ablation build `SB3` (`evidence/results.tsv`), the mapped alignment, `AS`, `nM`, `SJ.out.tab`, and `Log.final.out` match STAR identically while zero other cells change.

## Running `c163101` & Build Matrix

Invoke `./run.sh` to build indices and align `reads_1.fq` / `reads_2.fq` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Path | Role |
|---|---|
| `genome.fa`, `reads_1.fq`, `reads_2.fq`, `case.bin` | Genome sequence, paired FASTQ files, and source fuzzing input |
| `run.sh`, `fix.diff` | Reproduction driver and `32fbbc1` Rust patch |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched build logs, sweep outputs, and JSON summary |

| STAR Binary | rustar Binary | Comparison (`c163101`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | `Aligned.out.sam` (1 STAR, 2 rustar), `SJ.out.tab`, and `Log.final.out` (`0.00%` vs `2.67%` mismatch) differ |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, 43 patches) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical |

Stock `observed/run.log` (excluding timings, `@PG`/`@CO`, `-nan%`, mate ordering, and dual failures):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1,2
< r0	153	chr1	9364	255	112M320N14M10017N174M	*	0	0	TGACTCCGCCGCTAACGCGACGTCTTCCCGAAAATGATTCTCATGACGGCAACGATCTCTAATAAGGGTACCTTCATTGTGACATGAGGGAACGAGATGACCCCCGGTGTCTTCTTGCAGCAACAGTATGTGTGAACGTTTCCGACAGACAACATTGCGTTTAACCAGT
---
> r0	101	*	0	0	*	chr1	9364	0	GAATCACTCTTT	IIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:281	nM:i:8	uT:A:4
> r0	153	chr1	9364	255	113M10337N187M	*	0	0	TGACTCCGCCGCTAACGCGACGTCTTCCCGAAAATGATTCTCATGACGGCAACGATCTCTAATAAGGGTACCTTCATTGTGACATGAGGGAACGAGATGACCCCCGGTGTCTTCTTGCAGCAACAGTATGTGTGAACGTTTCCGACAGACAACATTGCGTTTAACCAGTGTGCAGT
--- SJ.out.tab (STAR < > rustar)
1c1
< chr1	9810	19826	1	1	0	1	0	14
---
> chr1	9477	19813	2	2	0	1	0	113
```
