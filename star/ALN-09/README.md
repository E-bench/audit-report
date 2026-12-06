# ALN-09 — Unmapped Mate Emitted in SAM Output for Half-Mapped Pairs Despite `--outSAMunmapped None`

Under default settings (`--outSAMunmapped None`), STAR 2.7.11b writes only the mapped mate's SAM record (`FLAG` `73`, `89`, `137`, or `153`) whenever a paired-end read aligns through a single mate alone. Because `rustar-aligner` (`32fbbc1`) unconditionally constructs and appends both mate records inside `build_half_mapped_records`, every half-mapped pair carries an extraneous unmapped-mate SAM line (`FLAG` `69`, `101`, `133`, or `165` with `uT:A:4`).

## Attribution and Summary

- **Defect attribution:** SAM-writer bug in `rustar-aligner` (`32fbbc1`), independent of seed stitching.
- **Formal baseline status:** **New** root cause, absent from the 119-witness formal baseline (`DATAPOINTS.md`). Baseline entry `Y5-6` addresses mate ordering under `--outSAMunmapped Within`, and earlier `R1`/`Y5-6` reproducers ran with `Within` enabled (where emitting the unmapped mate is expected).
- **Co-occurring bug in this witness:** Witness `c003514` (default parameters, paired-end) also triggers [`ALN-08`](../ALN-08/). Consequently, applying [`fix.diff`](fix.diff) alone to `rustar` `32fbbc1` across all 107 witnesses removes the spurious `uT:A:4` record without clearing the remaining [`ALN-08`](../ALN-08/) multimapper difference on `c003514` (see [`../dedup/`](../dedup/)).

## Directory Inventory and Witness Run

| Path | Contents |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq`, `reads_2.fq` | Splice annotation, genome FASTA, and paired-end inputs decoded from `case.bin` (`c003514`) |
| `run.sh`, `observed/` | Execution harness and captured `run.log` plus patched-build logs |
| `fix.diff` | `rustar-aligner` patch (`patch -p1` on `32fbbc1`) gating the unmapped mate on `--outSAMunmapped` |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, campaign result tables, and structured witness metadata |

Run `run.sh` to reproduce:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution takes seconds and populates `out/star/` and `out/rustar/`. In `observed/run.log`, `rustar_ref` prepends `r0 101 * ... uT:A:4` ahead of the mapped mate (while [`ALN-08`](../ALN-08/) collapses STAR's two `NH:i:2` spliced records into one `NH:i:1` record and shifts `SJ.out.tab`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	153	chr1	1671	3	63M9513N37M	*	0	0	GATAGAGAGTTTCCAACCACCCCCACCTAAAAGGTCAAAGATGAGTGTTCCGTGAGGCATGTTGTGTAGTTTCGCCGGGTAACCATCTTGCCATTACTTA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	409	chr1	1671	3	65M9513N35M	*	0	0	GATAGAGAGTTTCCAACCACCCCCACCTAAAAGGTCAAAGATGAGTGTTCCGTGAGGCATGTTGTGTAGTTTCGCCGGGTAACCATCTTGCCATTACTTA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
---
> r0	101	*	0	0	*	chr1	1671	0	A	I	NH:i:0	HI:i:0	AS:i:91	nM:i:1	uT:A:4
> r0	153	chr1	1671	255	65M9513N35M	*	0	0	GATAGAGAGTTTCCAACCACCCCCACCTAAAAGGTCAAAGATGAGTGTTCCGTGAGGCATGTTGTGTAGTTTCGCCGGGTAACCATCTTGCCATTACTTA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
1c1
< chr1	1734	11246	1	1	0	0	1	37
---
> chr1	1736	11248	1	3	0	1	0	35
```

Once [`ALN-07`](../ALN-07/) is patched on `c003499`, `ALN-09` stands out in complete isolation:

```
STAR    r0 137 KI270728.1 3494 255 20M36N41M21N239M
rustar  r0  69 *          0      0 *                 uT:A:4      <- extra record
rustar  r0 137 KI270728.1 3494 255 20M36N41M21N239M
```

Across the build matrix ([`../METHODS.md`](../METHODS.md)):

| STAR | rustar | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Aligned.out.sam` (2 lines each), `Log.final.out` (`100.00%` multi vs `0.00%`), and `SJ.out.tab` |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Identical, modulo `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, modulo `-nan%` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, modulo `-nan%` (`Y10-2`) |

## Source Inspection and Experimental Evidence

After emitting mapped transcripts in STAR (`source/ReadAlign_outputAlignments.cpp` L209–219), a half-mapped pair sets `unmapType = 4` and writes the unmapped mate strictly inside `if (unmapType==4 && P.outSAMunmapped.within)`.

Inside `rustar-aligner`:
- `build_half_mapped_records` (`src/io/sam.rs` L547–764) constructs both the mapped record and the unmapped record (`RNEXT`/`PNEXT` pointing to the mapped mate) and returns both unconditionally at L757–764.
- Callers in `src/lib.rs` (L3874–3900 on the standard paired-end path and L3279–3306 on the STARsolo path) emit every returned record, consulting `output_unmapped` (`--outSAMunmapped != None`, L3497) solely for fully unmapped pairs at L3856–3858.

[`fix.diff`](fix.diff) restricts `build_half_mapped_records` so the unmapped mate is pushed only when `params.out_sam_unmapped != None` (mate ordering when `Within` is enabled remains the separate `Y5-6` question). Compiled via `cargo build --release --offline --locked` without LTO and with 16 codegen units (`evidence/runall.sh`) across the 45 analyzed reproducers (`../results/analysed_reproducers.tsv`):

| Build | Result across the 45 campaign cells |
|---|---|
| `ALN-09/fix.diff` alone (`evidence/results_s3.tsv`) | Removes the spurious `uT:A:4` record across all 20 cells that wrote one (`c003499` plus 19 [`ALN-08`](../ALN-08/) cells; `c003313` emits a pair until `ALN-08` is applied). Remaining 25 cells stay unchanged. |
| `ALN-08/fix.diff` + `ALN-09/fix.diff` (`results_s23.tsv`) | All 20 `ALN-08` cells match STAR identically, record order included. |
| All five campaign patches (`results_all.tsv`) | All 45 / 45 cells match STAR, `c003499` included. |

Replaying the 144-seed corpus (`seeds/align/*.bin` on `worlds_b` via `srf_tool sig` and `srf_tool replay`, with and without `SRF_NOPARAMS=1`) leaves all 76 clean seeds and all 68 `Y10-5` (`sam:order`) findings unchanged.

On real sequencing runs, untrimmed equal-length pairs rarely produce half-mapped alignments under default `0.66` length filters, whereas adapter- or quality-trimmed libraries without a minimum-length cutoff hit this path routinely—inflating BAM record totals, skewing `samtools flagstat`, and confusing downstream tools expecting STAR's single-record layout.
