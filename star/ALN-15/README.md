# ALN-15 — Annotated Introns Shorter Than `--alignIntronMin` Counted Twice in STAR's `Log.final.out` Deletion Statistics

When STAR 2.7.11b stitches a gap shorter than `--alignIntronMin` through its general stitching path and promotes it to an annotated splice junction (`N` in CIGAR), its statistics accumulator still tests `Del >= P.alignIntronMin` alone—counting the spliced intron as both a splice and a genomic deletion in `Log.final.out`. Because `rustar-aligner` (`32fbbc1`) tallies deletions strictly from `D` CIGAR operations, its deletion rate and average deletion length stay `0.00%` and `0.00`.

## Attribution and Summary

- **Defect attribution:** Statistics defect in STAR 2.7.11b (`source/stitchAlignToTranscript.cpp` L321–327). Once [`ALN-14`](../ALN-14/) is patched in `rustar`, SAM alignments and `SJ.out.tab` match identically across both tools.
- **Formal baseline status:** **New** root cause, absent from the 119-witness formal baseline (`DATAPOINTS.md`).
- **Visibility and standalone patch check:** Witness `c229547` also triggers [`ALN-14`](../ALN-14/) (plus `Y4-1` / [`ALN-01`](../ALN-01/) on unpatched `rustar`), so `ALN-15` becomes the sole remaining difference only after `rustar` applies `ALN-14`. Building [`fix_star.diff`](fix_star.diff) standalone on STAR 2.7.11b across all 107 witnesses therefore does **not** clear `c229547` against unmodified `rustar` (see [`../dedup/`](../dedup/)).

## Directory Layout and Witness Run

| Path | Contents |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq` | Annotation, reference FASTA, and single-end read decoded from `case.bin` (`c229547`) |
| `run.sh`, `observed/` | Execution harness and captured `run.log` plus patched-build logs |
| `fix_star.diff` | STAR 2.7.11b patch (`patch -p1`) routing annotated short introns to `nGap`/`lGap` |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, parameter-sweep logs, and structured witness metadata |

Run `run.sh` from this directory:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are written. Against unmodified `rustar_ref`, [`ALN-14`](../ALN-14/) dominates (`Average mapped length: 198.00` in STAR versus `149.00` in `rustar`, plus `chr2:6890–7050` missing from `rustar`'s `SJ.out.tab`), as shown in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
1d0
< chr2	6890	7050	1	1	1	1	0	49
```

Once `rustar` has all alignment patches (`rustar_ALL2` or `C4_imin1000_RB` in `evidence/out/s05_exp.txt`), both aligners emit the exact same SAM record (`r0 0 chr2 6741 255 149M161N49M2S NH:i:1 HI:i:1 AS:i:194 nM:i:2`) and `SJ.out.tab` line (`chr2 6890 7050 1 1 1 1 0 49`), leaving only two `Log.final.out` lines:

```
Deletion rate per base:     STAR 81.31% | rustar 0.00%
Deletion average length:    STAR 161.00 | rustar 0.00
Number of splices: Total    1 in both
```

Build matrix comparisons follow [`../METHODS.md`](../METHODS.md):

| STAR | rustar | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Log.final.out` (`Average mapped length: 198.00` vs `149.00`) and `SJ.out.tab` |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Differs in `Log.final.out` (`198.00` vs `149.00`) and `SJ.out.tab` |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Differs in `Log.final.out`: `Deletion average length` `161.00` (STAR) against `0.00` (`rustar`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical |

## Source Inspection and Validation

Inside STAR 2.7.11b (`source/stitchAlignToTranscript.cpp`):
- Lines 198–232 match the general-branch gap against `sjdb`, setting `sjAnnot = 1`, `canonSJ = sjdbMotif`, and emitting `N` in the CIGAR.
- Immediately below at lines 321–327, STAR updates gap counters via `if (Del>=P.alignIntronMin) { ... } else { trA->nDel += nDel; trA->lDel += Del; }`. Because `sjAnnot` is ignored there, an annotated intron shorter than `alignIntronMin` increments `nDel` and `lDel`, which `source/Stats.cpp` (L38–40) folds into `Log.final.out` deletion statistics.
- By contrast, STAR's direct `sjdb` split-seed branch (L18–34) never touches `nDel`, making STAR's own deletion counter depend on which internal stitching path discovered the junction.
- In `rustar-aligner` (`src/stats.rs` L185–189), deletion counts derive strictly from CIGAR `D` operations.

Affected cases across analyzed reproducers (`../results/analysed_reproducers.tsv`) include `c229547` and `c002649`, the baseline `F2` reproducer run with `--alignIntronMin 200`, and six regression-suite classes (`c000763 c002643 c229726 c238342 c238352 c171305` in `evidence/out/regress_RC.tsv` and `evidence/out/replay_chim.txt`, where `c171305` reports a `120.00%` deletion rate). Sweeping `--alignIntronMin` on `c229547` (161-bp intron): values `21`, `160`, and `161` agree completely under `rustar_RC`, whereas `162` and `1000` diverge exclusively on the two deletion lines.

[`fix_star.diff`](fix_star.diff) updates `source/stitchAlignToTranscript.cpp` L321 to `if (Del>=P.alignIntronMin || (Del>0 && trA->sjAnnot[trA->nExons-1]==1))`, routing annotated short junctions to `nGap`/`lGap`. Tested as `STAR_c9` against `rustar_RC` (`evidence/out/s10_starc9.txt`):
- Both `c229547` (including `--alignIntronMin` `162` and `1000`) and `c002649` become completely identical.
- On the `F2` reproducer at `--alignIntronMin 200`, the deletion lines vanish, leaving only `Y10-5` mate order.
- All 60 remaining cases preserve their exact `STAR_ref` verdicts. No change is warranted in `rustar`, as mimicking STAR's inconsistency would require tracking a separate non-CIGAR counter per transcript.
