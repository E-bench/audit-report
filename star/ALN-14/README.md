# ALN-14 — Intron Length Bounds Enforced on Annotated Splice Junctions Instead of Following STAR's `sjdb` Exemptions

When a read spans an annotated splice junction longer than `--alignIntronMax` or shorter than `--alignIntronMin`, STAR 2.7.11b joins `sjdb` seed halves with zero length restriction and looks up short general-branch gaps in the splice database anyway. Because `rustar-aligner` (`32fbbc1` + `ALL-rustar.diff`) gates both the `sjdb` shortcut and annotation lookups behind `del >= align_intron_min && del <= align_intron_max`, valid annotated splices get soft-clipped, dropped, or diverted into `Chimeric.out.junction`. Within the 119-witness formal baseline, this bug matches **`F2`**.

## Observed Output on Witness `c171305`

Execute `run.sh` in this directory:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are populated. On witness `c171305` (paired-end, `--alignIntronMin 1000 --chimSegmentMin 20`, crossing a 120-bp annotated intron at `ctg19:101–220`), STAR aligns mate 1 linearly (`65M120N35M`) and writes `SJ.out.tab`, whereas `rustar` rejects the 120-bp intron, leaves the read linearly unmapped, and emits a chimeric junction (`100.00%` chimeric reads in `Log.final.out`) because `dist > alignIntronMax` passes inside chimeric detection (`ReadAlign_chimericDetectionOld.cpp:299` and `src/chimeric/detect.rs:915`). Output from `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1d0
< r0	73	ctg19	36	255	65M120N35M	*	0	0	GTATATTGGGAAAGTTTGATTCCCCTGCCGTATAGTGTTCATCGGCTCCGGAGCTTCAGCAGACTCGAAATTGGTATGCCGTTATCGCCTAGCACCCCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
1d0
< ctg19	101	220	2	2	1	1	0	35
--- Chimeric.out.junction (STAR < > rustar)
0a1
> ctg19	101	+	ctg19	220	+	2	0	1	r0	36	65M35S	221	65S35M
```

Notice how `c171305` exposes two defects sequentially across the build matrix ([`../METHODS.md`](../METHODS.md)):

| STAR | rustar | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Aligned.out.sam`, `Chimeric.out.junction`, `Log.final.out` (`0.00%` vs `100.00%` chimeric), and `SJ.out.tab` |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Differs in `Aligned.out.sam`, `Chimeric.out.junction`, `Log.final.out`, and `SJ.out.tab` |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Differs in `Log.final.out`: `Deletion average length` `120.00` (STAR) against `0.00` (`rustar`) ([`ALN-15`](../ALN-15/)) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical |

## Defect Attribution and Code Comparison

- **Defect attribution:** Alignment bug in `rustar-aligner` (`src/align/stitch.rs`), accompanied on `--alignIntronMin` cases by STAR's deletion-statistics quirk ([`ALN-15`](../ALN-15/)).
- **Baseline correspondence:** Known mechanism **`F2`** in the 119-witness formal baseline (previously unpatched).
- **Visibility and standalone patch check:** Unmodified `rustar` also diverges on `c171305` due to earlier bugs (`Y4-1` / [`ALN-01`](../ALN-01/) foremost). Because `c171305` combines `ALN-14` (`fix.diff`) with [`ALN-15`](../ALN-15/) (`fix_star.diff`), neither patch built alone across all 107 witnesses clears `c171305` by itself (see [`../dedup/`](../dedup/)).

Inside STAR 2.7.11b (`source/stitchAlignToTranscript.cpp`):
- Lines 18–34 join two halves of a single `sjdb` insert hit (`EX_sjA == sjAB`) directly without consulting `alignIntronMin` or `alignIntronMax`.
- Lines 100–102 enforce `Del > P.alignIntronMax` (`return -1000003`) strictly on the general non-`sjdb`-seed path.
- Line 123 restricts de novo motif scanning to `Del >= P.alignIntronMin`, yet lines 197–232 look up *every* general-branch gap in the annotation; any match receives `jCan = sjdbMotif`, `sjAnnot = 1`, and `+sjdbScore` even below `alignIntronMin`, emitting `N` in SAM (`source/ReadAlign_outputTranscriptSAM.cpp`, `canonSJ >= 0 || sjAnnot == 1`). Meanwhile, lines 321–327 still increment `nDel`/`lDel` whenever `Del < P.alignIntronMin` ([`ALN-15`](../ALN-15/)).

Inside `rustar-aligner` (`32fbbc1 + ALL-rustar.diff`, `src/align/stitch.rs`):
- Line 1414 defines `is_splice = del >= align_intron_min && del <= align_intron_max`, and lines 1417–1419 abort whenever `del > align_intron_max` *before* reaching the `sjdb` shortcut.
- Both the `sjdb` shortcut (L1436–1446) and the general-branch annotation lookup (L1583–1673) require `is_splice`.
- Five downstream locations (L2086, L2191–2192, L2447, L2540, L3116) re-test `del >= align_intron_min` to distinguish splice junctions (`N`) from deletions (`D`) during bookkeeping, CIGAR emission, mate consistency, overhang filtering, and mate splitting.

## Campaign Cases and Experimental Verification

Two separate analyses verified `ALN-14` across 11 cases (`../results/analysed_reproducers.tsv`, `cells.txt`):

### 1. Eight Alignment Cases (`c004291 c004343 c227001 c229504 c229547 c002649 c006063 c006086`)
Removing `--outSAMmultNmax 0` (which merely hides SAM lines; `--clip3pAdapterSeq polyA` and `--outFilterMismatchNoverLmax 0` are irrelevant) exposes soft-clipped fallbacks across both limits:

| Case | Intron parameter | Annotated intron | STAR 2.7.11b | `rustar_ALLRS` |
|---|---|---|---|---|
| `c004291` | `--alignIntronMax 20` | `292` bp | `88M292N40M` (`AS:128`) | `88M40S` (`AS:86`) |
| `c229504` | `--alignIntronMax 1` | `449` bp (`AT/AC`) | `66M449N34M` (`AS:100`) | `69M31S` (`AS:67`) |
| `c004343` | `--alignIntronMax 2` | `120` bp | `71M120N5M` / `32M120N29M15S` | Two soft-clipped loci |
| `c229547` | `--alignIntronMin 1000` | `161` bp | `149M161N49M2S` (`AS:194`) | `149M51S` (`AS:147`) |

Threshold sweeps (`evidence/out/s05_exp.txt`) confirm exact cutoffs: `c004291` diverges at `--alignIntronMax` `20` and `291` while matching at `292, 293, 1000`; `c229504` diverges at `1` and `448` while matching at `449, 450`; and `c229547` diverges at `--alignIntronMin` `162` and `1000` while matching at `21, 160, 161`. On the baseline `F2` reproducer (`--alignIntronMax 500` and `--alignIntronMin 200`), patched builds match STAR's SAM and `SJ.out.tab` (leaving `Y10-5` mate order, plus [`ALN-15`](../ALN-15/) at `--alignIntronMin 200`).

### 2. Three Chimeric Side-Effect Cases (`c355915 c171303 c171305`)
- **Single-end `c355915` (`--alignIntronMax 2`):** STAR maps `9S30M113N88M` (`AS:118`, `chr1:22100–22212`), whereas `rustar_ALLRS` soft-clips `39S88M` (`AS:86`) and emits a `Chimeric.out.junction` line under `--chimSegmentMin 12`.
- **Paired-end `c171303` (`--alignIntronMax 1`):** STAR maps mate 1 (`1S38M696N61M`, `chr2:5188–5883`), whereas `rustar_ALLRS` leaves it unmapped (`"too short"`) and writes a chimeric junction under `--chimSegmentMin 20`.
- **Witness `c171305` (PE, `--alignIntronMin 1000`):** STAR maps `65M120N35M` (`ctg19:101–220`, while printing `Deletion rate per base 120.00%` and `Deletion average length 120.00`). Meanwhile, `rustar_ALLRS` leaves it unmapped and writes a chimeric junction. Dropping the intron limit equalizes all three cases modulo `Y10-5` on `c171303`, and dropping `--chimSegmentMin` preserves the SAM and `SJ.out.tab` gap (`evidence/logs/exp.txt`, section `ALN-14`).

### Patch Design, Validation, and Remaining Scope
[`fix.diff`](fix.diff) runs the `sjdb` shortcut unconditionally ahead of the `alignIntronMax` guard, queries the annotation on every general-branch gap regardless of `alignIntronMin`, and stores a per-exon `sj_before` flag consulted at all five downstream sites instead of length bounds.
- On build `c4` (`ALLRS` + `fix.diff`), `c004291 c004343 c227001 c229504` match STAR completely, `c006063 c006086` retain only `ALN-23` (resolved in `RB`/`RC` for 6/8 clean), and `c229547 c002649` retain only [`ALN-15`](../ALN-15/). Regression testing (`evidence/out/regress_RC.tsv`) alters zero previously clean classes while advancing `c000763 c229726 c238342 c238352` and `c171305` from SAM/SJ mismatches to `ALN-15` deletion lines.
- On build `f2` (`evidence/logs/all_f2_normq.txt` against `all_base_normq.txt`), `c171303` and `c355915` match STAR across every file, and adding [`fix_star.diff`](fix_star.diff) (`STAR_fixD`, counting annotated short gaps in `nGap`/`lGap` at L321) makes `c171305` identical too. Equivalence checks across 11 `F2` cases and 44 variants (`evidence/logs/dup_compare.txt`, section `E3`) confirm identical outputs between the round-1 `alignA` and round-2 `sj_before` patches (`ALL-resalignB-onA.diff` keeps the `alignA` copy).
- **Untested edge cases:** `src/align/pe_overlap.rs` (L162, L265) still classifies merged-read gaps by `align_intron_min` (`--peOverlapNbasesMin` was not tested against short annotated introns), and `fix.diff` reads genomic dinucleotides rather than `sjdbMotif` for short annotated gaps (equivalent on standard canonical bases).

## Included Files

| File | Description |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq`, `reads_2.fq` | Annotation, genome FASTA, and paired-end reads decoded from `case.bin` (`c171305`) |
| `run.sh`, `observed/` | Execution script and recorded `run.log` plus patched-build logs |
| `fix.diff`, `fix_star.diff` | Patches for `rustar-aligner` (`32fbbc1` + `ALL-rustar.diff`) and STAR 2.7.11b |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, parameter-sweep tables/logs, and structured metadata |
