# ALN-16 — Proper-Pair Flag `0x2` Cleared by Outer-Span Check Under `--alignMatesGapMax`

In STAR 2.7.11b, `--alignMatesGapMax` bounds only the inter-mate gap inside the stitcher and plays zero role in setting SAM flag `0x2` (proper pair). Because `rustar-aligner` (`32fbbc1`) also tests `max(ends) - min(starts) <= alignMatesGapMax` inside `check_proper_pair`, overlapping mates of unequal length can survive `try_pair_transcripts` yet lose their `0x2` bit (`FLAG` `81/161` instead of `83/163`). Within the 119-witness formal baseline, this defect matches **`F1`** at its second code site.

## Classification and Trigger Conditions

- **Defect attribution:** Bug in `rustar-aligner` (`32fbbc1`, `src/align/read_align.rs`).
- **Baseline correspondence:** Known root cause **`F1`** in the 119-witness formal baseline (`DATAPOINTS.md`). Whereas `F1` originally documented pairs dropped outright by `try_pair_transcripts`, witness `c141499` isolates the second `F1` location (`check_proper_pair`) where the pair survives with `0x2` cleared.
- **Trigger:** Any run with `--alignMatesGapMax N > 0` (`100` in `c141499`) on a pair whose outer span `max(mate ends) - min(mate starts)` exceeds `N` while `right.genome_end - left.genome_start <= N` still passes—occurring whenever the `left` mate extends past the `right` mate's 3' end.
- **Standalone patch check:** Applying [`fix.diff`](fix.diff) (`patch -p1` on `rustar` `32fbbc1`) standalone across all 107 witnesses removes the divergence on `c141499`; see [`../dedup/`](../dedup/).

## Output Divergence and Build Matrix

To reproduce witness `c141499` locally:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are written. Mate 2 (`100M`) and mate 1 (`119M15S`) both start at `KI270728.1:4344` (`TLEN` `119`). STAR sets `0x2` (`163` / `83`), whereas `rustar_ref` clears `0x2` (`81` / `161`, alongside `Y10-5` mate-record ordering), as recorded in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	163	KI270728.1	4344	255	100M	=	4344	119	ATTGCATCTTTTAAACTTCATTTTGAACGTCTGGTCCGCCCTGTCTTTTTTAGAGTGTCCCTCCCCCTGCACCTAGAGCAAGCGATAAAGAATCATGCGA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	83	KI270728.1	4344	255	119M15S	=	4344	-119	ATTGCATCTTTTAAACTTCATTTTGAACGTCTGGTCCGCCCTGTCTTTTTTAGAGTGTCCCTCCCCCTGCACCTAGAGCAAGCGATAAAGAATCATGCGACCCGACGGCTTGTTGACCACTAGCACGCTCGGCG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
---
> r0	81	KI270728.1	4344	255	119M15S	=	4344	-119	ATTGCATCTTTTAAACTTCATTTTGAACGTCTGGTCCGCCCTGTCTTTTTTAGAGTGTCCCTCCCCCTGCACCTAGAGCAAGCGATAAAGAATCATGCGACCCGACGGCTTGTTGACCACTAGCACGCTCGGCG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
> r0	161	KI270728.1	4344	255	100M	=	4344	119	ATTGCATCTTTTAAACTTCATTTTGAACGTCTGGTCCGCCCTGTCTTTTTTAGAGTGTCCCTCCCCCTGCACCTAGAGCAAGCGATAAAGAATCATGCGA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Build comparisons follow [`../METHODS.md`](../METHODS.md):

| STAR | rustar | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Aligned.out.sam` (`163/83` against `81/161`) |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Identical, apart from mate record order (`Y10-5`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, apart from mate record order (`Y10-5`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, apart from mate record order (`Y10-5`) |

## Internal Mechanics and Parameter Sweep

In STAR 2.7.11b:
- Inside `source/stitchAlignToTranscript.cpp` (L354–356), `alignMatesGapMax` limits only the unaligned gap between the end of the upstream read and the start of the downstream partner (already ported in `rustar` at `src/align/stitch.rs` L1219–1223).
- Inside `source/ReadAlign_outputTranscriptSAM.cpp` (L78–84), flag `0x2` is set on every joint paired transcript unless one read protrudes past its partner, with zero distance check.

In `rustar-aligner` (`src/align/read_align.rs`):
- First, `try_pair_transcripts` (L1434–1437) rejects any pair where `right.genome_end - left.genome_start > alignMatesGapMax` (producing the original `F1` pair-loss symptom). On `c141499` (`cells.txt`), both ends start at `4344`; read 1 (`119M`) is assigned `left` and read 2 (`100M`) is assigned `right`, so `right.genome_end - left.genome_start = 100 <= 100` passes.
- Next, `check_proper_pair` (L1467–1487) tests `genomic_span <= alignMatesGapMax` with `genomic_span = max(ends) - min(starts) = 119`. Because `119 > 100`, `is_proper_pair` (L1451, emitted by `src/io/sam.rs` L1912) becomes `false`.

Sweeping `--alignMatesGapMax` on `c141499` (`evidence/variants.log`, section `ALN-16`) demonstrates all three regimes on `rustar_ref`:

| `--alignMatesGapMax` | STAR 2.7.11b | `rustar_ref` |
|---|---|---|
| `1` | Mapped, `163 / 83` | Pair unmapped (`"too short"`, classic `F1`) |
| `100`, `118` | Mapped, `163 / 83` | Mapped, `161 / 81` (`0x2` cleared) |
| `119`, `120` | Mapped, `163 / 83` | Mapped, `163 / 83` |

[`fix.diff`](fix.diff) deletes the redundant span check in `try_pair_transcripts` and makes `check_proper_pair` return `true`, leaving STAR's stitcher gap check (`src/align/stitch.rs` L1219–1223) in charge. Built as `f1`, `rustar` matches STAR across `1`, `100`, and `118` (modulo `Y10-5` mate order) while changing zero other analyzed reproducers (`../results/analysed_reproducers.tsv`).

## Real-Data Scope and Included Files

Pipelines passing large ENCODE-style limits (`--alignMatesGapMax 1000000`) rarely see a mapped pair exceed that outer span, whereas tight mate-gap caps drop valid pairs (`F1`) or strip `0x2` from overlapping unequal-length mates—filtering them out of `samtools view -f 2` workflows.

| File | Description |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq`, `reads_2.fq` | Annotation, genome FASTA, and paired-end reads decoded from `case.bin` (`c141499`) |
| `run.sh`, `observed/` | Execution harness and captured `run.log` plus patched-build logs |
| `fix.diff` | `rustar-aligner` patch (`32fbbc1`) removing post-stitch span checks |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, parameter-sweep logs, and structured metadata |
