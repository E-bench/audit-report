# ALN-42 — Literal `-0` Template Length Printed by STAR's Text SAM Writer

Whenever a pair reconstructed via `--peOverlapNbasesMin` yields a mode-1 template length of zero, STAR 2.7.11b formats the second mate's TLEN column as `-0` in text SAM because it streams the minus sign separately from the unsigned magnitude. Absent from the 119-witness formal baseline (neither **F6** nor **F7** noted it), this newly identified cosmetic defect belongs to STAR. Standard integer `0` is emitted by `rustar-aligner` (`32fbbc1`). Neither codebase received a patch.

## Geometry & Source-Code Cause

Reaching a computed mode-1 TLEN of zero requires protruding mates where the second mate's last exon ends on the exact genomic base where the first mate's first exon starts. Upstream permits that layout only after overlap merging (`--peOverlapNbasesMin 1` in cell `c142150` from `../results/analysed_reproducers.tsv`). Within `c142150`, forward mate 1 (`50S270M` at `11731`) and reverse mate 2 (`298M22S` at `11433`) satisfy `11433 - 1 + 298 - (11731 - 1) = 0`.

- **Upstream C++ (`source/ReadAlign_outputTranscriptSAM.cpp` L222–224):** writes `<< (imate==0? "":"-") << trOut.exons[trOut.nExons-1][EX_G]+trOut.exons[trOut.nExons-1][EX_L]-trOut.exons[0][EX_G]`, prepending `"-"` as a literal string on `imate != 0` ahead of `0`. Had the final exon ended left of the initial start, that unsigned expression would wrap into a massive integer (unobserved in campaign cells).
- **Rust port (`src/align/read_align.rs` L1490–1513, `src/io/sam.rs`):** `calculate_insert_size` returns a signed integer formatted numerically as `0`.

Because binary BAM encodes TLEN as a 32-bit signed integer and SAM parsers such as `htslib` parse `-0` as `0`, STAR's BAM writer cannot exhibit this quirk. Real-world impact is therefore negligible. Upstream could fix it by formatting a signed integer, while `rustar-aligner` needs only documentation.

## Multi-Bug Interaction & Build Matrix

Input `c142150` simultaneously triggers [ALN-39](../ALN-39/) (`AS` 568 vs 566), [ALN-40](../ALN-40/) (FLAG `97/145` vs `99/147`), and [ALN-41](../ALN-41/) (`Log.final.out` insertion average length `71.00` vs `0.00`). Once [ALN-39](../ALN-39/) and [ALN-40](../ALN-40/) are patched (builds `SB79` and `ALL` in `evidence/results.tsv`, as well as `rustar_ALLRS` and `rustar_ALL2`; see [`../METHODS.md`](../METHODS.md)), `-0` vs `0` on mate 2 becomes the sole remaining SAM difference:

| STAR Binary | rustar Binary | Observed Comparison |
|---|---|---|
| `STAR_ref` (stock) | `rustar_ref` (stock) | `Aligned.out.sam`: 2 STAR-only, 2 rustar-only; `Log.final.out`: Insertion average length `71.00` vs `0.00` |
| `STAR_ref` | `rustar_ALLRS` (43 patches, `../patches/ALL-rustar.diff`) | `Aligned.out.sam`: 1 STAR-only, 1 rustar-only (`-0` vs `0`); `Log.final.out`: Insertion average length `71.00` vs `0.00` |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | `Aligned.out.sam`: 1 STAR-only, 1 rustar-only; `Log.final.out`: Insertion average length `71.00` vs `0.00` |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | `Aligned.out.sam`: 1 STAR-only, 1 rustar-only; `Log.final.out`: Insertion average length `71.00` vs `0.00` |

## Reproduction & Captured Log

Execute `./run.sh` to index `genome.fa` and align `reads_1.fq` / `reads_2.fq` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Artifact | Role |
|---|---|
| `genome.fa`, `reads_1.fq`, `reads_2.fq`, `case.bin` | Reference sequence, paired FASTQ reads, and source fuzzing case |
| `run.sh` | Wrapper running `genomeGenerate` and `alignReads` for both tools |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched comparison logs, experiment summaries, and JSON metadata |

Unmodified output from `observed/run.log` (harness diffs skip `@PG`/`@CO`, wall times, `-nan%`, mate order, and mutual-error runs):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	97	chr1	11731	255	50S270M	=	11433	0	TGCTGCCTATATCGCTGGATGCGAGACTGGCTACGCCGACTTCGTTACAAAAGGGTGAAAGTGACATACATCCGATAGCTGAATTAGAAGTTGGAGGGCCTGAAGGGAGTATCGGCGTGACGGGTTGTTGCGCTGCGCGTGTAGATGGCGCGTACGAGATTTGATCTCTCGGTACCCGG
< r0	145	chr1	11433	255	298M22S	=	11731	-0	CTACGTGCAACTCTCTGTACAATGACTGATCGTGTGGTTTCTATCTCGCCTTATTCCAATTTAATTTCCGGTCATATGCAGAGCCCATGCTAAACTCATTAGATATACGATACTGCGGCGACCGAGCCTTCTGTCTACTAGGCATCTGTGTGTATATCCCCAATATAGAGCGCGCGC
---
> r0	99	chr1	11731	255	50S270M	=	11433	0	TGCTGCCTATATCGCTGGATGCGAGACTGGCTACGCCGACTTCGTTACAAAAGGGTGAAAGTGACATACATCCGATAGCTGAATTAGAAGTTGGAGGGCCTGAAGGGAGTATCGGCGTGACGGGTTGTTGCGCTGCGCGTGTAGATGGCGCGTACGAGATTTGATCTCTCGGTACCCGG
> r0	147	chr1	11433	255	298M22S	=	11731	0	CTACGTGCAACTCTCTGTACAATGACTGATCGTGTGGTTTCTATCTCGCCTTATTCCAATTTAATTTCCGGTCATATGCAGAGCCCATGCTAAACTCATTAGATATACGATACTGCGGCGACCGAGCCTTCTGTCTACTAGGCATCTGTGTGTATATCCCCAATATAGAGCGCGCGCG
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```
