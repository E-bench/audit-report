# ALN-36 — Equal-Coordinate Tie-Break Under --outSAMtlen 2 Swaps Template-Length Signs

Under `--outSAMtlen 2`, when both ends of a read pair start at the exact same leftmost genomic position and mate 1 maps to the reverse strand, STAR 2.7.11b assigns `+TLEN` to the forward-strand partner (mate 2) whereas `rustar-aligner` (`32fbbc1`) assigns `+TLEN` to mate 1. Within the 119-witness formal baseline, this reproduces known entry `F6`—specifically part `(b)` (equal-start tie-breaking), while part `(a)` (STAR's SAM writer ignoring `--outSAMtlen` and always printing mode-1 `TLEN`) also participates here because witness `c154313` emits SAM.

On tie-break `(b)`, the bug lies in `rustar`; on `(a)`, STAR is inconsistent between SAM and BAM while `rustar`'s decision to apply `--outSAMtlen` in SAM is defensible. In real datasets using `--outSAMtlen 2`, any short-fragment pair whose reverse-strand mate 1 and forward-strand mate 2 share a leftmost base gets inverted `TLEN` signs. Built standalone on `32fbbc1` and run across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes the sign inversion.

## Witness Comparison & Build Matrix

Invoke [`run.sh`](run.sh) with paths to both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Finishing in seconds, execution populates `out/star/` and `out/rustar/`.

| STAR Binary | rustar Binary | Observed Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: 2 records per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALLRS` | Identical apart from mate-record ordering (`Y10-5`) |
| `STAR_ref` | `rustar_ALL2` | Identical apart from mate-record ordering (`Y10-5`) |
| `STAR_fix2` | `rustar_ALL2` | Identical apart from mate-record ordering (`Y10-5`) |

Unpatched binaries carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Standard comparison exclusions—runtime logs, `@PG`/`@CO`, mate record order, `Log.final.out` `-nan%`, and dual-failure outputs—are documented in [`../METHODS.md`](../METHODS.md).

Captured output in `observed/run.log` on `c154313`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	163	chr1	6338	255	22M1068N78M	=	6338	1760	GTCTCCAATCTTGGCACAAGACCACAATCCCTTTGTTGGCCGATGGAGGAACTGATGGATTGGTAATAACTTATATGCTAGCCGTGGACTTTTACTACTG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	83	chr1	6338	255	22M1068N115M487N68M	=	6338	-1760	GTCTCCAATCTTGGCACAAGACCACAATCCCTTTGTTGGCCGATGGAGGAACTGATGGATTGGTAATAACTTATATGCTAGCCGTGGACTTTTACTACTGCAACTCCCCGCATTCCCTAACGTTCAGCCGCTTTAGCATGCTTTGAGGAACTAATACCCAGTAGT
---
> r0	83	chr1	6338	255	22M1068N115M487N68M	=	6338	1760	GTCTCCAATCTTGGCACAAGACCACAATCCCTTTGTTGGCCGATGGAGGAACTGATGGATTGGTAATAACTTATATGCTAGCCGTGGACTTTTACTACTGCAACTCCCCGCATTCCCTAACGTTCAGCCGCTTTAGCATGCTTTGAGGAACTAATACCCAGTAGTA
> r0	163	chr1	6338	255	22M1068N78M	=	6338	-1760	GTCTCCAATCTTGGCACAAGACCACAATCCCTTTGTTGGCCGATGGAGGAACTGATGGATTGGTAATAACTTATATGCTAGCCGTGGACTTTTACTACTG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
```

## Tie-Break Logic in Transcript vs. Mate Order

Paired-end cell `c154313` (`cells.txt`, index world `w2`, from `../results/analysed_reproducers.tsv`) passes `--outSAMtlen 2` on a pair where reverse-strand read 1 (`FLAG` `83`) and forward-strand read 2 (`FLAG` `163`) both start at `chr1:6338`. Apart from `TLEN`, the row swap between `163` and `83` reflects `Y10-5`. Because read 2 lies completely inside read 1's genomic span, mode 1 and mode 2 produce the exact same magnitude (`1760`). Only the sign tie-break is tested.

In STAR, `source/ReadAlign_outputTranscriptSAM.cpp` L222-224 always emits mode-1 `TLEN` in SAM, assigning `+` to the first partner in transcript order (the forward-strand alignment) and `-` to the second. Meanwhile STAR's BAM writer (`source/ReadAlign_alignBAM.cpp` L84-88) computes `leftMostMate=(exons[0][EX_G]<=exons[iExMate+1][EX_G] ? 0 : 1)` in transcript order. At L567-575, `pBAM[8]=(imate==leftMostMate ? tlen : -tlen)` likewise awards `+` to the forward-strand alignment on equal starts.

Inside `rustar`, `paired_tlen` (`src/io/sam.rs` L1444-1460) evaluates `mate1_is_leftmost = mate1.genome_start <= mate2.genome_start` at L1456 for both SAM and BAM, handing `+` to mate 1 whenever start coordinates tie.

## Verification & Bundle Inventory

Running with default `--outSAMtlen 1` (`evidence/logs/exp1.log`) yields identical `TLEN` signs and leaves only `Y10-5` record order. Awarding leftmost status to the forward-strand partner on equal starts in [`fix.diff`](fix.diff) (tested in build `SB12`, `evidence/results.tsv`) matches STAR's `TLEN` on `c154313`. Only `Y10-5` record order remains, and no other cell changes.

| Artifact | Purpose |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF annotation and genome FASTA |
| `reads_1.fq`, `reads_2.fq` | Paired-end FASTQ inputs (mates 1 and 2) |
| `run.sh` | Builds indices, runs alignment, and prints exit codes plus diffs |
| `observed/` | Unmodified `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | Equal-start tie-break patch (`patch -p1` on `rustar` `32fbbc1`) |
| `case.bin`, `meta.json` | Raw fuzz seed and structured metadata for `c154313` |
| `evidence/` | `results.tsv` and `logs/exp1.log` |
