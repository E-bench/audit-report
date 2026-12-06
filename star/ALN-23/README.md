# ALN-23 — Paired-End Reads Discarded When Clipping Reduces One Mate to Zero Bases

Whenever 5' or 3' base trimming (`--clip3pNbases` or `--clip5pNbases`) clips one mate of a paired-end read down to zero bases while leaving sequence in its partner, STAR 2.7.11b aligns the surviving mate normally, whereas `rustar-aligner` (`32fbbc1`) skips mapping and records the pair as `"unmapped: other"` (`AS:i:0 nM:i:0 uT:A:0`). Absent from the 119-witness formal baseline, `DATAPOINTS.md`, and `ROOT_CAUSES.md`, this newly isolated defect resides in `rustar`.

In practice, 3' adapter or poly-A trimming on pairs where one mate consists entirely of adapter or poly-A bases still yields single-mate or chimeric alignments in STAR, while `rustar` discards the pair. Because unpatched `rustar` also diverges on witness `c153460` due to prior bugs (`Y4-1` chief among them), isolating this behavior requires the initial 43-patch set (`../patches/ALL-rustar.diff`). Tested standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes the discrepancy.

## Witness Execution & Build Matrix

Run [`run.sh`](run.sh) to build indices and compare alignments:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Finishing in seconds, the script writes outputs to `out/star/` and `out/rustar/`. Below is `observed/run.log` on `c153460`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	77	*	0	0	*	*	0	0	T	I	NH:i:0	HI:i:0	AS:i:15	nM:i:0	uT:A:1
< r0	141	*	0	0	*	*	0	0	TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTGTTGGTATCAATTGA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:15	nM:i:0	uT:A:1
---
> r0	77	*	0	0	*	*	0	0	T	*	NH:i:0	HI:i:0	AS:i:0	nM:i:0	uT:A:0
> r0	141	*	0	0	*	*	0	0	TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTGTTGGTATCAATTGA	************************************************************	NH:i:0	HI:i:0	AS:i:0	nM:i:0	uT:A:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

| STAR Build | rustar Build | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: 2 unique records per side in `Aligned.out.sam`; `Log.final.out` `% of reads unmapped: other` is `0.00%` vs `100.00%` |
| `STAR_ref` | `rustar_ALLRS` | Differs: 2 unique records per side in `Aligned.out.sam`; `Log.final.out` `% of reads unmapped: other` is `0.00%` vs `100.00%` |
| `STAR_ref` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |

Unmodified builds carry `_ref`; `rustar_ALLRS` adds the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 STAR fixes. Excluded diff noise—timings, `@PG`/`@CO`, mate record order, `-nan%` in `Log.final.out`, and dual-failure runs—is specified in [`../METHODS.md`](../METHODS.md).

## Code Path Divergence

During clipping in STAR (`source/ClipMate_clip.cpp` L15-27), `if (Lread>N) {...} else {Lread=0; clippedN=LreadOld;}` leaves an over-clipped partner at length `0`. Next, `source/ReadAlign_oneRead.cpp` L33-52 (L36-38) constructs the concatenated sequence with `Lread=readLength[0]+readLength[1]+1` (the surviving read plus the spacer). Both `mapOneRead` (L84) and `chimericDetection` (L96) then run using `Lread-1` for length thresholds. Seed search in `source/ReadAlign_mapOneRead.cpp` L16-23 is bypassed only when `Lread==0` (a completely clipped single-end read). If both ends of a pair are empty, `Lread` equals `1` and yields no valid seed pieces.

Conversely, `rustar` (`32fbbc1` + `ALL-rustar.diff`, `src/lib.rs` L3637-3688) checks `if m1_seq.is_empty() || m2_seq.is_empty()` under `"Skip if either mate is too short after clipping"`. It logs unmapped `Other` with `BestTr::default()` and returns before `align_paired_read`.

## Affected Reproducer Cells & Parameter Sweeps

Two independent triage passes identified 24 reproducer cells (`cells.txt`, from `../results/analysed_reproducers.tsv`) where `--clip3pNbases` or `--clip5pNbases` (`1` to `100`) equals or exceeds one partner's length.

- **First pass (20 cells)**: 12 use `--outSAMmultNmax 0` (`c000041 c000783 c002649 c006063 c006086 c006111 c008080 c008088 c008103 c051377 c051393 c051394`, differing in `Log.final.out` / `SJ.out.tab`), while 8 use `--outSAMunmapped Within` (`c153400 c153406 c153459 c153460 c156919 c156924 c157088 c157233`, differing in unmapped `AS`/`nM`/`uT` tags). Across those 20 inputs, 14 clip a 1-bp sequence by `1, 2, 3,` or `10`. Four clip a 5- or 10-bp sequence by `10` or `20`, and two clip a 100-bp sequence by `100`. STAR produces single-read alignments (`r0 73 chr1 7510 255 99M1S` on `c008103`), two loci (`c051377`, `c051394`), or scored `"too short"` / `"too many loci"` statuses (`AS:i:17 nM:i:2 uT:A:1` on `c153406`; `uT:A:3` on `c157233`).
- **Second pass (4 cells)**: Secondary flags (`chimSegmentMin`, `peOverlapNbasesMin`, `seedSearchLmax`) expose the consequence in companion files.

| Cell | Clipping Option | Mate Lengths (`r0`) | STAR Outcome | rustar Outcome |
|---|---|---|---|---|
| `c161245` | `--clip3pNbases 1 1` | `320 / 1` | Mate 1 mapped alone (`135M168N174M452N10M1S`, 2 junctions) | Unmapped `"other"` |
| `c008104` | `--clip3pNbases 10 10` | `1 / 100` | Unmapped `"too short"` | Unmapped `"other"` |
| `c000091` | `--clip3pNbases 100 100 --chimSegmentMin 12` | `320 / 18` | Unmapped `"too short"`, 1 chimeric junction | Unmapped `"other"`, no chimera |
| `c000093` | `--clip5pNbases 10 10 --chimSegmentMin 20` | `230 / 5` | Unmapped `"too short"`, 1 chimeric junction | Unmapped `"other"`, no chimera |

Boundary sweeps (`evidence/out/s05_exp.txt`) on `c153406` (50-bp and 10-bp ends, `--outSAMunmapped Within`) show full agreement at `--clip3pNbases 9 9`. Under `ALLRS`, SAM and Log outputs diverge at `10 10`, `11 11`, `0 10`, `--clip5pNbases 10 10`, and `--clip5pNbases 5 5 --clip3pNbases 5 5`, all resolving apart from `-nan%` once patched. When end 1 or both ends become empty (`50 50`, `50 0`, `--clip5pNbases 50 50`), outputs agree apart from `-nan%` throughout. On `c008103` (1-bp second end), `--clip3pNbases 1 1`, `0 1`, and `--clip5pNbases 0 1` diverge in `ALLRS` and match when patched, whereas `1 0` always agrees. Without clip options (`evidence/logs/exp.txt`, section ALN-23), the 4 second-pass cells lose this mismatch (`c008104` keeps `ALN-41`). On synthetic variant `c142020` with `--clip3pNbases 5 5` (5-bp and 100-bp ends), STAR writes `r0 137 chr1 1851 255 95M5S` while `rustar_ALLRS` writes nothing (`"other"`).

## Patch Evaluation & Downstream Interactions

Changing `||` to `&&` in [`fix.diff`](fix.diff) (`src/lib.rs`, retained once via `../../ALN-23` in `ALL-resalignB-onA.diff`) skips alignment only when both ends are empty.

- In build `c2` (`ALLRS` + `fix.diff`, `evidence/out/s04_matrix.txt`, `s08_matrix2.txt`), all 8 `Within` cases match apart from `-nan%` (`c153406` keeps `ALN-33`). Nine `--outSAMmultNmax 0` cases without intron limits now map the surviving end and unmask `ALN-35`, while `c002649 c006063 c006086` retain `ALN-14`. Full-patch builds `RB` / `RC` match on 17 cases (apart from `-nan%`), leaving `ALN-15` on `c002649`.
- In build `emptymate` (`fix.diff` + `ALN-18`, `evidence/logs/all_emptymate_normq.txt`), `c161245`, `c000091`, `c000093`, and the `c142020` variant match (`c008104` keeps `ALN-41`). Under `--outSAMunmapped Within`, `c142020` differs solely by `Y5-6` record order. Zero other test cases change.
- Regression testing (`evidence/out/regress_RC.tsv`, `evidence/out/replay_chim.txt`) restores lost chimeric junctions in `[chimSegmentMin clip3pNbases]` / `[chimSegmentMin clip5pNbases]` (`c000083 c000091 c000093 c000113`), revealing unpatched `Y7-6` CIGAR differences (`33S56M11S` / `18446744073709551615S34M67S` in STAR vs `35S56M` / `1S34M55S` in `rustar`).
- Untested paths include `align_reads_solo_pe` in `src/lib.rs`, adapter-clipping-induced empty sequences, and inputs where both ends clip to zero.

## Included Files

| Path | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF annotation and genome FASTA |
| `reads_1.fq`, `reads_2.fq` | Paired-end FASTQ mates |
| `run.sh` | Reproducer script building indices and printing diffs |
| `observed/` | `run.log` on unmodified binaries plus patched build logs |
| `fix.diff` | One-line `src/lib.rs` guard fix (`patch -p1` on `32fbbc1` after `../patches/ALL-rustar.diff`) |
| `case.bin`, `meta.json` | Fuzzer seed binary and structured witness metadata |
| `evidence/` | Logs (`evidence/logs/exp.txt`, `evidence/logs/all_emptymate_normq.txt`) |
