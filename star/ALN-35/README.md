# ALN-35 — Half-Mapped Read Pairs Bypass --outSAMmultNmax, Misorder Mates, and Ignore KeepPairs

For paired-end reads in which only one partner aligns (STAR `unmapType 4`), `rustar-aligner` (`32fbbc1`) departs from STAR 2.7.11b's `writeSAM` contract in three ways: `--outSAMmultNmax` is ignored completely (emitting alignments at `0` and all loci at `1`), the unmapped partner's SAM line precedes mapped lines whenever mate 2 is the aligned read, and `--outSAMunmapped Within KeepPairs` behaves identically to `Within`. Overall this multi-part defect in `rustar` is new outside the 119-witness formal baseline, while its mate-ordering sub-issue corresponds to baseline ID `Y5-6`.

Although already present in `32fbbc1`, the bug stays hidden on unpatched runs until `ALN-01`, `ALN-08`, and `ALN-11` (`../patches/ALL-rustar.diff`) allow `rustar` to recover the single-mate alignment (`Y4-1` and related issues dominate `_ref`). Standalone verification of [`fix.diff`](fix.diff) on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses ([`../dedup/`](../dedup/)) resolves the witness divergence.

## Half-Mapped Output Discrepancies

Fourteen reproducer cells (`cells.txt`, from `../results/analysed_reproducers.tsv`) exercise `--outSAMmultNmax` (`0` in recorded cells, `1` in sweeps) and `--outSAMunmapped` (`Within` / `Within KeepPairs`). Five surface directly on `rustar_ALLRS` (`c000033 c000039 c000703 c000706 c047868`, where `rustar` emits 1 SAM record and STAR emits 0), while nine sit behind `ALN-23` (`c000041 c000783 c006111 c008080 c008088 c008103 c051377 c051393 c051394`, emitting records under `--outSAMmultNmax 0` once `ALN-23` is patched alone).

Across `c000033` and `c051394` (tested with `--clip5pNbases 1 1` on build `c2 = ALLRS + ALN-23`, `evidence/out/s07_exp2.txt`), all three deviations appear clearly:

| Option Combination | STAR 2.7.11b | `rustar_ALLRS` / `c2` |
|---|---|---|
| `--outSAMmultNmax 0` | No SAM record | Emits mapped record(s), such as `r0 153 chr1 8734 255 50M290N40M` (`c000033`) |
| `--outSAMmultNmax 1` (2 single-mate loci) | 1 record (`NH:i:2`) | Both records |
| `--outSAMmultNmax 0 --outSAMunmapped Within` | Unmapped partner only (`r0 69 * 0 0 * chr1 2 0 G I ... uT:A:4`) | Unmapped partner plus both mapped records |
| `--outSAMunmapped Within` (mate 2 mapped) | Mapped first, unmapped last (`137`, `393`, `69`) | Unmapped first (`69`, `137`, `393` — `Y5-6`) |
| `--outSAMunmapped Within` (mate 1 mapped, 2 loci) | `73`, `329`, `133` | `73`, `133`, `329` |
| `--outSAMunmapped Within KeepPairs` (2 loci) | Unmapped after each hit, `0x100` on second (`137`, `69`, `393`, `325`) | Same as `Within` (`69`, `137`, `393`) |

Tracing intermediate builds in `evidence/out/s09_which.txt` (`ref`, `S3`, `S23 = ALN-08+S3`, `O1 = ALN-01`, `ALL6`, `ALL11`, `ALLRS`) shows `c000703` and `c000706` surfacing in `S23`, `ALL6`, `ALL11`, and `ALLRS`. Meanwhile `c000039` and `c047868` (`w3`) surface in `O1`, `ALL11`, and `ALLRS`, whereas `c000033` surfaces in `ALLRS`. Because `rustar_O1` adds only the `winBinNbits` cap to `32fbbc1`, the original one-record branch (`src/lib.rs` L3875-3899 in `32fbbc1`) already ignored `--outSAMmultNmax`. Thus `ALN-08`'s loop inherited the omission rather than introducing a regression.

## Source Comparison: writeSAM vs. Half-Mapped Builders

In STAR (`source/ReadAlign_outputAlignments.cpp`, `writeSAM`), L168 computes `nTrOutWrite=min(P.outSAMmultNmax,nTrOutSAM)`. Lines L170-181 then write the first `nTrOutWrite` transcripts (paired and single-mate alike), appending the unmapped partner right after each single-mate alignment when `keepPairs` is enabled (L178-180). After that loop (L209-219), if `trBest` has one mate (`unmapType=4`) and plain `Within` (not `KeepPairs`) is set, STAR emits the unmapped partner once from `trBest` regardless of `nTrOutWrite`. That explains the lone unmapped line at `--outSAMmultNmax 0`. Inside `source/ReadAlign_outputTranscriptSAM.cpp` L30-32, `0x100` is added to an unmapped partner accompanying a secondary hit strictly under `keepPairs`.

Conversely, `rustar` (`32fbbc1` + `ALL-rustar.diff`, `src/lib.rs` L3916-3955) writes every single-mate alignment without reading `out_sam_mult_nmax`. Only `src/io/sam.rs` L187, L336, and L437 check that limit for single-end and both-mapped pairs. Meanwhile `build_half_mapped_records_multi` (`src/io/sam.rs` L541-591) emits the unmapped partner on the first hit only. Finally, `build_half_mapped_records` (L818-829) hardcodes `"mate1 first, mate2 second"`, and `WithinKeepPairs` (`src/params/sam.rs` L537) behaves identically to `Within`.

## Patch Matrix & Edge-Case Caveats

Updating `src/lib.rs` and `src/io/sam.rs` in [`fix.diff`](fix.diff) enforces `writeSAM` semantics. Written hits are capped at `min(outSAMmultNmax, n)`, and mapped lines precede unmapped ones. Under `KeepPairs`, every written alignment is followed by an unmapped record (`0x100` on non-primary); under plain `Within`, one trailing unmapped record is emitted from `results[0]`.

Experimental checks (`evidence/out/s04_matrix.txt`, `s08_matrix2.txt`, `s05_exp.txt`, `s07_exp2.txt`) verify all combinations.

- Build `c1` (`ALLRS` + `fix.diff`) makes `c000033 c000039 c000703 c000706 c047868` match STAR. Full-patch builds `RB` / `RC` resolve the 9 `ALN-23`-gated cases that diverged in `c2`.
- Across an 18-run grid on `c051377` (mate 1 mapped, 2 loci) and `c051394` (mate 2 mapped, 2 loci) crossing `--outSAMunmapped` (`None`, `Within`, `Within KeepPairs`) with `--outSAMmultNmax` (unset, `0`, `1`), 16 of 18 runs fail in `c2` (all except `None` with `multNmax` unset). All 18 match in `RC`.
- Both `c000033` and `c158527` match under `Within` and `Within KeepPairs` in `RC`. On the `Y5-6` reproducer (`../../../Y5-6`), record order diverges in `ALLRS` and matches in `RB`.
- Two subtle edge cases remain untested. First, BAM output was not run: STAR's unsorted BAM matches SAM, whereas sorted BAM (L221-231) writes the unmapped record once even with `KeepPairs`, while `fix.diff` applies SAM rules across writers. Second, under plain `Within`, `fix.diff` builds the unmapped record from `results[0]`, whereas STAR uses `trBest`—which can be a different tied-score locus when `multMapSelect` (L62-69) reorders best hits under `--outSAMmultNmax`.

## Reproducing Witness c047868

Run [`run.sh`](run.sh) with paths to both aligners:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, outputs appear in `out/star/` and `out/rustar/`.

| STAR Binary | rustar Binary | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: `Log.final.out` `% of reads unmapped: too short` is `0.00%` vs `50.00%`; `SJ.out.tab` differs |
| `STAR_ref` | `rustar_ALLRS` | Differs: `Aligned.out.sam` has 0 STAR records vs 1 `rustar` record |
| `STAR_ref` | `rustar_ALL2` | Identical |
| `STAR_fix2` | `rustar_ALL2` | Identical |

Unmodified builds carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust fixes, and `STAR_fix2` applies all 13 STAR fixes (see [`../METHODS.md`](../METHODS.md) for ignored diff fields). Recorded `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
1d0
< ctg19	101	220	2	2	1	1	0	5
```

| Entry | Contents |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF annotation and genome FASTA |
| `reads_1.fq`, `reads_2.fq` | Paired-end FASTQ mates |
| `run.sh` | Builds indices, runs alignment, and prints exit codes plus diffs |
| `observed/` | Baseline `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | Half-mapped `writeSAM` patch (`patch -p1` on `32fbbc1` after `../patches/ALL-rustar.diff`) |
| `case.bin`, `meta.json` | Binary fuzz input and structured metadata for `c047868` |
| `evidence/` | Supporting analysis directory |
