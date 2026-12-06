# ALN-08 — Paired-End Single-Mate Alignments Isolated in a Separate Fallback Instead of STAR's Unified Pool

When stitching paired-end reads, STAR 2.7.11b stores single-mate and two-mate transcripts inside one shared pool per window and runs `multMapSelect` and `mappedFilter` across all candidates together. In `rustar-aligner` (`32fbbc1`), single-mate transcripts are sidelined into a last-resort fallback that fires only when zero paired candidates survive, emits at most one locus (`NH:i:1`, MAPQ `255`), picks the last among equal-score ties, and checks only the minimum score threshold.

## Observed Behavior on Witness `c003685`

Execute `run.sh` in this directory:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are generated. On `c003685` (where mate 1 is `GGGCG` and only mate 2 aligns across two tied candidates), STAR emits both single-mate loci with `NH:i:2` and MAPQ `3` (`100.00%` multimapping in `Log.final.out` and `ctg19:101-220` in `SJ.out.tab`), whereas `rustar_ref` emits one single-mate locus at MAPQ `255` (`0.00%` multimapping) plus an unmapped-mate line from co-occurring [`ALN-09`](../ALN-09/). Output from `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	137	ctg19	2	3	92M9S	*	0	0	GAGGTGTCGCCATCCAAGTACGCACAAATCATACGTATATTGGGAAAGTTTGATTCCCCTGCCGTATAGTGTTCATCGGCTCCGGAGCTTCACTCGAAATT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	393	ctg19	2	3	91M5D3M120N7M	*	0	0	GAGGTGTCGCCATCCAAGTACGCACAAATCATACGTATATTGGGAAAGTTTGATTCCCCTGCCGTATAGTGTTCATCGGCTCCGGAGCTTCACTCGAAATT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
---
> r0	69	*	0	0	*	ctg19	2	0	GGGCG	IIIII	NH:i:0	HI:i:0	AS:i:90	nM:i:0	uT:A:4
> r0	137	ctg19	2	255	92M9S	*	0	0	GAGGTGTCGCCATCCAAGTACGCACAAATCATACGTATATTGGGAAAGTTTGATTCCCCTGCCGTATAGTGTTCATCGGCTCCGGAGCTTCACTCGAAATT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
1d0
< ctg19	101	220	2	2	1	0	1	3
```

Because `c003685` also triggers [`ALN-09`](../ALN-09/), building [`fix.diff`](fix.diff) alone on `rustar` `32fbbc1` across all 107 witnesses does **not** clear this witness's diff until paired with `ALN-09` (see [`../dedup/`](../dedup/)). Across the standard build matrix ([`../METHODS.md`](../METHODS.md)):

| STAR | rustar | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Aligned.out.sam` (2 records each), `Log.final.out` (`100.00%` multi vs `0.00%`), and `SJ.out.tab` |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Identical, modulo `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, modulo `-nan%` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, modulo `-nan%` (`Y10-2`) |

## Attribution and Code Comparison

- **Defect attribution:** Bug in `rustar-aligner` (`32fbbc1`).
- **Baseline correspondence:** Known mechanism **`R1`** in the 119-witness formal baseline (`DATAPOINTS.md`). Fuzzing expands `R1` with paired-over-single preference (`c003313`), last-of-ties selection, `SJ.out.tab` category shifts, and interactions with `--outFilterMultimapScoreRange` and `--alignEndsType`.

In STAR 2.7.11b:
- First, `source/stitchWindowAligns.cpp` (L232–247, L260–303) stores unpaired and paired transcripts inside the same per-window array (`trA.iFrag`, `maxScoreMate`).
- Across all windows, `source/ReadAlign_stitchPieces.cpp` (L328–330) picks `trBest` regardless of fragment count.
- During multimapper selection, `source/ReadAlign_multMapSelect.cpp` (L15–49) gathers every window transcript within `outFilterMultimapScoreRange` of `trBest` into `trMult`, setting `NH = nTr`.
- Finally, `source/ReadAlign_mappedFilter.cpp` (L8–17) enforces score, matched-base, mismatch, and `nTr > outFilterMultimapNmax` (`"mapped to too many loci"`) checks on that unified pool.

In `rustar-aligner`:
- `src/align/read_align.rs` (L947–1031) diverts unpaired working transcripts into `single_mate1_transcripts` and `single_mate2_transcripts`.
- Score-range pruning, `mappedFilter`, and `outFilterMultimapNmax` execute solely on `joint_pairs` (L1215–1225, L1278–1314, where a comment at L1278–1281 erroneously assumes an unpaired hit can never be `trBest`).
- Only when `joint_pairs` is empty does the fallback at L1316–1393 run `max_by_key(|t| t.score)` (picking the last tied candidate). One `HalfMapped` hit is returned after checking only the score threshold; `src/lib.rs` (L3788–3798, L3874–3900) logs `record_alignment(1, ...)` for `results.first()`, and `src/io/sam.rs` (L565) hardcodes `n_alignments = 1`.

## Multi-Campaign Manifestations and Validation

### 1. Twenty Default-Parameter Paired-End Cells
In 20 paired-end cells (`../results/analysed_reproducers.tsv`), one read end is 1–12 nt long (unalignable) while the longer end alone clears `0.66 * (len1 + len2)`. Running each FASTQ file standalone across 40 single-end control runs (`evidence/job_se.sh`, `evidence/results_se_ref.tsv`) yields byte-identical SAM, `SJ.out.tab`, and `Log.final.out` counters between STAR and `rustar_ref` in every cell (`c002957` file 1 gives 8 records in both; `c003330` file 1 gives 0 in both). Stitching itself agrees completely. Paired reporting diverges in three ways alongside [`ALN-09`](../ALN-09/), explaining every `align/PE | SJ: ...` group:

| Variant | STAR output | `rustar_ref` output | Affected cells (reads) |
|---|---|---|---|
| Multiple single-mate hits in score range | Emits all (`NH:i:n`, MAPQ `3/1/0`) | Emits last tied hit (`NH:i:1`, MAPQ `255`) | `c002503 c002493 c002499 c002519 c003085 c003280 c003277 c003500 c003514 c003655 c003621 c003685 c003606`; `r1` of `c002957 c003005 c003501 c003505` |
| `> 10` (`--outFilterMultimapNmax`) single-mate hits | Unmapped (`"mapped to too many loci"`) | Emits 1 hit (`NH:i:1`, MAPQ `255`) | `c003330 c003337`; `r0` of `c002957 c003005 c003501 c003505` |
| Single mate outscores best pair beyond range | Single mate `89 chr1:11964 7S54M124N97M158N162M` (`AS:i:315`) | Pair `83 chr1:12182 101S57M158N162M` + `163 12M` (`AS:i:231`) | `c003313` |

Prototype [`fix.diff`](fix.diff) (`read_align.rs`, `sam.rs`, `lib.rs`) computes the score range jointly across pairs and unpaired transcripts. When zero pairs survive in range, unpaired candidates pass through `mult_map_order`, `mappedFilter` (`Lread - 1 = len1 + len2`), and the `outFilterMultimapNmax` check. Compiled via `cargo build --release --offline --locked` (no LTO, 16 codegen units; `evidence/runall.sh`):
- Standalone `ALN-08/fix.diff` (`evidence/results_s2.tsv`) makes `c003330` and `c003337` match STAR completely, brings mapped records, `SJ.out.tab`, and `Log.final.out` into parity on the other 18 cells (leaving [`ALN-09`](../ALN-09/)), and leaves the other 25 cells unchanged.
- Combining `ALN-08/fix.diff` + `ALN-09/fix.diff` (`results_s23.tsv`) makes 20 of 20 `ALN-08` cells match STAR including record order, and all five patches (`results_all.tsv`) resolve 45 of 45. All 144 seed-corpus inputs (`seeds/align/*.bin` on `worlds_b` via `srf_tool sig` and `replay` with and without `SRF_NOPARAMS=1`) preserve their 76 clean and 68 `Y10-5` signatures.
- **Prototype scope limits:** Pools where both paired and unpaired transcripts survive inside the score range still report pairs only. STARsolo paired-end output (`src/lib.rs` L3279–3306) still emits `first()`, and `--outSAMmultNmax`, `--outSAMprimaryFlag AllBestScore`, `GeneCounts` (`Y7-2`), and transcriptome output remain unadapted.

### 2. Widened Score-Range and `EndToEnd` Cells (`c160980 c161098 c163067`)
Under `--outFilterMultimapScoreRange 1000` (`c161098`, `c163067`) or `--alignEndsType EndToEnd` (`c160980` `r1`, plus `c162962` `r0` alongside `ALN-12`), mixed pools appear directly (`evidence/extra.log` on `rustar_ALL6` with `--outFilterMultimapNmax 100000`):

| Cell / read | STAR pair records | STAR single-mate records | STAR `NH` | `rustar` pair records | `rustar` `NH` |
|---|---|---|---|---|---|
| `c161098` `r0` | 4 | 12 | 14 (`> 10` without cap override: unmapped) | 4 | 2 |
| `c161098` `r1` | 6 | 18 | 21 (`> 10` without override: unmapped) | 6 | 3 |
| `c161098` `r2` | 4 | 2 (`345 chrUn_gl000220 8M92S`, `7M93S`) | 4 | 4 | 2 |
| `c163067` `r0` | 14 | 19 | 26 (`> 10` without override: unmapped) | 14 | 7 |
| `c163067` `r1` | 4 | 2 (primary `89 chr2:7077 16S148M452N156M` AS 304) | 4 | 0 (score-36 pair fails `"too short"`) | — |

On `c160980` `r1` (`EndToEnd`; `r0` is [`ALN-11`](../ALN-11/)), STAR rejects the forced 27-mismatch single-mate alignment (`"too many mismatches"`), whereas `rustar`'s fallback skips mismatch filtering and writes `137 chr2:4437 86M655N109M AS:141 nM:27` plus `69` (`ALN-09`). Under default parameters (`evidence/default_variant.txt`), `c161098` matches cleanly and `c163067` reduces to standard `R1`/`ALN-09`.

## Practical Impact, Full Fix, and Files

Untrimmed equal-length read pairs rarely reach `0.66 * (len1 + len2)` on one mate alone, whereas adapter-trimmed pairs with one short mate—or pipelines widening `--outFilterMultimapScoreRange` for repeat/TE quantification—see inflated MAPQ `255` unique counts and altered `SJ.out.tab` columns. A complete fix merges paired and single-mate transcripts into one pool before `multMapSelect` and `mappedFilter`.

| File | Description |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq`, `reads_2.fq` | Annotation, genome FASTA, and paired-end reads (`c003685`) |
| `run.sh`, `observed/` | Reproduction script and output logs across reference and patched builds |
| `fix.diff` | Prototype `rustar-aligner` patch (`32fbbc1`) covering single-mate-only pools |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, SE control / build tables, and structured metadata |
