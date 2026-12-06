# ALN-01 — Uncapped `winBinNbits` on Small-Contig Indexes Corrupts Seed Clustering and Downstream Counts

When an index is built with `--genomeChrBinNbits` below `16`, `rustar-aligner` (`32fbbc1`) fails to clamp its mapping-time `winBinNbits` parameter to the index bin width. Multiple small contigs then collapse into a single `65,536`-base window bin, causing seed clustering to overwrite earlier windows and discard valid alignments. Within the 119-witness formal baseline (`DATAPOINTS.md`), this defect shares the exact root cause of **`Y4-1`**, which previously noted only overly permissive intron lengths on single-chromosome tests; multi-contig seed loss is undocumented in both `DATAPOINTS.md` and `rustar-aligner`'s `DIVERGENCE.md`.

- **Defect attribution:** `rustar-aligner` (`32fbbc1`) bug (incomplete port of index parameter loading and window-bin clamping).
- **Baseline correspondence:** Known mechanism **`Y4-1`** in the 119-witness formal baseline, newly linked to multi-contig alignment loss and `Solo.out` divergence.
- **Trigger conditions:** Any index generated with `--genomeChrBinNbits < 16` (fuzz world `w3` uses `--genomeChrBinNbits 10` across ~20 short contigs) paired with reads whose anchor seeds hit two or more contigs sharing one `2^16`-base bin on the same strand. Mapping flags require no changes (`<default>` in 10 cells, `outSAMunmapped` in 5, `quantMode` in 6, plus `outSAMmultNmax 0`, `chimSegmentMin`, `outReadsUnmapped`, `alignWindowsPerReadNmax`, `outSAMmultNmax 2`, and STARsolo options).
- **Patch verification:** Applying [`fix.diff`](fix.diff) (`patch -p1` against `rustar-aligner` `32fbbc1`) standalone across all 107 witnesses eliminates the discrepancy for witness `c295438` (see [`../dedup/`](../dedup/)).

## Source-Level Mechanism

During index loading in STAR 2.7.11b, `source/Genome_genomeLoad.cpp` (L103–107) reads `pGe.gChrBinNbits` directly from `genomeParameters.txt`. Lines 380–391 recalculate `winBinNbits` only if `alignIntronMax` or `alignMatesGapMax` is nonzero, yet lines 393–397 execute unconditionally: `if (P.winBinNbits > pGe.gChrBinNbits) P.winBinNbits = pGe.gChrBinNbits;`. On every `w3` run, STAR's `Log.out` records `winBinNbits=16 > pGe.gChrBinNbits=10 redefining: winBinNbits=10`. Because contig starts are padded to multiples of `2^gChrBinNbits`, no window bin ever crosses a chromosome boundary—an invariant relied upon by `source/ReadAlign_createExtendWindowsWithAlign.cpp` (L10–68, testing `wB[aBin]==uintWinBinMax` and indexing `chrBin[aBin>>P.winBinChrNbits]`) and `source/ReadAlign_assignAlignToWindow.cpp` (L8–10, indexing `winBin[aStr][a1>>P.winBinNbits]`).

By contrast, `rustar-aligner` breaks that invariant in three places:

1. In `src/params/mod.rs` (L1728–1741), `redefine_window_params` returns early at L1739 whenever `alignIntronMax == 0 && alignMatesGapMax == 0`, bypassing the clamp at L1754–1757.
2. At `src/lib.rs` (L412–414), `redefine_window_params` inspects CLI parameters whose `genome_chr_bin_nbits` remains at the command-line default `18`; `loaded_genome_params` in `src/index/mod.rs` (L511–533) parses the index value solely to rewrite `genomeParameters.txt`, so even non-default intron settings fail to clamp against the index.
3. Inside `src/align/stitch.rs`, `cluster_seeds` (L671–712, L750–767) keys `win_bin` by `(strand, bin)` while computing chromosome bin bounds at L789–799 via `chr_start >> 16` and `(chr_end >> 16) - 1`. When an anchor lands on a different contig within the same `65,536`-base bin, `window.chr_idx == chr_idx` fails, creating a fresh window and overwriting `win_bin.insert((strand, anchor_bin), new_idx)`. During seed assignment at L876–881, lookups through `win_bin.get(&(strand, seed_bin))` resolve exclusively to the last-created window per strand; seeds on earlier contigs fail the chromosome check (`_ => continue`) and vanish, leaving earlier windows empty.

World `w3` packs 20 contigs (60–900 nt each, padded to `1,024` bases, ~21 kb total) entirely inside bin `0` of `2^16`. Consequently, only the final anchor window per strand retains seeds.

Two debug traces illustrate this loss directly. For `c237159` (single-end, 100 nt; `--readNameFilter r0` in `evidence/c237159_rustar_ref_debug.txt`), `r0` carries 11 seeds including a unique 80-base seed across read positions 19–98 (`0 ctg6:751 99M1S NH:1 AS:95` in STAR), yet only the final 7-mer anchor (`n_rep=3`) survives into stitching:

```
cluster[0]: chr=ctg5, is_reverse=false, seeds=1   wa[0]: read_pos=93, len=7, n_rep=3
cluster[1]: chr=ctg1, is_reverse=true,  seeds=1   wa[0]: read_pos=93, len=7, n_rep=3
```

Both resulting 7-base transcripts fail `mappedFilter` as `"too short"`. Similarly, on `c339116` (`r0`, 45 nt, 12 seeds), an instrumented `STAR_DBG` trace vs. `--readNameFilter` shows `rustar` keeping only STAR's windows 12 and 13:

```
STAR   (STAR_DBG trace): nW=14 windows (ctg13-, ctg19+, ctg12-, ctg5-, ... , ctg3-, ctg3+); best: window 0, [18,13921,27] score 26
rustar (--readNameFilter): Clusters: 2 clusters  ctg3 (-) 1 seed, ctg3 (+) 1 seed; best score 5
```

## Witness Reproduction and Observed Diff

Run the bundled witness (`c295438`) from this directory:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution finishes in a few seconds and populates `out/star/` and `out/rustar/`. Unmodified binaries diverge in both `Aligned.out.sam` (1 record unique to each aligner) and `Log.final.out` (`Average mapped length: 12.00` in STAR vs. `8.00` in `rustar`), as captured in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	16	ctg4	13	255	12M	*	0	0	GTGCTGGGGGAT	IIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:11	nM:i:0
---
> r0	16	ctg2	24	255	8M4S	*	0	0	GTGCTGGGGGAT	IIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:7	nM:i:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Across the standardized build matrix (defined alongside comparison exclusions—logs, timings, `@PG`/`@CO` headers, `Log.final.out` `-nan%` lines, mate record order, and dual-failure runs—in [`../METHODS.md`](../METHODS.md)), every patched `rustar` build resolves the witness:

| STAR build | rustar build | Outcome |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | Differs: `Aligned.out.sam` (`ctg4:13 12M` vs `ctg2:24 8M4S`); `Log.final.out` mapped length `12.00` vs `8.00` |
| `STAR_ref` | `rustar_ALLRS` (first 43 patches, `../patches/ALL-rustar.diff`) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical |

## Multi-Campaign Manifestations and Experimental Evidence

Three separate fuzzing campaigns encountered `ALN-01` across analyzed reproducers (`../results/analysed_reproducers.tsv`, listed per subset in `cells.txt`).

### 1. STARsolo Reproducers (49 `w3` Cells)
Out of 55 STARsolo cells (50 in `w3`), 49 exhibit this bug (every `w3` cell except `c446569`), and in 43 it is the sole root cause. Divergent SAM alignments propagate into `Features.stats`, `Summary.csv`, `raw/matrix.mtx`, `filtered/*` (including presence/absence of `filtered/`), `UniqueAndMult-*.mtx`, `UMIperCellSorted.txt`, and Velocyto/SJ matrices. Short 12-nt reads lose loci or drop to inferior hits (`c388700`: NH 8 vs. NH 4; `c452485`: `ctg13:1 12M` AS 11 vs. two hits at AS 7 and 6), while 15–192 nt reads mapped uniquely by STAR (`c388795` `ctg19:428 1S99M`; `c418541` `3S39M120N150M`) go unmapped as `"too short"` in `rustar`. Twenty cells also show `-nan` vs. `0` in `Summary.csv` (in either direction) simply because one aligner counts zero reads (`0/0 = -nan`); `rustar` formats `-nan`, `-inf`, and `inf` identically to STAR (`src/solo/count.rs` L2276–2282, unguarded divisions L2425–2473; e.g., `c450348` prints `Sequencing Saturation,-nan` in both), confirming there is no solo counterpart to `Y10-2`.

Experiments in `evidence/cluster_logs/` confirm attribution:
- Stripping `--solo*` flags (`nosolo.txt`) leaves the SAM differences unchanged across all 53 runnable cells.
- Passing `--winBinNbits 10` at mapping time (`cmp_wb10.txt`) makes SAM output identical in all 53 cells and `Solo.out` identical in 43 of 49.
- Rebuilding indexes with `--genomeChrBinNbits 18` (`cmp_cb18.txt`) equalizes SAM records across all 53 cells (matching STAR's original alignments), leaving only `SOLO-01` through `SOLO-06`.
- Applying [`fix.diff`](fix.diff) (`cmp_O1.txt`) produces identical SAM output in all 53 runnable cells and identical `Solo.out` in 43 of 49, leaving secondary solo causes in 6 cells (`SOLO-01`: `c388700 c388795 c410546`; `SOLO-02`: `c407768 c419355`; `SOLO-03`: `c459072`) while leaving the 5 non-`w3` cells untouched. (Whether `rustar`'s solo layer matches STAR on `rustar`'s pre-fix alignments could not be tested because STAR never emits them.)
- Running `rustar_ALL6` (`cmp_all6.txt`) matches `rustar_ref` on all 54 runnable cells, ruling out `ALN-04`/`M2`, `X1-6`, `R1`, `ALN-09`, and `ALN-10`.

### 2. Parameterized Alignment & Chimeric Cells (35 `w3` Cells)
Thirty-five reproducers (`c163032 c344638 c171460 c355995 c000004 c225316 c000059 c225365 c209483 c382835 c217472 c229274 c000707 c229435 c229617 c229796 c002316 c232881 c002729 c234483 c003963 c237159 c005818 c241800 c243085 c007755 c246311 c288957 c048330 c289914 c051247 c293504 c051312 c293974 c324802`) surface the underlying default-parameter seed loss through different output channels:

| Cell parameter | Visible symptom |
|---|---|
| `--outSAMmultNmax 0` (23 cells) | SAM records suppressed; divergence appears in `Log.final.out` (unique/multi/too-short counts, mapped length, splices, mismatch rate) and `SJ.out.tab` |
| `--chimSegmentMin 12` (6 cells) | `Chimeric.out.junction` record and chimeric read count present only in STAR |
| `--outReadsUnmapped Fastx` (3 cells) | Read mapped by STAR is emitted to `Unmapped.out.mate*` by `rustar` |
| `--alignWindowsPerReadNmax 2` (2 cells) | Different subset of reads mapped (`c344638` also carries `ALN-17`) |
| `--outSAMmultNmax 2` (`c324802`) | MAPQ 0 (5 loci) in STAR vs. MAPQ 1 (3–4 loci) in `rustar` (also carries `F5` / `ALN-34`) |

Running with default mapping parameters (`evidence/default_variant.txt`) preserves the SAM divergence. Rebuilding with `--genomeChrBinNbits 18` (`evidence/chrbin18_variant.txt` on `rustar_ALL6`) eliminates the alignment mismatch across all 35 cells. Likewise, patched build `y41` (`evidence/class_y41.tsv` against `evidence/class_ref.tsv`) makes 23 cells completely identical, leaves 9 with only `Y10-2` (`-nan%` versus `0.00%`), leaves `c217472` with `Y10-5` mate ordering, and isolates `F5`/`ALN-34` on `c324802` and `ALN-17` on `c344638`.

### 3. Default, Unmapped-Tag, and Gene-Count Cells (21 `w3` Cells)
Twenty-one additional `w3` cells—grouped under `<default>` (10), `outSAMunmapped` (5), and `quantMode` (6)—show four effects:
- Replaced best alignments (`c295438`, `c192396`, `c365729`, `c209303`, `c382642`, `c382669`, `c344694` r1, `c320739`).
- Annotated-junction reads left unmapped (`"too short"`) in `rustar` (`c059671`, `c298766`, `c341559`, `c343457`, `c344694` r0, `c344723`, `c381794`, plus half-mapped pairs `c059678`, `c163102`).
- Differing `AS`/`nM` tags on `trBest` unmapped records under `--outSAMunmapped Within` (`c156289` AS 56 vs. 12, `c156748`, `c158512`, `c339116` AS 26 vs. 5, `c339505`).
- Altered `ReadsPerGene.out.tab` feature vs. `N_noFeature`/`N_unmapped` counts under `--quantMode GeneCounts` (6 cells).

Adding `--winBinNbits 10` on unpatched `rustar_ref` (`evidence/logs/winbin10.txt`) resolves 13 cells completely, leaves 6 with `Y10-2`, and leaves `c059678`/`c163102` with `ALN-09` (a 22nd `w3` cell, `c111553`, is pure `Y10-5`). Build `B1` (`fix.diff` in `evidence/results.tsv`) matches that exact outcome—19 of 21 match STAR in SAM, `SJ.out.tab`, and `ReadsPerGene.out.tab` (6 retaining `Y10-2`), while `c059678` and `c163102` retain `ALN-09` (and `Y5-6` order in `c163102` under `Within`), with all 40 non-`w3` cells unchanged and build `ALL` (adding `ALN-09`) clearing all 21 modulo `-nan%`.

## Practical Impact and Fix

STAR's manual advises setting `--genomeChrBinNbits` to `min(18, log2(max(GenomeLength/NumberOfReferences, ReadLength)))` on fragmented references—draft assemblies with `10^4–10^6` scaffolds, transcriptomes, metagenomes, or viral panels (at `12`, 16 contigs share each `65` kb bin). Whenever anchor seeds (`<= 50` loci) hit two contigs in one bin via repeats, paralogs, or low-complexity k-mers, `rustar` silently drops loci, inflates MAPQ to `255`, or misses chimeric junctions. Standard human/mouse indexes (`--genomeChrBinNbits 18`) are unaffected. [`fix.diff`](fix.diff) loads `genomeChrBinNbits` from `genomeParameters.txt` at mapping time and enforces the `winBinNbits` cap unconditionally; defensively, `cluster_seeds` can also key `win_bin` by chromosome or avoid overwriting occupied bins.

## Directory Contents

| Path | Description |
|---|---|
| `genome.fa`, `annotation.gtf`, `reads_1.fq` | Reference FASTA, GTF annotation, and single-end reads decoded from `case.bin` (`c295438`) |
| `run.sh` | Indexing and alignment harness comparing exit codes and output diffs |
| `observed/` | `run.log` from unmodified binaries plus logs from patched build combinations |
| `fix.diff` | Patch for `rustar-aligner` (`32fbbc1`, apply with `patch -p1`) |
| `evidence/`, `case.bin`, `meta.json` | Experiment logs/tables, raw fuzz test case, and structured witness metadata |
