# ALN-59 — Cross-Window Read-Level Deduplication in `rustar` Collapses Duplicate Window Alignments Kept by STAR

Whenever alignment windows are narrower than a read, separate seeds from one read can nucleate distinct, unmerged windows that each extend into the exact same full-length alignment. STAR 2.7.11b keeps one copy per window. No cross-window deduplication occurs, inflating `NH`, lowering `MAPQ`, and reclassifying unique hits as multimappers in `Log.final.out`. Conversely, `rustar-aligner` (`32fbbc1` + `ALL-rustar.diff`) removes identical `(position, strand, CIGAR)` transcripts at the read level.

Absent from the 119-witness formal baseline, `datapoints.tsv`, `ROOT_CAUSES.md`, and `rustar`'s `DIVERGENCE.md` (and distinct from single-locus dedups `ALN-02` and `ALN-10`), this divergence reflects a `rustar` departure from STAR's redundant yet well-defined window semantics. Unpatched `rustar_ref` also differs on `case.bin` (`c002747`) for earlier reasons (`Y4-1` foremost). Once `ALL-rustar.diff` is applied, the cross-window deduplication gap stands out cleanly.

## Window Width and Source Comparison

Genomic bin width equals `2^winBinNbits` bases. When `--alignIntronMax` or `--alignMatesGapMax` is specified, STAR recomputes `winBinNbits` at `source/Genome_genomeLoad.cpp` L387-388 as `floor(log2(max(max(4,alignIntronMax), alignMatesGapMax or 1000)/4)+0.5)`, floored at `floor(log2(nGenome/40000+1)+0.5)` (`--alignMatesGapMax 3` yields `3` on world `w0`). Narrow bins prevent adjacent seeds of the same read from merging into one window.

- **STAR** stitches each window in isolation (`source/ReadAlign_stitchPieces.cpp` L269-333), checks `blocksOverlap` only against transcripts inside that same window (`source/stitchWindowAligns.cpp` L267-275), and collects all score-qualifying window transcripts into `trMult` (`source/ReadAlign_multMapSelect.cpp` L26-44) with zero cross-window filtering.
- **`rustar` (`32fbbc1` + `ALL-rustar.diff`)** constructs the identical three windows and identical transcripts (`Cluster[0..2]: 1 transcripts`, followed by `Final: 1 transcripts` in `evidence/out/s03_trace.txt`), then strips duplicates via three read-level dedup passes in `src/align/read_align.rs`: L491-506 (single-end reads and `--peOverlapNbasesMin` merged reads), L1147-1168 (paired alignments), and L1323-1333 (single-mate alignments).

Tracing `c324785` (`--alignMatesGapMax 3`, one exact 100-bp read, without `--outSAMmultNmax`) in STAR (`evidence/out/s03_trace.txt`, abridged) illustrates how three separate windows converge onto one locus:

```
DBG WIN 0 chr=0 str=0 bins=2012-2014 nWA=1   WA r=0  len=100 g=16111
DBG WIN 1 chr=0 str=0 bins=2017-2019 nWA=1   WA r=33 len=67  g=16144
DBG WIN 2 chr=0 str=0 bins=2021-2023 nWA=1   WA r=66 len=34  g=16177
DBG FIN score=98 gLen=100 ex=[0,16111,100]      (three times, one per window)
DBG MULT 0/1/2 chr=0 str=0 g=16111 score=98     nTr=3
```

Consequently, STAR reports three multimapped records while `rustar` reports one unique hit:

```
STAR   r0   0 chr1 16112 1 100M NH:i:3 HI:i:1 AS:i:98
       r0 256 chr1 16112 1 100M NH:i:3 HI:i:2 AS:i:98
       r0 256 chr1 16112 1 100M NH:i:3 HI:i:3 AS:i:98
rustar r0   0 chr1 16112 255 100M NH:i:1 HI:i:1 AS:i:98
```

One related question remains open: `rustar`'s paired mate-2 subset dedup (`src/align/read_align.rs` L1170-1242, `ALN-02`) also spans windows, whereas STAR's `blocksOverlap` stays intra-window. That pass is retained and affects none of the cases below.

## Affected Cells, Sweeps, and Patch Regression

Eight analyzed cells (`cells.txt`, `../results/analysed_reproducers.tsv`; build conventions in [`../METHODS.md`](../METHODS.md)) exhibit this split, driven by `--winBinNbits` (`0` or `1`) or `--alignMatesGapMax 3` (`--outSAMmultNmax` and `--readQualityScoreBase` in the fuzz configs are incidental, and `--peOverlapNbasesMin` matters only in `c142572`, where copies originate from the merged read):

- `c002747` and `c234265` (`--outSAMmultNmax 0`): `Log.final.out` reports `% of reads mapped to multiple loci` as `100.00%` in STAR versus `0.00%` in `rustar`.
- `c324750`, `c324756`, `c324785`, and `c324821` (single-end, `--outSAMmultNmax 1`): `NH` is `3` or `6` in STAR versus `1` or `2` in `rustar`, shifting `MAPQ` from `1` or `0` to `255` or `3`.
- `c141870` and `c142572` (paired-end): under `--winBinNbits 1` alone (without `peOverlap`), `c141870` yields seven identical pairs (`NH 7`) in STAR versus `NH 1` in `rustar`; `c142572` duplicates via `--peOverlapNbasesMin`.

Controlled sweeps (`evidence/out/s05_exp.txt`) confirm the bin-width threshold: across `--winBinNbits` `0..6` on `c324821` and `c002747`, values `0` and `1` diverge (`0` gives `NH 6 vs 2` and `NH 3 vs 1`) whereas `2..6` match identically; on `c324785`, `--alignMatesGapMax 3` diverges while `--alignMatesGapMax 100` and `--alignIntronMax` `3 / 30 / 100 / 1000` are identical.

Applying [`fix.diff`](fix.diff) (`patch -p1` on `rustar` `32fbbc1` atop `../patches/ALL-rustar.diff`) deletes the three dedup blocks in `src/align/read_align.rs`. Tested standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses, [`fix.diff`](fix.diff) eliminates this witness's difference (see [`../dedup/`](../dedup/)). Under build `c3` (`ALLRS` + [`fix.diff`](fix.diff)) as well as full builds `RB` and `RC`, all 8 cells match STAR modulo `-nan%` (`Y10-2`). Campaign-wide regression checks (`evidence/out/regress_RC.tsv`, `regress_RC_solo.tsv`) confirm that among `1213` alignment classes, all `527` previously identical under `ALLRS` remain identical, `7145` STARsolo classes and `26` FASTQ classes are untouched, and zero classes acquire extra duplicates absent from STAR.

## Running the Reproducer

Execute `./run.sh` pointing to both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Results appear under `out/star/` and `out/rustar/` within seconds.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Log.final.out`: % of reads mapped to multiple loci: 100.00% (STAR) vs 0.00% (rustar); ... |
| `STAR_ref` | `rustar_ALLRS` | differs: `Log.final.out`: % of reads mapped to multiple loci: 100.00% (STAR) vs 0.00% (rustar); ... |
| `STAR_ref` | `rustar_ALL2` | same, apart from the `-nan%` line of `Log.final.out` (Y10-2) |
| `STAR_fix2` | `rustar_ALL2` | same, apart from the `-nan%` line of `Log.final.out` (Y10-2) |

Build tags: `_ref` unmodified; `rustar_ALLRS` carries the initial 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` carries all 67 `rustar` patches; `STAR_fix2` carries all 13 STAR patches. Excluded from diffs: progress logs/timings, `@PG`/`@CO`, the `-nan%` line of `Log.final.out`, mate ordering, and runs where both tools fail.

Recorded `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

## Directory Inventory

| File | Summary |
|---|---|
| `genome.fa` | Reference FASTA |
| `reads_1.fq` | Single-end FASTQ reads (`c002747`) |
| `run.sh` | Builds both indexes, runs mapping, and prints exit codes plus differing summary lines |
| `observed/` | Unpatched `run.log` and output files, plus `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Removes cross-window read-level dedups in `rustar` (`patch -p1` after `../patches/ALL-rustar.diff`) |
| `case.bin` | Decoded fuzz seed (`c002747`) |
| `evidence/` | Window traces (`s03_trace.txt`), sweeps (`s05_exp.txt`), and regression tables (`regress_RC*.tsv`) |
| `meta.json` | Structured witness record |
