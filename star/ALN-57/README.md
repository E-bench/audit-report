# ALN-57 — Donor Overhang Underflow Near Genome Coordinate 1 in `twopassMode` and GTF Indexing

When a splice junction begins fewer than `--sjdbOverhang` bases (default `100`) from position 1 of the first FASTA chromosome, `rustar-aligner` (`32fbbc1`) aborts with `donor underflows` (`exit=1`). Conversely, STAR 2.7.11b wraps unsigned subtraction into its pre-allocated spacer buffer before `G` and finishes cleanly. Within the 119-witness formal baseline, **`X1-2`** already documents this mechanism for GTF annotations at `genomeGenerate`. Here, `--twopassMode Basic` triggers the exact same failure without any GTF at all. One spliced read on pass 1 suffices.

Fault rests with `rustar`. One near-origin junction should not abort an entire run. Applying [`fix.diff`](fix.diff) (`patch -p1` against `rustar` `32fbbc1`) pads the missing donor prefix with the spacing code (`5`) and resolves this witness when tested standalone across all 107 campaign witnesses (see [`../dedup/`](../dedup/)). Because STAR only allocates `200` spacer bytes ahead of `G` during mapping (`100` during `genomeGenerate`), [`fix.diff`](fix.diff) preserves an error if the deficit exceeds that pre-genome padding.

## How to Reproduce

Run both aligners via `./run.sh`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, index and mapping outputs are written under `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Unpatched binaries carry the `_ref` suffix; `rustar_ALLRS` bundles the initial 43 `rustar` patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 `rustar` patches, and `STAR_fix2` applies all 13 STAR patches. Comparisons omit runtime logs, timings, `@PG`/`@CO` lines, the `-nan%` statistic in `Log.final.out`, mate ordering, and runs where both tools fail (full methodology in [`../METHODS.md`](../METHODS.md)).

Output captured in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=1
--- Aligned.out.sam (STAR < > rustar)
grep: out/rustar/Aligned.out.sam: No such file or directory
1d0
< r0	0	chr1	1	255	56M10499N44M	*	0	0	CTTCTGTAAATGACGCGCCCCGGTCTTGTCACATCCCCACTTCACGGGGTTGTAACGCCCCTGTTATACGGGTCTCATATGGAGCAATGTCCCGAGTGCT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
1d0
< chr1	57	10555	2	2	1	1	0	44
```

## Mechanism Across Both Codebases

Any `sjdb` insertion — whether supplied via GTF or `--sjdbFileChrStartEnd` at `genomeGenerate`, injected at mapping time, or discovered on pass 1 of `--twopassMode Basic` — extracts `--sjdbOverhang` donor bases upstream of the intron start:

- In STAR (`source/sjdbPrepare.cpp` L205-211), `sjDstart = sjdbStart - sjdbOverhang` wraps in unsigned arithmetic, after which `memcpy(Gsj+sjGstart, G+mapGen.sjDstart[ii], sjdbOverhang)` reads immediately before `G`. Memory ahead of `G` is explicitly initialized with `GENOME_spacingChar` (`5`): `200` bytes at mapping time (`source/Genome_genomeLoad.cpp` L27, L272-306, L320-322) and `100` bytes during index generation (`source/Genome.cpp` L219-233).
- In `rustar` (`src/junction/sjdb_insert.rs` L529-533, inside `build_gsj`), `pj.original_start().checked_sub(overhang)` returns `Err("donor underflows")`, propagating out through `src/index/sjdb_otf.rs` L242 (mapping-time two-pass, `--sjdbFileChrStartEnd`, `--sjdbGTFfile`) and `src/index/mod.rs` L359 (`genomeGenerate`).

While human and mouse primary assemblies start `chr1` with long `N` blocks, compact references frequently place real splice donors near base 1. Coronavirus subgenomic RNAs, for example, splice from a leader donor around bases `65-75`, meaning a two-pass `rustar` run on SARS-CoV-2 reads would halt with this exact error (inferred from viral coordinates rather than executed).

## Two-Pass and GTF Evidence

Two independent analyses in the campaign (`../results/analysed_reproducers.tsv`, logs under `evidence/logs/` and `evidence/out/`) reached this bug from different entry surfaces:

### 1. Annotation-Free Two-Pass Mapping (`w0`, no GTF)
Cells `c360627` (single-end, decoded here from `case.bin`) and `c176223` (paired-end) succeed in STAR (`exit=0`) while `rustar` stops after pass 1 (`exit=1`) without writing `Aligned.out.sam`, `SJ.out.tab`, or `Log.final.out`:

```
c360627  STAR   r0 0 chr1 1 255 56M10499N44M AS:i:89 nM:i:5      SJ.out.tab: chr1 57 10555 2 2 1 1 0 44
         rustar Error: genome index error: sjdb flanking window (100 bp overhang) donor underflows
                for junction at original coords 56..10554 on chr 0
c176223  STAR   r0 153 chr1 7 255 18M3088N22M;  rustar: same error, coords 24..3111
```

- Switching to `--twopassMode None` eliminates the failure (`evidence/logs/exp1.log`), leaving both cells identical (modulo `ALN-09` in `c176223`).
- Supplying `c176223`'s genome alongside a GTF containing exons `1-24` and `3112-3300` at `--sjdbOverhang 100` (`evidence/logs/exp_gtf.txt`) reproduces baseline `X1-2` directly at `genomeGenerate`: `rustar_ref` exits `1`, whereas patched `rustar` builds the index and emits the same alignment and `SJ.out.tab` row as STAR (plus `ALN-09`).
- Under patched build `SB10` (`evidence/results.tsv`), both two-pass cells finish: `c360627` matches STAR across `SAM`, `SJ.out.tab`, and `Log.final.out`, `c176223` matches apart from `ALN-09`, and no other campaign cell changes.

### 2. GTF Index-Generation Surface
Across the GTF fuzzing campaign, `0` cells have `X1-2` as their sole primary cause, while `6` cells involve it (`c387694 c387703 c387704 c387706 c387707 c387710`):

- On `c387694` (`chr1\t\texon\t6\t1\t\t-\t\ttranscript_id G1.t1` plus `chr1\tf\texon\t1\t1\t\t-\t\ttranscript_id G1.t1`), `rustar` derives intron `chr1 2-5` (`0`-based `1..4`) and exits `1` (`genome index error: sjdb flanking window (49 bp overhang) donor underflows for junction at original coords 1..4 on chr 0`), whereas STAR skips line 1 (`GTF-02`) and builds zero junctions. Applying [`fix.diff`](fix.diff) alone (`v_pad`, padding up to `100` missing donor bases with `5`) stops `c387694` from exiting, leaving only that `GTF-02` junction difference.
- Five additional cells (`c387703`, `c387704`, `c387706`, `c387707`, `c387710`) contain true near-start junctions in STAR (`chr1 2 556`, `chr1 3 7`, `chr1 2 7`, `chr1 8 2549`, `chr1 7 22`) that `rustar_ref` initially misses (`GTF-01`). Once the GTF parser port is applied without [`fix.diff`](fix.diff) (build `v_gtf`), all five fail with `donor underflows`; adding [`fix.diff`](fix.diff) (`p1`) renders `Genome`, `SA`, and `SAindex` byte-identical to STAR, confirming STAR's upstream padding equals byte value `5`.
- Hand-crafted test `g22` (exons `1-10` and `31-140`, shared junction `chr1 11-30`) likewise passes in STAR and aborts with `donor underflows` in `rustar_ref`.

## Files in This Witness

| Entry | Contents |
|---|---|
| `genome.fa` | Reference sequence |
| `reads_1.fq` | Single-end FASTQ input (`c360627`) |
| `run.sh` | Builds both indexes, runs alignment, and compares exit status and outputs |
| `observed/` | Baseline `run.log`, small output files, and `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Donor-flank spacer-padding patch for `rustar` `32fbbc1` (`patch -p1`) |
| `case.bin` | Binary fuzz input decoded into `genome.fa` and `reads_1.fq` |
| `evidence/` | Experiment tables (`results.tsv`), `exp1.log`, `exp_gtf.txt`, and `evidence/out/` logs |
| `meta.json` | Structured witness metadata |
