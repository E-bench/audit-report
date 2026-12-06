# ALN-32 — Primary-Flag Adjustment Clears Bit 0x100 Set by --outSAMflagOR

Combining `--outSAMflagOR 1000` (`0x3E8`, which sets secondary-alignment bit `0x100`) with `--outSAMprimaryFlag AllBestScore` leaves `0x100` set in STAR 2.7.11b (`FLAG` `1000`), whereas `rustar-aligner` (`32fbbc1`) clears `0x100` afterward (`FLAG` `744`). Matching known entry `Y5-3` in the 119-witness formal baseline, this bitwise-ordering defect resides in `rustar`.

Because unmodified `rustar` (`rustar_ref`) also diverges on witness `c324733` through earlier bugs (`Y4-1` foremost), isolating the `0x100` flag difference requires the initial 43-patch set (`../patches/ALL-rustar.diff`). Tested standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) eliminates the mismatch.

## Flag Bitwise Ordering

Both `--outSAMflagOR 1000` and `--outSAMprimaryFlag AllBestScore` are required. Across two reproducer cells (`cells.txt`, listed in `../results/analysed_reproducers.tsv`), every reported `FLAG` differs by `256` (`0x100`), whereas omitting either option yields identical SAM output (`evidence/logs/mini_ALLRS.txt`):

| Cell ID | Input Type | STAR `FLAG` | rustar `FLAG` |
|---|---|---|---|
| `c142114` | Paired-end (unique pair) | `1003` / `1019` | `747` / `763` |
| `c324733` | Single-end (unique read) | `1000` | `744` |

In STAR (`source/ReadAlign_outputTranscriptSAM.cpp`), L126 assigns `0x100` from `trOut.primaryFlag`, and L219 applies `(samFLAG & P.outSAMflagAND) | P.outSAMflagOR` as the final step before formatting (`source/ReadAlign_alignBAM.cpp` L543 mirrors that order for BAM).

Inside `rustar` (`32fbbc1` + `../patches/ALL-rustar.diff`), `src/io/sam.rs` L224-225, L384-385, L493-494, and L524-525 invoke `apply_sam_flag_or_and` ahead of `apply_primary_flag` (L1506). When `AllBestScore` is active, `apply_primary_flag` strips `SECONDARY` (`0x100`) from every top-scoring alignment—wiping out the bit just forced on by `--outSAMflagOR`. Swapping those two calls across all four call sites in [`fix.diff`](fix.diff) (verified in build `y53`) makes both cells match STAR without changing any other test case (`evidence/logs/all_y53_normq.txt`).

## Build Matrix & Recorded Diff

| STAR Binary | rustar Binary | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: 1 record per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALLRS` | Differs: 1 record per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALL2` | Identical |
| `STAR_fix2` | `rustar_ALL2` | Identical |

Unpatched binaries carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust fixes, and `STAR_fix2` applies all 13 STAR fixes. Excluded comparison fields—runtime logs, `@PG`/`@CO`, mate record order, `Log.final.out` `-nan%`, and dual-failure outputs—follow [`../METHODS.md`](../METHODS.md).

Transcript in `observed/run.log` on `c324733`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	1000	chr1	4955	255	100M	*	0	0	TCACTCACGTTAGACGTTCAGTACAGTAATGAAGTCGAGCTCCCGTGTACCACGAGAGTCGGCAGTACTGGATTGTGTAAGCGGGCACTCTGCGCACAAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
---
> r0	744	chr1	4955	255	100M	*	0	0	TCACTCACGTTAGACGTTCAGTACAGTAATGAAGTCGAGCTCCCGTGTACCACGAGAGTCGGCAGTACTGGATTGTGTAAGCGGGCACTCTGCGCACAAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

## Reproducer Bundle & Usage

Invoke [`run.sh`](run.sh) with paths to both aligners:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, index construction and mapping populate `out/star/` and `out/rustar/`.

| Path | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF annotation and genome FASTA |
| `reads_1.fq` | Single-end FASTQ reads (mate 1) |
| `run.sh` | Builds indices, runs both binaries, and prints exit codes plus diffs |
| `observed/` | Unmodified `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | Flag-order swap (`patch -p1` on `rustar` `32fbbc1` after `../patches/ALL-rustar.diff`) |
| `case.bin`, `meta.json` | Decoded fuzz seed and structured metadata for `c324733` |
| `evidence/` | Verification logs (`mini_ALLRS.txt`, `all_y53_normq.txt`) |
