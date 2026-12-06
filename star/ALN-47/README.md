# ALN-47 — Gap Scores Inflate `Lprev` Approximation at Mate-Boundary Extension

During paired-end stitching across the mate boundary, `rustar-aligner` (`32fbbc1 + ALL-rustar.diff`) approximates STAR's matched-base count `nMatch` (`Lprev` in `extendAlign`) as `(wt.score + wt.n_mismatch).max(0)` and adds total extension length rather than matched bases from the first boundary extension. Absent from the 119-witness formal baseline, this newly identified defect is a `rustar-aligner` bug. Non-zero gap scores distort the mismatch-ratio gate and shift `trBest`'s `AS` by `1` in cell `c156958`.

## Mechanism & Trace Comparison (`c156958`)

Cell `c156958` (`../results/analysed_reproducers.tsv`, 15 + 22 bp pair, rejected as `"too short"` in both tools) combines `--scoreDelBase 10`, `--seedSearchLmax 2`, and `--outSAMunmapped Within KeepPairs`. Unpatched `rustar_ref` masks this bug behind earlier issues (`Y4-1` foremost, reporting `AS:i:0 nM:i:0 uT:A:0`), whereas `rustar_ALLRS` isolates `AS:i:195 nM:i:5 uT:A:1` against STAR's `AS:i:194 nM:i:5 uT:A:1`.

Under `--scoreDelBase 10`, a 19 bp deletion contributes `+188`, while `--seedSearchLmax 2` supplies 2 bp seeds. Both tools build `trBest` from mate 1 `[1 bp] 19D [14 bp]` plus a 2 bp mate-2 seed:
- **STAR (`source/stitchAlignToTranscript.cpp` L374–375, L390–392; `source/extendAlign.cpp` L70):** passes `trA->nMatch` (true matched bases, L32, L319, L386) as `Lprev` to both mate-boundary extensions, accepting a new maximum only when `nMM+nMMprev <= min(pMMmax*(Lprev+i+1), nMMmax)`. With `nMatch = 12` (17 aligned bases minus 5 mismatches) and `pMMmax = 0.3`, `0.3 * 13 = 3.9 < 5` blocks extension (`evidence/out/s03_trace.txt`: `FIN score=194 gLen=40 nMM=5 ex=[0,16410,1] [1,16430,14] [36,16448,2]`).
- **Rust port (`src/align/stitch.rs` L1258, L1330):** computes `n_match_m1 = (wt.score + wt.n_mismatch).max(0)` and `n_match_for_left = n_match_m1 + right_ext.extend_len + wa.length`. Because `wt.score` includes `+188` from the deletion, `Lprev` balloons near `200` and raises the mismatch ceiling near `60`, extending the mate-2 seed 1 bp leftward for `+1` (`evidence/patches/dbg.diff`, `evidence/out/s05_exp.txt` tag `dbg`: pre-length-penalty `score=196 mm=5 exons=[(0,1,16410,16411,0), (1,15,16430,16444,0), (35,38,16447,16450,1)]`).

Even with default parameters, splice/indel penalties and `sjdbScore` skew `(score + n_mismatch)` by several units whenever mismatch counts sit right on the gate (deduced from source inspection rather than a witness cell).

## Parameter Sweep & Patch (`fix.diff`)

Experiments in `evidence/out/s07_exp2.txt` (holding `--seedSearchLmax 2 --outSAMunmapped Within KeepPairs` fixed) map the active boundary:

| Extra Flags | `rustar_ALLRS` | Full Patch Set |
|---|---|---|
| `--scoreDelBase 10`, `5`, or `1` | `AS` differs | Matches modulo `-nan%` |
| `--scoreDelBase 0`, or omitted (default `-2`) | Matches modulo `-nan%` | Matches modulo `-nan%` |
| `--scoreDelBase 10 --outFilterMismatchNoverLmax 1` (gate non-binding) | Matches modulo `-nan%` | Matches modulo `-nan%` |
| `--scoreInsBase 10`, `--scoreGap 10`, `--scoreDelOpen 50`, or `--seedSearchLmax 3 --scoreDelBase 10` | Matches modulo `-nan%` | Matches modulo `-nan%` |

Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1` after `../patches/ALL-rustar.diff`, in `src/align/stitch.rs`) sets `n_match_m1` to aligned exon bases minus mismatches minus read `N` bases, and adds `extend_len - n_mismatch` from the first extension to the second. Tested standalone on `32fbbc1 + ALL-rustar.diff` (build `c10`) across all 107 witnesses ([`../dedup/`](../dedup/)), it resolves `c156958` completely (modulo `-nan%`) and modifies no other campaign class (`evidence/out/regress_RB.tsv` vs `regress_RC.tsv`). One minor detail remains unmodeled: upstream `nMatch` also excludes stitched-gap positions carrying genomic `N`, whereas [`fix.diff`](fix.diff) subtracts read `N` bases only.

## Workspace Layout & Observed Log

Run `./run.sh` to build indices and align `reads_1.fq` / `reads_2.fq` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| File / Folder | Contents |
|---|---|
| `genome.fa`, `annotation.gtf`, `reads_1.fq`, `reads_2.fq` | Genome, annotation, and mate FASTQs decoded from `case.bin` |
| `run.sh`, `fix.diff` | Driver script and post-`ALL-rustar.diff` Rust patch |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched logs, trace/sweep outputs, and JSON metadata |

| STAR Build | rustar Build | Outcome (`c156958`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (stock) | `rustar_ref` (stock) | `Aligned.out.sam`: 2 STAR-only, 2 rustar-only; `Log.final.out` `% of reads unmapped: other: 0.00%` vs `100.00%` |
| `STAR_ref` | `rustar_ALLRS` (first 43 patches) | `Aligned.out.sam`: 2 STAR-only, 2 rustar-only (`AS` 194 vs 195) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical apart from `Log.final.out` `-nan%` (`Y10-2`) |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical apart from `Log.final.out` `-nan%` (`Y10-2`) |

Stock `observed/run.log` (comparisons ignore timings, `@PG`/`@CO`, `-nan%`, mate order, and dual failures):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	77	*	0	0	*	*	0	0	GCCGGGTCACTCAAC	IIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:194	nM:i:5	uT:A:1
< r0	141	*	0	0	*	*	0	0	CCTTGCAGTTGAGTGACCCGGC	IIIIIIIIIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:194	nM:i:5	uT:A:1
---
> r0	77	*	0	0	*	*	0	0	GCCGGGTCACTCAAC	IIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:0	nM:i:0	uT:A:0
> r0	141	*	0	0	*	*	0	0	CCTTGCAGTTGAGTGACCCGGC	IIIIIIIIIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:0	nM:i:0	uT:A:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```
