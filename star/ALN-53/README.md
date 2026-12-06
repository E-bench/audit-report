# ALN-53 — Unbounded Window Stitching Recursion in STAR vs Silent Caps in `rustar-aligner`

When an alignment window accumulates hundreds of short pieces, STAR 2.7.11b explores an unbounded include/exclude recursion tree taking 36 seconds to over 40 minutes on a single read, whereas `rustar-aligner` (`32fbbc1 + ALL-rustar.diff`) retains only the 200 longest entries (`MAX_WA_ENTRIES = 200`) and aborts recursion after 10 million calls (`MAX_RECURSION = 10_000_000`) without logging any warning. Both tools share fault here. Neither codebase received a patch. Absent from the 119-witness formal baseline (and from `DATAPOINTS.md`; `rustar`'s `DIVERGENCE.md` was not searched), this divergence exposes exponential denial-of-service runtimes in upstream once `--seedPerWindowNmax` is raised. Meanwhile, silent search truncation drops a valid alignment (`c192211`) in the Rust port.

## Six Slow-Window Cells & Runtime Measurements

Filling a window past default `50` requires raising `--seedPerWindowNmax` (`1000` here) alongside short-piece generators such as `--seedSearchLmax 2` ([ALN-54](../ALN-54/), where each 2-mer hits ~900 loci on small genomes) or `--seedSearchStartLmax 20 / 25`. Unpatched `rustar_ref` also diverges on these inputs for earlier reasons (`Y4-1` foremost). Single-core runs (`evidence/logs/long_*.txt`, `evidence/slow.tsv`, `evidence/logs/star_windows_valgrind.txt`; counted as timeouts under the 40 s campaign cap) separate five eventual completions from one multi-hour stall:

| Cell (`cells.txt`) | Max Window Pieces | `STAR_ref` Runtime | `STAR_ref` Outcome | `rustar_ALLRS` (`< 1 s`) |
|---|---|---|---|---|
| `c192211` (witness) | `226` | `36 s` | `r0` mapped to 3 loci (`3S6M10472N74M417N104M2966N11M44S` ...) | `r0` unmapped `"too short"` (alignment lost) |
| `c192167` | `313` | `316 s` | `r0` unique `100M` / `100M` | Identical records |
| `c365589` | `799` | `498 s` | `r0` unique `320M` | Identical record |
| `c365618` | `510` | `552 s` | `r0` unique `65M120N35M` | Identical record and junction |
| `c192163` | `138`, `462` | `581 s`, exit `103` | Aborts (`"too many pieces"` on `r1`, `--seedPerReadNmax 20`); empty output | Exits `1` with same error after flushing 16 `r0` records |
| `c192166` | `908` | `> 40 min` | Unfinished at `40 min` (and still running at `2 h 14 min` in `3.5 h` Slurm job `9112277`, `$SRF/rc_res_alignB/logs/long_c192166.txt`) | `r0` `100M` / `100M` |

## Code Inspection & Cap Ablations

- **STAR (`source/stitchWindowAligns.cpp` L342, L350; `ReadAlign_assignAlignToWindow.cpp` L68; `ReadAlign_mapOneRead.cpp` L81–87):** recurses on `"include"` and `"exclude"` (`stitchWindowAligns(iA+1, ...)`) for every piece in the window up to `--seedPerWindowNmax`, flooded by 2 bp hits under `--seedSearchLmax 2`.
- **Rust port (`src/align/stitch.rs` L2633–2641, L3355–3362):** keeps the 200 longest entries (`MAX_WA_ENTRIES = 200`) and exits silently at `MAX_RECURSION = 10_000_000` steps per window.

Targeted sweeps confirm how the two limits interact:
1. Sweeping `--seedPerWindowNmax` on `c192211` (`evidence/logs/exp.txt`, section ALN-53) takes `0.07 s` in STAR up to `160`, `5.2 s` across `170–220`, and `36 s` at `1000`. At `200`, `210`, and `1000`, `rustar_ALLRS` misses `r0` while trace build `cap` (`evidence_cap_trace.diff`) prints `"recursion cap 10000000 reached: window of 166 seeds"` at `200` and `"window of 200 seeds"` at `1000` (nothing at `150`, where outputs match).
2. Removing both caps in build `nocap` (`evidence_nocap.diff`) matches STAR on `c192211` at `150, 200, 210, 1000` (modulo `Y10-5` mate order), while timing out past `30 s` on the remaining five cells (`evidence/logs/nocap.txt`).
3. Across 40-minute full comparisons (`evidence/logs/slow_ALLRS.txt` and `slow_ALLD_fixD.txt` using `ALL-resalignB.diff`), `c192167`, `c365589`, and `c365618` already match identically with caps active because only redundant 2 bp pieces are dropped. Whether `MAX_WA_ENTRIES = 200` alone without hitting `MAX_RECURSION` can alter an alignment remains unestablished.

Recommended remediation: retain both safety caps in `rustar-aligner` while counting and warning on capped reads in `Log.out`, and bound stitching recursion in STAR.

## Running `c192211` & Build Matrix

Invoke `./run.sh` (completes in ~36 s for STAR on `c192211`) to write outputs under `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Item | Description |
|---|---|
| `genome.fa`, `annotation.gtf`, `reads_1.fq`, `reads_2.fq` | Genome, annotation, and mate FASTQs decoded from `case.bin` |
| `run.sh`, `observed/`, `evidence/`, `meta.json` | Execution wrapper, `run.log` + patched logs, slow-run tables/diffs, and JSON summary |

| STAR Build | rustar Build | Outcome (`c192211`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (stock) | `rustar_ref` (stock) | `Aligned.out.sam` (6 STAR, 0 rustar), `SJ.out.tab`, and `Log.final.out` (`100.00%` vs `0.00%` multimapped) differ |
| `STAR_ref` | `rustar_ALLRS` (first 43 patches) | Same diff (6 STAR-only SAM lines, `SJ.out.tab`, `Log.final.out`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Same diff |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Same diff |

Stock `observed/run.log` (excluding timings, `@PG`/`@CO`, `-nan%`, mate order, and dual failures):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,6d0
< r0	163	chr1	11784	1	3S6M10472N74M417N104M2966N11M44S	=	11784	14050	ATGATCATGCTGCCTCCCCGAGTCTGTTATTTTGACAGTATACTAAGCCTGACGGCAATTGCTTGTGAAACCGGCCAGACCCCTAACCCGGCAGCCATGTGTAAGTTCCCGAAAGCTTTGGATCCACTGTTCTAAGGAGAACTCAGTTTGT
< r0	83	chr1	11784	1	3S6M10472N74M417N104M2966N11M44S	=	11784	-14050	ATGATCATGCTGCCTCCCCGAGTCTGTTATTTTGACAGTATACTAAGCCTGACGGCAATTGCTTGTGAAACCGGCCAGACCCCTAACCCGGCAGCCATGTGTAAGTTCCCGAAAGCTTTGGATCCACTGTTCTAAGGAGAACTCAGTTTGT
< r0	419	chr1	11784	1	3S6M10472N74M417N106M53S	=	11784	14050	ATGATCATGCTGCCTCCCCGAGTCTGTTATTTTGACAGTATACTAAGCCTGACGGCAATTGCTTGTGAAACCGGCCAGACCCCTAACCCGGCAGCCATGTGTAAGTTCCCGAAAGCTTTGGATCCACTGTTCTAAGGAGAACTCAGTTTGTGCACAACC
< r0	339	chr1	11784	1	3S6M10472N74M417N104M2966N11M44S	=	11784	-14050	ATGATCATGCTGCCTCCCCGAGTCTGTTATTTTGACAGTATACTAAGCCTGACGGCAATTGCTTGTGAAACCGGCCAGACCCCTAACCCGGCAGCCATGTGTAAGTTCCCGAAAGCTTTGGATCCACTGTTCTAAGGAGAACTCAGTTTG
< r0	419	chr1	3371	1	3S6M18885N74M417N104M2966N11M44S	=	3371	22463	ATGATCATGCTGCCTCCCCGAGTCTGTTATTTTGACAGTATACTAAGCCTGACGGCAATTGCTTGTGAAACCGGCCAGACCCCTAACCCGGCAGCCATGTGTAAGTTCCCGAAAGCTTTGGATCCACTGTTCTAAGGAGAACTCAGTTTGTGC
< r0	339	chr1	3371	1	3S6M18885N74M417N104M2966N11M44S	=	3371	-22463	ATGATCATGCTGCCTCCCCGAGTCTGTTATTTTGACAGTATACTAAGCCTGACGGCAATTGCTTGTGAAACCGGCCAGACCCCTAACCCGGCAGCCATGTGTAAGTTCCCGAAAGCTTTGGATCCACTGTTCTAAGGAGAACTCAGTTTGTG
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
1d0
< chr1	22336	22752	2	2	1	0	1	74
```
