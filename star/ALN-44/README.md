# ALN-44 — Tie-Breaking on `trBest` After Overlap Merge Alters Unmapped `nM` Tag

Once `--peOverlapNbasesMin` converts merged-read transcripts back into pairs, STAR 2.7.11b unconditionally replaces `trBest` with the top converted candidate, whereas `rustar-aligner` (`32fbbc1 + ALL-rustar.diff`) updates `best_tr` only when a converted pair strictly beats the earlier paired-pass score (`>`). Not previously captured among the 119 witnesses in the formal baseline, this `rustar-aligner` bug forms an additional edge case of the [ALN-38](../ALN-38/) / [ALN-39](../ALN-39/) overlap-merge logic. On tied scores, unmapped SAM records inherit mismatch count `nM` from the wrong transcript.

## Reproducer `c153921` & Source Logic

Cell `c153921` (`../results/analysed_reproducers.tsv`, also triggering [ALN-33](../ALN-33/) on unmapped `QUAL` strings) aligns a 30 + 30 bp poly-T / poly-A pair carrying a 9 bp prefix under `--peOverlapNbasesMin 20`, `--clip3pNbases 1 1`, and `--outSAMunmapped Within`. Omitting `--clip3pNbases 1 1` makes the discrepancy vanish. Stock `rustar_ref` also diverges on this input for earlier reasons (`Y4-1` foremost), so the `nM` tie-break surfaces cleanly atop `ALL-rustar.diff`. Both aligners reject `r0` as `"too short"` (`uT:A:1`) at `AS:i:14`, yet STAR prints `nM:i:2` while `rustar` prints `nM:i:0`.

- **STAR (`source/ReadAlign_peOverlapMergeMap.cpp` L266–305):** `peOverlapSEtoPE` resets `trBest=trArray` (L273) and picks the highest-scoring converted transcript across merged windows via `maxScore > bestScore` (L294–297), discarding the paired-pass `trBest` regardless of score. Unmapped output (`ReadAlign_outputTranscriptSAM.cpp` L44) reads `maxScore` and `nMM` from `trBest`. Trace `evidence/out/s03_trace.txt` shows several paired-pass hits with `score=14 nMM=0`, replaced in STAR by the converted `nM:i:2` hit.
- **Rust port (`32fbbc1 + ALL-rustar.diff`, `src/align/read_align.rs` L1302–1315):** overwrites `best_tr` only `if score > b.score`. At `14 == 14`, the zero-mismatch paired-pass candidate remains in place.

## Patch Results & Unexercised Branches

Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1` after `../patches/ALL-rustar.diff`, in `src/align/read_align.rs`) assigns `best_tr` to the top converted pair—taking the first maximum in window order—whenever converted pairs replace the paired-pass output. Because [ALN-33](../ALN-33/) (`QUAL` `*` vs `III...`) co-occurs in `c153921`, building [`fix.diff`](fix.diff) alone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses ([`../dedup/`](../dedup/)) leaves the [ALN-33](../ALN-33/) diff intact. Matrix run `c8` (`ALLRS` + `fix.diff`, `evidence/out/s04_matrix.txt`) restores `nM:i:2`, and combining all patches yields full agreement modulo `-nan%` (`Y10-2`), changing zero other cases (`evidence/out/regress_RC.tsv`).

Two boundary cases remain untested by witness inputs:
1. When the best converted pair scores strictly below the paired-pass `trBest`, upstream reports that lower score on unmapped records; [`fix.diff`](fix.diff) matches that rule without a dedicated test cell.
2. If zero merged transcripts convert, upstream leaves `trBest` pointing at `trArray[0]` with `nW=0` (L273, L302); what it prints there was not inspected.

## Running the Witness & Build Comparison

Run `./run.sh` to build indices and write outputs to `out/star/` and `out/rustar/` in seconds:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| Path | Description |
|---|---|
| `genome.fa`, `annotation.gtf`, `reads_1.fq`, `reads_2.fq` | Reference FASTA, annotation, and mate FASTQs decoded from `case.bin` |
| `run.sh`, `fix.diff` | Reproduction script and post-`ALL-rustar.diff` patch |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched logs, trace/matrix outputs, and structured summary |

| STAR Build | rustar Build | Comparison (`c153921`, details in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | `Aligned.out.sam` differs: 2 STAR-only, 2 rustar-only |
| `STAR_ref` | `rustar_ALLRS` (43 patches, `../patches/ALL-rustar.diff`) | `Aligned.out.sam` differs: 2 STAR-only, 2 rustar-only |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical aside from `Log.final.out` `-nan%` (`Y10-2`) |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical aside from `Log.final.out` `-nan%` (`Y10-2`) |

Logs, timings, `@PG`/`@CO`, `-nan%`, mate ordering, and dual-failure runs are ignored. Stock `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	77	*	0	0	*	*	0	0	TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:14	nM:i:2	uT:A:1
< r0	141	*	0	0	*	*	0	0	CCACGGCGCAAAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:0	HI:i:0	AS:i:14	nM:i:2	uT:A:1
---
> r0	77	*	0	0	*	*	0	0	TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT	*	NH:i:0	HI:i:0	AS:i:14	nM:i:0	uT:A:1
> r0	141	*	0	0	*	*	0	0	CCACGGCGCAAAAAAAAAAAAAAAAAAAAA	*	NH:i:0	HI:i:0	AS:i:14	nM:i:0	uT:A:1
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```
