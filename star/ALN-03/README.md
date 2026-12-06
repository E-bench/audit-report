# ALN-03 — Stale Mismatch Accumulation in STAR vs. Final-Alignment Recounting in `rustar-aligner`

Across multi-exon transcripts where a subsequent splice scan shifts an earlier junction leftward, STAR 2.7.11b retains mismatches accumulated on an abandoned diagonal in both its `nM` SAM tag and its alignment score `AS`. Because `rustar-aligner` (`32fbbc1`) accumulates mismatches identically during stitching (matching `AS`) but recounts mismatches across finalized CIGAR blocks when emitting `nM`, its reported `nM` and `Log.final.out` mismatch rate come out lower than STAR's.

## Attribution and Summary

- **Fault classification:** Bookkeeping defect in STAR 2.7.11b (`nM` contradicts STAR's own emitted alignment); `rustar-aligner` reports the true mismatch count over the final blocks, diverging from STAR.
- **Baseline status:** **New** root cause, absent from the 119-witness formal baseline (`DATAPOINTS.md`). Inferred (not tested directly on those reads) to explain the open residual in `rustar`'s `README.md` / `DIVERGENCE.md` §5 where `nM` is 1–2 lower than STAR's on human `chr21` and fusion datasets despite identical loci, CIGAR, and `AS`.
- **Trigger:** Default parameters (`<default>`, witness `c341514`, single-end, world `w2`) on a transcript of three or more blocks `A–B–C` where stitching `A–B` fills the inter-seed gap along `B`'s diagonal with mismatches and stitching `B–C` shifts the `B/C` boundary leftward (`jR < 0`) into those filled bases—typically leaving `B` as a short micro-exon.
- **Standalone patch check:** [`fix.diff`](fix.diff) (`rustar-aligner` `32fbbc1`), built alone and tested across all 107 witnesses, eliminates `c341514`'s divergence (see [`../dedup/`](../dedup/)).

## Witness Inventory and Quick Run

| Entry | Contents |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq` | Annotation, reference FASTA, and mate-1 FASTQ decoded from `case.bin` (`c341514`) |
| `run.sh` | Builds both indexes, runs both aligners, and diffs exit codes and outputs |
| `observed/` | `run.log` for unmodified binaries and `run_<STAR>_<rustar>.log` for patched builds |
| `fix.diff` | Compatibility patch (`patch -p1` on `rustar` `32fbbc1`) preserving accumulated `nM` |
| `case.bin`, `evidence/`, `meta.json` | Fuzz seed binary, experimental result tables, and structured metadata |

Execute the witness harness directly:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs land in `out/star/` and `out/rustar/` within seconds. Both tools emit the exact same alignment and `AS:i:301`, differing only in `nM` (`8` vs. `6`) and `Log.final.out` (`Mismatch rate per base, %: 2.50%` vs. `1.88%`):

```
STAR    r0 0 chr1 10034 255 121M2264N7M9630N192M  AS:i:301 nM:i:8
rustar  r0 0 chr1 10034 255 121M2264N7M9630N192M  AS:i:301 nM:i:6
```

Direct comparison against `genome.fa` confirms 6 real mismatches: read bases `122, 123, 125, 126, 127` inside the 7-base middle exon and `135` inside the third exon. Unmodified run output in `observed/run.log` (lines truncated at width in the log diff):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	0	chr1	10034	255	121M2264N7M9630N192M	*	0	0	CAATGACGGGTGTCACAACCAAACTAGGTAGGAATGGCATCCTCGCGCAACAACGAGTGGCAGGGGTTCCGGTGGGAGCGGCGTAACCCCAGACAAAAAGGTCAGCCAGCCGACTTCTTTCGCCCCACCCTATTACACGTCTTAAGATAGAAGGTGAACATTTCTAGTACA
---
> r0	0	chr1	10034	255	121M2264N7M9630N192M	*	0	0	CAATGACGGGTGTCACAACCAAACTAGGTAGGAATGGCATCCTCGCGCAACAACGAGTGGCAGGGGTTCCGGTGGGAGCGGCGTAACCCCAGACAAAAAGGTCAGCCAGCCGACTTCTTTCGCCCCACCCTATTACACGTCTTAAGATAGAAGGTGAACATTTCTAGTACA
--- SJ.out.tab (STAR < > rustar)
```

Across the build matrix (build definitions and excluded comparison fields—logs/timings, `@PG`/`@CO`, `-nan%` lines, mate ordering, dual failures—appear in [`../METHODS.md`](../METHODS.md)):

| STAR | rustar | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: `Aligned.out.sam` (`nM:i:8` vs `nM:i:6`); `Log.final.out` mismatch rate `2.50%` vs `1.88%` |
| `STAR_ref` | `rustar_ALLRS` (first 43 patches, `../patches/ALL-rustar.diff`) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical |

## Stitching Walkthrough and Source Comparison

In STAR (`source/stitchAlignToTranscript.cpp` L176–193), once the junction scan shifts a cut point leftward (`jR < 0`), bases `jR+1 .. 0` transferred from the preceding exon onto the new acceptor diagonal are re-scored: each mismatch deducts `Score -= scoreMatch` and increments `nMM++`, while previously assumed matches are subtracted. However, bases that were already counted as mismatches on the old diagonal are never refunded—the decrement `// if (ii<=jR) nMM--;` at L190 is commented out—before `trA->nMM += nMM` executes at L319. End-extension mismatches join via `trA.add` in `source/stitchWindowAligns.cpp` (L46, L69). That inflated `nMM` is written verbatim to `nM` (`source/ReadAlign_outputTranscriptSAM.cpp` L290, and L44 for unmapped records), aggregated in `source/Stats.cpp` (L36), and tested against `outFilterMismatchNmax` / `outFilterMismatchNoverLmax` in `source/ReadAlign_mappedFilter.cpp` (L12).

Meanwhile, `rustar-aligner` replicates STAR's incremental mismatch counter on working transcripts in `src/align/stitch.rs` (L1493–1512 and L1769–1781: `shared_mm += extra_mm`, `new_wt.n_mismatch += gap_mm`), explaining why both tools agree on `AS:i:301` (4 points below the true 305). At finalization (`src/align/stitch.rs` L2203–2210, `finalize_transcript`), `rustar` discards `wt.n_mismatch` and calls `count_mismatches(read, final_cigar, ...)`, passing that recount to its `mappedFilter` port (`src/align/read_align.rs` L580–583).

Tracing `c341514` (`STAR_DBG`: `FIN score=301 nMM=8 ex=[0,10033,121] [121,12418,7] [128,22055,192]`) exposes every step:
1. Block `A` covers read bases `0–120`, while seed `B` covers `133–139` on diagonal `12297`. Stitching `A–B` places the intron immediately after base `120` and fills bases `121–132` along `B`'s diagonal, accruing 7 mismatches (`122, 123, 125, 126, 127, 129, 132`) for `nMM = 7`.
2. Seed `C` covers bases `136–319` on diagonal `21927`. Stitching `B–C` shifts the junction back to follow read base `127` (`jR = -12`). Re-scoring bases `128–139` on `C`'s diagonal finds 1 mismatch (`135`), raising `nMM` to `8`. Although bases `129` and `132` match `C`'s diagonal, their step-1 mismatch penalties (`2 x 2` score points and `+2` in `nMM`) remain baked into `AS:i:301` and `nM:i:8`.
3. Recounting over the finalized blocks in `rustar` yields `5 + 1 = 6`.

## Experimental Validation and Practical Impact

- **Patch verification (`evidence/results.tsv`, build `SB2`):** [`fix.diff`](fix.diff) modifies `finalize_transcript` to return `wt.n_mismatch + left_extend.n_mismatch + right_extend.n_mismatch` and feeds that sum to `mappedFilter`. Split paired alignments retain the stitched count on mate 1 alone, since both halves start from the combined working count. Under `SB2`, `c341514` matches STAR in SAM and `Log.final.out`. None of the remaining 60 analyzed cells (`../results/analysed_reproducers.tsv`) changes, including unmapped-record `nM` tags across the five `--outSAMunmapped Within` cells paired with `ALN-01`.
- **Filter threshold crossover:** Passing `--outFilterMismatchNoverLmax 0.02` or `0.022` with `--outSAMunmapped Within` on `c341514` makes STAR drop `r0` (`uT:A:2`, `nM:i:8`, `8/320 > 0.022`). Unpatched `rustar` maps it (`nM:i:6`), whereas patched `rustar` drops it like STAR. At `0.026`, all three builds map `r0`.

Under STAR's default `--outFilterMismatchNoverLmax 0.3`, the difference stays mostly cosmetic. Real datasets in `rustar`'s parity suite exhibit tens of pairs with `nM` lower by 1–2. Read filtering changes only when users tighten mismatch-rate thresholds. Maintainers wanting bit-identical output can apply [`fix.diff`](fix.diff), or document that `rustar` reports exact post-stitching mismatch counts.
