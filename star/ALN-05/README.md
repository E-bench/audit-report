# ALN-05 — Secondary Length Sort on Equal-Start Seeds Reorders Tied Alignments Across Annotated Junctions

Before entering recursive stitching on each window, `rustar-aligner` (`32fbbc1`) re-sorts window alignments (`wa_entries`) by read start and then descending seed length (`src/align/stitch.rs` L3278). When an annotated-junction (`sjdb`) split seed produces a shorter acceptor fragment at the exact read offset where a longer genomic seed begins, that secondary key flips their recursion order—swapping primary flags (`0x100`), `HI` indices, and record order among equal-score transcripts.

## Quick Reproduction and File Layout

Run the witness (`c004374`) from this folder:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs are written to `out/star/` and `out/rustar/` in seconds. Both aligners report identical coordinates, MAPQ (`3`), `NH`, and scores on `ctg6:87`, but swap which indel placement (`25M120N81M4I40M` versus `25M120N82M4I39M`) receives the primary flag (`0` against `256`), as logged in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	0	ctg6	87	3	25M120N81M4I40M	*	0	0	ACCTCCTTCGAACCTAGCCCAAACTCGGAATAGCCAGGACTCATTAGCAAGCCCCTAAGGGCCATATTCCCGTTGTGAGAACGAAACTGCAATCGAGATCTCGCACCTGGCTGAGGAATCCATCTCCTTGCAGGCCCGGAGGTTTCTGTG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	256	ctg6	87	3	25M120N82M4I39M	*	0	0	ACCTCCTTCGAACCTAGCCCAAACTCGGAATAGCCAGGACTCATTAGCAAGCCCCTAAGGGCCATATTCCCGTTGTGAGAACGAAACTGCAATCGAGATCTCGCACCTGGCTGAGGAATCCATCTCCTTGCAGGCCCGGAGGTTTCTGTG	IIIIIIIIIIIIIIIIIIIIIIIIIIII
---
> r0	0	ctg6	87	3	25M120N82M4I39M	*	0	0	ACCTCCTTCGAACCTAGCCCAAACTCGGAATAGCCAGGACTCATTAGCAAGCCCCTAAGGGCCATATTCCCGTTGTGAGAACGAAACTGCAATCGAGATCTCGCACCTGGCTGAGGAATCCATCTCCTTGCAGGCCCGGAGGTTTCTGTG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIII
> r0	256	ctg6	87	3	25M120N81M4I40M	*	0	0	ACCTCCTTCGAACCTAGCCCAAACTCGGAATAGCCAGGACTCATTAGCAAGCCCCTAAGGGCCATATTCCCGTTGTGAGAACGAAACTGCAATCGAGATCTCGCACCTGGCTGAGGAATCCATCTCCTTGCAGGCCCGGAGGTTTCTGTG	IIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
```

| Path | Purpose |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq` | Splice annotation, genome FASTA, and single-end read decoded from `case.bin` (`c004374`) |
| `run.sh`, `observed/` | Execution harness and saved outputs (`run.log` plus patched builds) |
| `fix.diff` | `rustar-aligner` patch (`patch -p1` on `32fbbc1`) dropping the secondary length key |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, trace archives/classifiers, and structured metadata |

## Build Matrix and Defect Classification

| STAR | rustar | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Aligned.out.sam` (2 records swapped in primary flag and `HI` order) |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Identical, modulo `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, modulo `-nan%` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, modulo `-nan%` (`Y10-2`) |

Build conventions and comparison exclusions (logs/timings, `@PG`/`@CO`, `-nan%`, mate ordering, dual failures) are detailed in [`../METHODS.md`](../METHODS.md).

- **Fault attribution:** `rustar-aligner` (`32fbbc1`) bug. Although neither tie-breaking order is biologically superior, STAR defines the reference order, and `ALN-05` directly refutes `rustar`'s `DIVERGENCE.md` §1.1 claim that primary flags and `HI` ordering match STAR under default `--outMultimapperOrder`.
- **Formal baseline status:** **New** root cause, absent from the 119-witness formal baseline (`DATAPOINTS.md`, whose ordering entries `Y5-6`, `Y10-4`, and `Y10-5` all live in output writers). Recursion order also determines which overlapping transcript survives window deduplication, so `ALN-05` may contribute to `rustar`'s unexplained "Same-span alignments collapsed" residual (inferred, not tested).
- **Standalone patch check:** Applying [`fix.diff`](fix.diff) alone to `rustar` `32fbbc1` across all 107 witnesses removes `c004374`'s discrepancy; see [`../dedup/`](../dedup/).

## Trigger Mechanics and Source Walkthrough

Triggering `ALN-05` requires default parameters on an annotated index (`--sjdbGTFfile`) where two conditions hold inside a single window:
1. One read seed spans an annotated junction, splitting into a donor piece and an acceptor piece at the first read base of the downstream exon, while a second search start yields a **longer** genomic seed beginning at that exact read offset.
2. Stitching that window produces two or more transcripts of equal score and equal genomic span (`gLength`) whose discovery order depends on which equal-start seed enters recursion first.

Across 22 affected cells (`../results/analysed_reproducers.tsv`—10 single-end and 12 paired-end cases comprising the entire `SAM: same loci, different primary or order` group: `c000726 c000731 c000732 c000744 c000763 c001144 c001158 c001466 c001470 c001471 c001500 c001711 c004276 c004277 c004288 c004364 c004371 c004372 c004374 c004383 c004392 c004398`), 19 involve two tied indel or splice placements at a single locus (`NH:i:2`, such as `c004276` where STAR emits `16M248N53M1I80M` primary before `16M248N54M1I79M`, reversed in `rustar`). Only 3 cells (`c004288, c001144, c001158`) involve multi-copy repeats chained inside one ~590 kb window (`chr1:11165, 5365, 19165, 15165` in STAR against `5365, 19165, 15165, 11165` in `rustar`).

STAR 2.7.11b establishes output order through five steps:
- First, `source/ReadAlign_storeAligns.cpp` (L29–37) sorts `PC` by ascending read start and descending length at equal starts.
- During piece dispatch, `source/ReadAlign_stitchPieces.cpp` (L166–171) splits each `sjdb` hit into donor `(aRstart, aLengthD)` and acceptor `(aRstart + aLengthD, aLengthA)`. That acceptor fragment receives a later read offset and shorter length while still entering early in `PC` order.
- At window insertion, `source/ReadAlign_assignAlignToWindow.cpp` (L106–115) stops at `if (aRstart<WA[iW][iA][WA_rStart]) break;`. Insertion order alone breaks ties; length plays zero role.
- Inside recursive stitching, `source/stitchWindowAligns.cpp` (L336–351) visits include-before-exclude in `WA` order. Finalized transcripts covering an older entry replace it (`uOld == 0`, L267–303), whereas distinct transcripts append after equal-score, equal-`gLength` entries (L288–290).
- Finally, `source/ReadAlign_stitchPieces.cpp` (L328) and `source/ReadAlign_multMapSelect.cpp` (L26–44, L89–91) emit transcripts in window and in-window order, marking `trBest` primary.

In `rustar-aligner`, `cluster_seeds` (`src/align/stitch.rs` L1028–1041) matches STAR's insertion rule, but `stitch_seeds_core` at L3278 re-orders every window prior to recursion:

```rust
wa_entries.sort_by(|a, b| a.read_pos.cmp(&b.read_pos).then(b.length.cmp(&a.length)));
```

Line 3286 duplicates that comparator on the `MAX_WA_ENTRIES` path (unreached at default `seedPerWindowNmax = 50`). Because window deduplication (L2778–2821), post-finalization stable sorting (L3200–3204), and `mult_map_order` (`src/align/read_align.rs` L37–67) preserve discovery order, the swapped `WA` order propagates straight to SAM output.

Two cell traces demonstrate both shapes:

```
STAR WA                                   rustar WA (after L3278)
0 r=0 len=2  g=10950 sjA=10               0 r=0 len=2  g=10950 sjA=10
1 r=2 len=49 g=11164 sjA=10               1 r=2 len=64 g=11164
2 r=2 len=64 g=11164                      2 r=2 len=64 g=5364
3 r=2 len=64 g=5364                       3 r=2 len=64 g=19164
4 r=2 len=64 g=19164                      4 r=2 len=64 g=15164
5 r=2 len=64 g=15164                      5 r=2 len=49 g=11164 sjA=10
```

On `c004288` (66-nt read across a 4-copy repeat; forward seed `r=0 len=51` splits `2 + 49` on `sjdb` insert 10), locus `11164` is discovered twice. STAR finds both `11164` paths first, replacing index 0 in place so `11164` remains primary. Moving the 49-base `sjdb` half to slot 5 causes `rustar` to discover the second `11164` path last, triggering `REMOVE_OLD 0` and re-appending `11164` behind the three equal-score copies. On `c004276`, STAR places `r=16 len=49 sjA=4` (`53M1I80M`) ahead of `r=16 len=54` (`54M1I79M`), whereas `rustar` reverses them.

## Trace Verification and Practical Impact

1. **Trace classification (`evidence/traces_star_vs_rustar.tgz`, `evidence/classify_traces.py`):** Across all 22 cells, both aligners hold identical `WA` entries and diverge in ordering within exactly one window. Every tie (`shorter` ahead of `longer` in STAR) involves an `sjdb` fragment (`sjdb_ties >= 1, other_ties = 0`). Among remaining campaign cells, only `c004143` shows a `WA` order difference, governed there by [`ALN-04`](../ALN-04/).
2. **Patch runs:** Building [`fix.diff`](fix.diff) cleanly on `32fbbc1` (`rustar_clean_pB`; `evidence/cluster_logs/status_clean_pB.txt`) or via the switchable binary (`status_b1_B.txt`) makes all 22 cells match STAR across records, flags, and `HI` tags. Meanwhile, the other 24 campaign cells and all 45 companion default-parameter cells (`run_other_B.txt`) stay unchanged.

On real RNA-seq libraries, split `sjdb` seeds are ubiquitous. Practical exposure is bounded by condition 2: reads carrying an indel inside a homopolymer or short tandem repeat adjacent to an annotated splice site (`NH:i:2` at one locus), or tandem gene-cluster duplicates within ~590 kb. Downstream tools filtering on primary alignments (`!0x100`) see a swapped coordinate or indel placement. Dispersed genome-wide repeats (one locus per window) are unaffected. [`fix.diff`](fix.diff) removes `.then(b.length.cmp(&a.length))` at L3278 (and L3286 should match for consistency), leaving `cluster_seeds` order intact.
