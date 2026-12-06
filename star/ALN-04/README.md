# ALN-04 — Inverted Capacity Guard When an Alignment Window Fills Exclusively With Anchor Seeds

Whenever an alignment window reaches `--seedPerWindowNmax` (`50`) with every stored entry marked as an anchor (`<= --winAnchorMultimapNmax`, default `50`), STAR 2.7.11b aborts the entire read as soon as any non-overlapping 51st seed alignment arrives for that window. Because `rustar-aligner` (`32fbbc1`) checks whether an incoming non-anchor is "too short" before testing whether the window holds only anchors, non-anchor arrivals are silently skipped instead of aborting the read.

## Classification and Trigger Conditions

- **Defect attribution:** Bug in `rustar-aligner` (`32fbbc1`), which reverses the order of two guards inside `cluster_seeds` (`src/align/stitch.rs`). STAR's explicit capacity guard is harsh—discarding even full-length unique hits in other windows—yet `rustar`'s divergence is an unintended port inaccuracy.
- **Formal baseline status:** **New** root cause, absent from the 119-witness formal baseline (`DATAPOINTS.md`). Although `Y9-4` shares a similar surface symptom (STAR `"unmapped: other"` against `rustar` `"too short"` or mapped), `Y9-4` requires `Lread < outFilterMatchNmin` or a best score of `0`. Two unexplained entries in `rustar`'s `README.md` / `DIVERGENCE.md` §5—"Unmapped-read category" (`1` yeast, `17` `chr21`, and `73` fusion reads where STAR builds zero windows while `rustar` stitches one) and "A pair STAR leaves unmapped" (`1` `chr21` pair mapped to 10 loci by `rustar`)—match `ALN-04`'s signature, though those reads were not directly re-tested.
- **Trigger:** Default parameters (`--seedPerWindowNmax 50`, `--winAnchorMultimapNmax 50`). One window accumulates 50 anchor seed alignments, and a 51st seed alignment that does not overlap an existing diagonal in that window arrives with `> 50` genomic loci (a non-anchor). When the 51st arrival is itself an anchor, both aligners drop the read.
- **Standalone patch verification:** Building [`fix.diff`](fix.diff) alone on `rustar` `32fbbc1` and testing all 107 witnesses removes the divergence on this witness (`c004414`) as well as [`ALN-06`](../ALN-06/); see [`../dedup/`](../dedup/).

## Output Divergence and Build Matrix

To execute witness `c004414` locally:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are populated. Unmodified STAR marks `r0` as `"unmapped: other"` (`100.00%`) and writes no SAM line, whereas unmodified `rustar` maps `r0` uniquely (`39M13S`, `AS:i:38`). Captured output in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
0a1
> r0	0	chr1	14582	255	39M13S	*	0	0	GAGTAAACGCTTATGGAACGCAGAACCCTTGCGCGCCAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:38	nM:i:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Results across reference and patched builds (build definitions and excluded comparison fields—timings, `@PG`/`@CO`, `-nan%` lines, mate ordering, dual failures—are documented in [`../METHODS.md`](../METHODS.md)):

| STAR | rustar | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: `Aligned.out.sam` (`0` STAR records against `1` `rustar` record); `Log.final.out` `% of reads unmapped: other` `100.00%` against `0.00%` |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Identical, apart from `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, apart from `-nan%` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, apart from `-nan%` (`Y10-2`) |

## Internal Mechanics in C++ and Rust

Inside STAR (`source/ReadAlign_assignAlignToWindow.cpp` L68–83), hitting window capacity triggers an immediate scan for the shortest non-anchor before examining the incoming seed:

```cpp
if (nWA[iW]==P.seedPerWindowNmax) {//too many aligns per window ...
    WALrec[iW]=Lread+1;
    for (uint iA=0; iA<nWA[iW]; iA++) {
        if (WA[iW][iA][WA_Anchor]!=1) WALrec[iW]=min(WALrec[iW],WA[iW][iA][WA_Length]);
    };
    if (WALrec[iW]==Lread+1) {//this could happen if there are too many anchors
        mapMarker=MARKER_TOO_MANY_ANCHORS_PER_WINDOW;
        nW=0;
        return;
    };
    if (!aAnchor && aLength < WALrec[iW]) return; // <- only tested AFTER the all-anchors exit
```

Setting `nW = 0` causes `source/ReadAlign_stitchPieces.cpp` (L129–185, L269, L344–348) to skip window stitching while leaving `trBest` at `trInit` (score `0`), which `source/ReadAlign_mappedFilter.cpp` (L5–7) classifies as `unmappedOther` (`unmapType = 0`).

In `rustar-aligner`, `cluster_seeds` (`src/align/stitch.rs` L990–1020) places the non-anchor length filter ahead of the all-anchors abort:

```rust
if window.alignments.len() >= seed_per_window_nmax {
    let min_non_anchor_len = ... .filter(|wa| !wa.is_anchor) ... .min().unwrap_or(usize::MAX);
    window.wa_lrec = min_non_anchor_len;
    if length < min_non_anchor_len && !is_anchor_seed {
        continue; // New entry too short          <- taken first
    }
    window.alignments.retain(|wa| wa.is_anchor || wa.length > min_non_anchor_len);
    if window.alignments.len() >= seed_per_window_nmax {
        too_many_anchors = true;                  // <- STAR's exit, reached only for an anchor
        break 'outer;
    }
}
```

When all 50 stored entries are anchors, `min_non_anchor_len` evaluates to `usize::MAX`. Any incoming non-anchor satisfies `length < usize::MAX` and hits `continue` at L1006–1008 (and `window.wa_lrec = usize::MAX` rejects subsequent non-anchors earlier at L929–931). Consequently, `too_many_anchors = true` is never reached unless the 51st arrival is also an anchor, and `rustar` proceeds to stitch all surviving windows.

## Empirical Evidence Across Fuzzing Campaigns

Two independent campaigns hit this exact code path across 20 world-`w2` reproducers (`../results/analysed_reproducers.tsv`), where `genome.fa` contains a 63-base poly-A tract at `chr1:3501–3563`. Inside a 63-base homopolymer, a 15-A seed has 49 loci and a 14-A seed has 50 loci (both anchors), whereas a 13-A through 7-A seed found from the opposite search direction has 51–63 loci (non-anchor).

### 1. Nineteen Unmapped-Category, Mapped-Only, and STARsolo Cells
Cells `c000257 c000261 c000262 c000263 c001998 c004009 c004038 c004054 c004131 c004133 c004143 c004163 c004243 c004411 c004414 c004491 c004492 c004494 c004496` span 12 `LOG: unmapped categories` cases, 3 `mapped only by rustar` cases, and 4 of 5 solo cases. While STAR marks every read `"unmapped: other"`, `rustar_ref` produces three outcomes:
- **`mapped to too many loci`:** `c004038, c004054, c004131, c004133, c004143, c004243, c000261`. On `c004054` (14-base poly-A read), 50 `A14` loci fill window 0; a reverse-search `A7` seed (63 loci) has its overlapping diagonals absorbed before the first new diagonal triggers `MARKER_TOO_MANY_ANCHORS_PER_WINDOW` in STAR, whereas `rustar` stitches 50 score-14 transcripts.
- **`unmapped: too short`:** `c004009, c004163, c000257, c000262, c000263`.
- **Mapped uniquely:** `c004411` (`137M13S`, `AS:i:135`, where a 137-nt unique seed plus 49 `r=135 len=15` anchor hits fill window 0 before `r=137 len=13` with 51 loci arrives), `c004414` (`39M13S`), `c001998` (`50M` + `55M29S`), and STARsolo cells `c004491, c004492, c004494, c004496` (altering `Features.stats`, `Summary.csv`, and count matrices).

Instrumented STAR (`evidence/star_instrumentation.diff`, `STAR_DBG=1`) logs `DBG TOO_MANY_ANCHORS ... anchor=0 nrep=51..63` and `mapMarker=999905` in all 19 cells and nowhere else (`evidence/traces_star_vs_rustar.tgz`, `evidence/classify_traces.py`). Patched `rustar` traces report the exact same trigger seed (`new r=137 len=13 g=3500 anchor=false nrep=51` on `c004411`). Clean build `rustar_clean_pA` (`fix.diff` on `32fbbc1`; `evidence/cluster_logs/status_clean_pA.txt`, `run_clean_pA.txt`) brings all 19 cells into parity modulo `-nan%` in [`ALN-06`](../ALN-06/). Switchable build `status_b1_A.txt` confirms the same result, and all other 27 cells stay unchanged.

### 2. Spliced `chr2` Witness `c004488` and Black-Box Perturbations
On `c004488` (320-nt read ending in 14 As), anchor seed `read_pos=306 len=14 n_loci=50` fills the `chr1` window (`3501..3550`). Next, non-anchor `read_pos=307 len=13 n_loci=51` (`3501..3551`) shares diagonals with 50 entries (`g` on the diagonal of `g-1`) before locus `3501` reaches the capacity guard. STAR aborts the entire read (`unmapped: other = 1`). Meanwhile, `rustar_ref` skips the non-anchor and maps the `chr2` window (`chr2:436 26M4D131M292N150M13S`, `NH:i:1`, MAPQ `255`, `AS:i:297`), adding `chr2 597 888` to `SJ.out.tab`.

Black-box perturbations on unmodified `STAR_ref` (`evidence/s5_variants.sh`, `evidence/dbg.sh`) confirm that STAR maps `c004488` the instant the `chr1` window stops holding 50 anchors:

| Perturbation on `c004488` | `STAR_ref` | `rustar_ref` |
|---|---|---|
| Unmodified (14-A tail) | `unmapped: other` | `26M4D131M292N150M13S` |
| Trim 1 base (13 As, zero seeds `<= 50` loci) | `26M4D131M292N150M12S` | `26M4D131M292N150M12S` |
| Trim 2 or 4 bases | `...11S` / `...9S` | Identical |
| `--seedPerWindowNmax 51` or `60` | `26M4D131M292N150M13S` | Identical |
| `--winAnchorMultimapNmax 49` | `26M4D131M292N150M13S` | Identical |

Compiled via `cargo build --release --offline --locked` (no LTO, 16 codegen units; `evidence/runall.sh`), standalone `ALN-04/fix.diff` (`evidence/results_s5.tsv`) makes `c004488` match STAR while leaving the other 44 cells unchanged, and all five campaign patches (`evidence/results_all.tsv`) bring 45/45 into parity. Across the 144-seed corpus (`seeds/align/*.bin` on `worlds_b` via `srf_tool sig` and `srf_tool replay`, with and without `SRF_NOPARAMS=1`), all 76 clean seeds and 68 `sam:order` (`Y10-5`) signatures remain unchanged.

## Real-Data Scope, Fix, and Files

On full mammalian genomes, poly-A tails rarely trigger `ALN-04` because `A15` exceeds 50 genome-wide copies and is not an anchor. Instead, realistic triggers (~`1` in `10^5` reads) arise in tandem arrays, minisatellites, rDNA/tRNA clusters, or microsatellites containing 25–50 local copies chained within ~590 kb (`winAnchorDistNbins 9 * 65536`), or 3'-biased reads over medium-copy homopolymers (`k >= 13`, length `>= k + 49`). Applying [`fix.diff`](fix.diff) moves the all-anchors `too_many_anchors = true; break 'outer;` guard ahead of `length < min_non_anchor_len && !is_anchor_seed` in `cluster_seeds`.

| Path | Description |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq` | Annotation, reference genome, and single-end input (`c004414`) |
| `run.sh`, `observed/` | Test harness and recorded logs across reference and patched builds |
| `fix.diff` | 8-line `rustar-aligner` patch (`32fbbc1`) reordering the capacity check |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzzer seed, trace archives/scripts, and structured metadata |
