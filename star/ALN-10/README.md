# ALN-10 — Redundant Second End-Extension Pass in `finalize_transcript` Collapses Soft-Clipped Variants

Under default `Local` end alignment, STAR 2.7.11b extends each transcript once at both ends inside the window stitcher, using the pre-extension seed span `Lprev` to bound allowed mismatches. Because `rustar-aligner` (`32fbbc1`) runs that initial extension inside `stitch_recurse` and then invokes a **second** extension pass inside `finalize_transcript` with `len_prev` set to the already-extended transcript length, a shorter soft-clipped variant expands to match its longer neighbor and gets erased by coordinate/CIGAR deduplication (`NH:i:1` instead of `NH:i:2`).

## Classification and Trigger Conditions

- **Defect attribution:** Bug in `rustar-aligner` (`32fbbc1`, `src/align/stitch.rs`).
- **Formal baseline status:** **New** root cause, absent from the 119-witness formal baseline (`DATAPOINTS.md`, where `R2` and `R3` cover `--alignEndsType EndToEnd` rather than default `Local`). Whether `ALN-10` also accounts for any reads in `rustar`'s unexplained `README.md` residual ("Same-span alignments collapsed ... `NH` is one lower") was not separately tested.
- **Trigger:** Default parameters (`<default>`). Two seeds lie along the exact same genomic diagonal—one long, one short—adjacent to a mismatch-dense read tail (~50% mismatch rate). Because `extendAlign` scales its mismatch allowance by `Lprev`, extending from the short seed halts early while extending from the long seed crosses the noisy stretch, yielding two equal-score transcripts with distinct soft clips.
- **Standalone patch check:** Applying [`fix.diff`](fix.diff) (`patch -p1` on `rustar` `32fbbc1`) standalone across all 107 witnesses removes the divergence on witness `c004415`; see [`../dedup/`](../dedup/).

## Output Divergence and Build Matrix

To run witness `c004415` (world `w0`, single-end 70-nt reverse-strand read):

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are written. STAR emits both `50M20S` (`nM:i:1`, primary) and `65M5S` (`nM:i:8`) at `chr1:42` with `AS:i:47`, `NH:i:2`, and MAPQ `3` (`100.00%` multimapping in `Log.final.out`), whereas `rustar_ref` emits `65M5S` alone with `NH:i:1` and MAPQ `255` (`0.00%` multimapping). Captured in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1
< r0	16	chr1	42	3	50M20S	*	0	0	TCACGGGGTTAAGTGCTTGCAGCAGAACGCGGTAATCACCTATCTATCATGCACCATTATGGTATACCCA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:1	AS:i:47	nM:i:1
< r0	272	chr1	42	3	65M5S	*	0	0	TCACGGGGTTAAGTGCTTGCAGCAGAACGCGGTAATCACCTATCTATCATGCACCATTATGGTATACCCA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:2	HI:i:2	AS:i:47	nM:i:8
---
> r0	16	chr1	42	255	65M5S	*	0	0	TCACGGGGTTAAGTGCTTGCAGCAGAACGCGGTAATCACCTATCTATCATGCACCATTATGGTATACCCA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:47	nM:i:8
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Build comparisons follow [`../METHODS.md`](../METHODS.md) (ignoring timings, `@PG`/`@CO`, `-nan%`, mate order, and dual failures):

| STAR | rustar | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: `Aligned.out.sam` (2 STAR records against 1 `rustar` record); `Log.final.out` multimapper share `100.00%` against `0.00%` |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Identical, apart from `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, apart from `-nan%` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, apart from `-nan%` (`Y10-2`) |

## Code Comparison and Step-by-Step Arithmetic

STAR 2.7.11b extends each transcript once:
- Inside `source/stitchAlignToTranscript.cpp` (L78–93, L314–315), two seeds sharing one diagonal are never stitched together (`jCan` stays `999`), so each seed initiates an independent transcript.
- Within `source/stitchWindowAligns.cpp` (L35–81), both read ends extend once (5' read end first) before scoring.
- During `source/extendAlign.cpp` (L69–70), a running score peak is accepted only if `nMM + nMMprev <= min(pMMmax * double(Lprev + i + 1), double(nMMmax))`, where `Lprev = tR2 - trA.rStart + 1` is the pre-extension length and `pMMmax = 0.3` (`--outFilterMismatchNoverLmax`).
- At window recording (`source/stitchWindowAligns.cpp` L267–285), a transcript contained within an existing one (`uNew == 0`) is discarded only when its score is strictly lower (`Score < wTr[iTr]->maxScore`, L274); equal-score variants survive into `multMapSelect`.

In `rustar-aligner`:
- First, `stitch_recurse` (`src/align/stitch.rs` L2591–2735) performs STAR's extension pass and preserves both equal-score transcripts through window gating and deduplication (L2758–2821).
- Later, `finalize_transcript` (`src/align/stitch.rs` L1933–2013) runs a **second** extension pass on the already-extended transcript using `len_prev = transcript_len` and `n_mm_prev = wt.n_mismatch`.
- Afterwards, `src/align/read_align.rs` (L495–506) deduplicates transcripts with identical coordinates and CIGAR strings.

Hand arithmetic from `extendAlign.cpp` on `c004415` matches both tools' records cleanly. In genomic orientation, `r0` matches `chr1:42` across bases `0–49` with 1 mismatch at base `39`, followed by 8 matches and 7 mismatches across bases `50–64`. Two diagonal seeds enter the window (`wa[0]: read_pos=0 length=39 sa_pos=41` as `X`, and `wa[3]: read_pos=42 length=8 sa_pos=83` as `Y`):

1. **Transcript `{X}`:** Extending rightward with `Lprev = 39` hits a score peak at base `64` with `8` total mismatches. Because `8 <= min(0.3 * (39 + 26), 10) = 10` holds, `{X}` becomes `65M5S` with score `49 - 2 = 47`.
2. **Transcript `{Y}` in STAR and `stitch_recurse`:** Because `r0` aligns on the reverse strand, its 5' read end (right genomic end) extends first with `Lprev = 8`. At base `64`, `7` mismatches fail `7 <= min(0.3 * (8 + 15), 10) = 6.9`, leaving the right boundary at base `49`. Leftward extension then reaches base `0`, producing `50M20S` with score `48 - 1 = 47`. STAR retains both (`NH:i:2`).
3. **Second pass on `{Y}` in `finalize_transcript`:** Re-invoking right extension with `len_prev = 50` and `1` prior mismatch evaluates `1 + 7 = 8 <= min(0.3 * (50 + 15), 10) = 10`. Now `{Y}` advances to base `64` (`65M5S`), matching `{X}` (`transcript[0]: ... cigar=65M5S` and `transcript[1]: ... cigar=65M5S` in the `rustar` trace) before deduplication drops it (`NH:i:1`).

## Patch Validation, Practical Scope, and Files

[`fix.diff`](fix.diff) restricts `finalize_transcript` so ends are extended there only when `--alignEndsType` forces full-length extension (`extend_left_to_end` / `extend_right_to_end` under `EndToEnd` or `Extend5pOfRead1`), leaving `Local` mode to the single pass in `stitch_recurse`. Tested via `cargo build --release --offline --locked` (no LTO, 16 codegen units; `evidence/runall.sh`) across the 45 analyzed reproducers (`../results/analysed_reproducers.tsv`):
- `ALN-10/fix.diff` alone (`evidence/results_s4.tsv`) makes `c004415` match STAR across both records (`NH:i:2`, MAPQ `3`, record order) while leaving the other 44 cells unchanged.
- Applying all five campaign patches (`results_all.tsv`) brings all 45 / 45 cells into agreement.
- Checking the 144-seed alignment corpus (`seeds/align/*.bin` on `worlds_b` with `srf_tool sig` and `srf_tool replay`, both default and `SRF_NOPARAMS=1`) shows zero regressions across all 76 clean seeds and 68 `Y10-5` (`sam:order`) findings.

In practice, `ALN-10` triggers at a low-to-moderate rate whenever a ~15-bp adapter remnant, chimeric tail, or low-quality 3'/5' tail (~50% mismatch density) sits next to a short diagonal seed—inflating MAPQ from `3` to `255`, raising unique-read counts, or lengthening soft-clipped tails on any transcript originally capped by `pMMmax * Lprev`.

| File | Description |
|---|---|
| `genome.fa`, `reads_1.fq` | Reference FASTA and single-end FASTQ input decoded from `case.bin` (`c004415`) |
| `run.sh`, `observed/` | Reproduction script and captured logs (`run.log` plus patched builds) |
| `fix.diff` | `rustar-aligner` patch (`32fbbc1`) skipping redundant `Local` extension in `finalize_transcript` |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, campaign evaluation tables, and structured metadata |
