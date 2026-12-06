# ALN-07 — Ambiguous `N` Bases During Splice and Deletion Boundary Scans Diverge From STAR's Raw-Code Matching

When stitching two seeds across a splice junction or deletion (`gGap > rGap`), STAR 2.7.11b walks across `N` bases without stopping in phase 1 and compares raw integer base codes (`0..4`) during phase 2—scoring a read `N` (`4`) atop a genome `N` (`4`) as a match. By contrast, `rustar-aligner` (`32fbbc1`) halts its leftward walk at the first genome `N` and skips score updates whenever either genome side is `N`. Within the 119-witness formal baseline, this defect corresponds to **`X1-6`**, extended here to cover `N`-on-`N` matches and cases where STAR splices a read that `rustar` leaves unmapped.

- **Defect attribution:** Bug in `rustar-aligner` (`32fbbc1`, `src/align/score.rs`). Although STAR carries a `?TODO? if genome base is N, how to score?` note at `source/stitchAlignToTranscript.cpp` L115, `rustar`'s alternative aligns read sequence directly onto assembly gaps (`c004403`, `c004409`).
- **Baseline correspondence:** Known mechanism **`X1-6`** in the 119-witness formal baseline (identical source lines and two-hunk fix). Fuzzing adds two new regimes: reads carrying `N` across genome `N` tracts or IUPAC ambiguity codes (`M`, `R`, `S`, encoded as `N` by both tools), and lost splices in `rustar`.
- **Trigger:** Default parameters (`<default>`) whenever two seeds bridge a deletion or intron whose scan window overlaps a genome `N` (assembly gap, hard mask in world `w2`, or IUPAC symbol in world `w4`).
- **Standalone patch check:** Applying [`fix.diff`](fix.diff) (`patch -p1` on `rustar` `32fbbc1`) standalone across all 107 witnesses removes the discrepancy on witness `c004377`; see [`../dedup/`](../dedup/).

## Source-Level Scan Comparison

Inside `source/stitchAlignToTranscript.cpp`, STAR evaluates candidate cut offsets `jR` in three stages:
- **Phase 1 (leftward walk, L104–109):** `if (R[rAend+jR1]!=G[gBstart1+jR1] && G[gBstart1+jR1]<4 && R[rAend+jR1]==G[gAend+jR1]) Score1 -= scoreMatch;` never breaks on genome `N`.
- **Phase 2 (rightward scan, L114–117, first maximum wins at L149):** `if (R==G[donor] && R!=G[acceptor]) Score1+=scoreMatch; if (R!=G[donor] && R==G[acceptor]) Score1-=scoreMatch;` compares raw codes without filtering `4`. Consequently, a read `N` atop a genome `N` counts as a match for that side, whereas an ordinary read base (`0..3`) atop a genome `N` counts against that side.
- **Post-scan scoring and acceptance (L177–195, L314–315):** Flanking bases are subsequently scored with `G[g1]<4 && R[rAend+ii]<4` (`N` positions cost zero in `AS`), and non-canonical junctions require zero stitch mismatches.

Inside `src/align/score.rs` (`find_best_junction_position`), `rustar-aligner` diverges in both scan phases while keeping the same non-canonical mismatch gate (`stitch_mismatch_allowed` at `src/align/stitch.rs` L1542–1544):
- **Phase 1 (L463–465):** `if g_up >= 4 || g_dn >= 4 { break; }` aborts the leftward walk immediately upon hitting a genome `N`, clamping the scan start at `jR = 0` instead of stepping inside the left seed.
- **Phase 2 (L510–516):** `if gu < 4 && gd < 4 { ... }` skips running-score updates whenever either genome side holds `N`, leaving the scan curve flat across `N` runs so the leftmost tied offset or a distant canonical motif bonus wins.

## Reproducing Witness `c004377` and Build Matrix

Execute the witness script directly:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs appear in `out/star/` and `out/rustar/` within seconds. Adjacent to a genome `M` code, STAR places the 1-bp deletion right of the `N` (`23M1D22M`), whereas `rustar_ref` places it at `jR = 0` (`22M1D23M`) at identical `AS:i:39`, as logged in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	0	chrUn_gl000220	531	255	23M1D22M	*	0	0	TTCATTTACGAAGGATCATATTNACTCATGTAAAGGGCAACGCTT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:39	nM:i:0
---
> r0	0	chrUn_gl000220	531	255	22M1D23M	*	0	0	TTCATTTACGAAGGATCATATTNACTCATGTAAAGGGCAACGCTT	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:39	nM:i:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Build comparisons follow [`../METHODS.md`](../METHODS.md) (ignoring timings, `@PG`/`@CO`, `-nan%`, mate order, and dual failures):

| STAR | rustar | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Aligned.out.sam` (`23M1D22M` against `22M1D23M`) |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical |

## Campaign Evidence and Scan Instrumentation

Two fuzzing campaigns hit `ALN-07` across 27 analyzed reproducers (`../results/analysed_reproducers.tsv`).

### 1. Twenty-Three Indel-Shift, Score-Shift, and Multiplicity Cells
Across 23 cells (mostly reads carrying `N` over genome `N`, plus ordinary read bases over genome `R`/`S` in `c003499` and `c004421`), three divergence patterns emerge:

| Pattern | Representative examples | Affected cells |
|---|---|---|
| Equal-score shifted gap (further left in `rustar`) | `c004377`: `23M1D22M` vs `22M1D23M`; `c004283`: `36M30N64M` vs `23M30N77M`; `c000897`: `120M35N31M` vs `102M35N49M` (also shifts `SJ.out.tab` col 9 overhang in `c001724 c001714 c004382 c004437`) | `c000897 c001529 c001742 c001833 c001724 c001714 c000917 c004377 c004382 c004393 c004283 c004376 c004381 c004286 c004279 c004287 c004437` |
| Altered alignment and `AS` | `c000928`: `18M8542N82M` (AS 187) vs `20S80M` (AS 178); `c000880`: `55M20D12M80N113M` (AS 159) vs `55M100N125M` (AS 189); `c003430`: `28S72M`+`10M3981N5M963N85M` (AS 70) vs `9S22M1761N69M`+`9S22M4461N69M` (AS 73, adding `rustar`-only `SJ.out.tab` lines); `c003499`: `20M36N41M21N239M` (AS 281) vs `20M36N53M21N227M` (AS 275, `nM:i:7`) | `c000928 c000880 c003430 c003499` |
| Changed `NH` / MAPQ | `c004421`: STAR `143M8D171M` (`NH:i:1`) vs `rustar` adding `142M8D172M` (`AS:i:292`, `NH:i:2`, MAPQ `3` because two seed pairs choose `jR=127` vs `128`, score 96 vs 98); `c004419`: STAR two loci (`26M1651N294M`, `26M4351N294M`, `NH:i:2`) vs `rustar` one (`NH:i:1`, MAPQ `255`) | `c004421 c004419` |

Scan instrumentation (`evidence/patches/DBG-scan.diff`, `RUSTAR_DBG_SCAN=1`, comparing `dbg0` against patched `dbg1` across 10 cells in `evidence/scan/<cell>_dbg0.txt` and `_dbg1.txt`) confirms each shift:

| Cell | Gap context | Unpatched `rustar` (`dbg0`) | Patched `rustar` (`dbg1`, STAR rule) | Alignment transition |
|---|---|---|---|---|
| `c004377` | 1-bp deletion beside genome `M` | Scan from `0` (stopped at `N`); best `jR=0`, score `0` | Scan from `-3`; best `jR=1`, score `4` | `22M1D23M` -> `23M1D22M` |
| `c004283` | 30-bp intron, 13 read `N` on 13 genome `N` | Scan from `0`; best `jR=0`, score `-8` | Scan from `-22`; best `jR=13`, score `21` | `23M30N77M` -> `36M30N64M` |
| `c000928` | 8542-bp intron, acceptor starts with `NN` | Scan from `0`; best `jR=5` (`CT/GC`, `-6 > -8`), rejected (2 MM) | Scan from `-17`; best `jR=0`, score `10`, accepted | `20S80M` -> `18M8542N82M` |
| `c000880` | 100-bp intron over `N` run | Scan from `0`; `jR=0` (`-8`), 12 bases on `N` free, accepted | Scan from `-54`; `jR=9` (`51`), rejected (5 MM non-canon); takes `20D+80N` | `55M100N125M` (189) -> `55M20D12M80N113M` (159) |
| `c003499` | 21-bp intron beside genome `R` | Best `jR=12` (`GT/AG`, `-5`), accepted with 7 MM | `jR=0` (`-6`) ties `jR=12` (`-6`), leftmost wins | `...53M21N227M` (275) -> `...41M21N239M` (281) |
| `c004419` | Two 26-bp seed copies before 26 `N`-on-`N` | Copy at `5398` picks `jR=33` (`GT/AG`, `-5`, 5 MM, drops from range) | Both copies scan from `-25`, pick `jR=0` (`18`) | 1 locus (`NH:i:1`) -> 2 loci (`NH:i:2`) |

Compiled via `cargo build --release --offline --locked` (no LTO, 16 codegen units; `evidence/runall.sh`), standalone `ALN-07/fix.diff` (`evidence/results_s1.tsv`) makes 22 of 23 cells identical to STAR. Cell `c003499` retains only [`ALN-09`](../ALN-09/). Meanwhile, the other 22 campaign cells stay unchanged, and combining all five patches (`results_all.tsv`) resolves 45 of 45. Single-end mate controls (`results_se_ref.tsv`, `results_se_all.tsv`) eliminate all 12 gap-mate divergences. Across the 144-seed corpus (`seeds/align/*.bin` on `worlds_b` via `srf_tool sig` and `replay` with and without `SRF_NOPARAMS=1`), all 76 clean seeds and 68 `Y10-5` `sam:order` findings remain intact.

### 2. Four Lost-Splice versus Gap-Alignment Cells (`w2`)
Four cells (`c001839 c004401 c004403 c004409`) hit `N` tracts at `chr1:4300–4310`, `7000–7100`, and `12000–12037`:
- **Gap-aligned splices in `rustar` (`c004403`, `c004409`):** On `c004403` (8-nt gap `TAA` + 5 `N` upstream of `7100`), STAR's `-1` acceptor `N`-on-`N` updates place the peak at `jR=3` with 2 donor mismatches, rejecting the non-canonical stitch (`-1000007`). Skipping `N` leaves `rustar` at `jR=0` with 0 mismatches (`23M6205N47M`, `AS:i:51`, exon B starting at `7092` inside the gap). Cell `c004409` likewise maps `51M7008N149M` at `7059` (`AS:i:146`), switching from `jR=0` to rejected `jR=5` once patched.
- **Lost splices in `rustar` (`c004401`, `c001839`):** Within `c004401` (10 `N`-on-`N` donor bases), STAR adds `+10` to pick `jR=13` (`32M10966N43M`, `AS:i:54`). Skipping `N` makes `rustar` tie `jR=-2` (`CT/GC`, penalty 4) against `jR=13` (penalty 8) and fail the mismatch gate (`32S43M`, too short). For paired-end `c001839` (12 acceptor `N`-on-`N` bases), STAR holds `jR=0` (`31M100N75M4S`, `AS:i:144`). Instead, `rustar` jumps to `jR=15` (`CT/GC`), fails the mismatch test, and drops the pair (`43S63M4S`, score 121).

Traces (`evidence/traces_star_vs_rustar.tgz`) verify identical `WA` lists across all four cells. Clean build `rustar_clean_pC` (`evidence/cluster_logs/status_clean_pC.txt`, `run_clean_pC.txt`) makes `c004401`, `c004403`, and `c004409` match STAR. Pair `c001839` agrees modulo `Y10-5` mate order (FLAG 163 before 83), and 22 of 23 affected cells in the companion 45-cell run (`run_other_C.txt`, `job_other.log`) resolve cleanly.

## Practical Scope and Directory Contents

On standard human or mouse references, impact is confined to spliced or indel-containing reads near scaffold gaps, hard-masked repeats, or rare IUPAC characters (`N`-on-`N` mainly affects simulated reads sampled across `N` runs). Hard-masked or IUPAC-rich assemblies see higher rates. [`fix.diff`](fix.diff) applies the two `src/align/score.rs` edits restoring STAR's scan rules.

| File | Description |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq` | Annotation, reference FASTA, and single-end input (`c004377`) |
| `run.sh`, `observed/` | Reproduction script and captured logs across reference and patched builds |
| `fix.diff` | Two-edit `src/align/score.rs` patch for `rustar-aligner` (`32fbbc1`) |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, scan-trace logs/tables, and structured witness metadata |
