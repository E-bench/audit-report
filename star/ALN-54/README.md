# ALN-54 — `--seedSearchLmax` Truncates Existing Seeds Instead of Running STAR's Extra Capped Search

When `--seedSearchLmax` exceeds default `0`, STAR 2.7.11b keeps its normal maximal-mappable-prefix chain intact and appends one extra length-capped search per start offset and direction. Instead, `rustar-aligner` (`32fbbc1`) truncates normal seeds in place. No extra search runs. Matched to **F4** in the 119-witness formal baseline, this defect is a `rustar-aligner` bug. Investigation also uncovered an undocumented upstream quirk: STAR bounds the backward extra search by read start (`Shift+1`) rather than the `N`-free piece start, letting a seed cross a read `N` aligned over a genomic `N`/IUPAC code and score it as a match. Off by default (flagged `"not very efficient"` in upstream comments), enabling `--seedSearchLmax > 0` perturbs most reads in unpatched `rustar`. All long matches get shortened.

## Five Affected Cells & `N`-Spanning Quirk

Across `../results/analysed_reproducers.tsv`, five cells exercise `--seedSearchLmax` (`5, 10, 50, 50, 100`):
- **Identical CIGAR, `AS` `+1` in STAR (`c339325` at `100`, `c156455` at `50`):** `c339325` (`72M`) scores `70` in STAR (for `71, 72, 73, 100`, versus `69` at `0`) and `69` in `rustar`, while `c156455` (`33M449N214M219N73M` + `100M`) scores `421` vs `420`. Both place a read `N` directly over a non-ACGT reference byte (`c339325`: read base `24` over `R` at `chrUn_gl000220:2694`; `c156455`: read base `259` over `chr1:13466`). Starting from the final base of `c339325`, STAR's backward extra pass crosses base `24` (`N` code `4 == 4`) to form one 72 bp piece worth `72 - 2 = 70`. Without that pass, splitting into 24 bp and 47 bp pieces scores `0` on `N` (`69`).
- **In `c343423` (value `5`):** `r0` yields `NH` `2` in STAR vs `1` in `rustar`. Read `r1` becomes unmapped `"other"` in STAR (`STAR_DBG`: 5 bp extra pieces hit 42–46 loci, act as anchors, and trip `MARKER_TOO_MANY_ANCHORS_PER_WINDOW`, `nW=0`), yet maps `70M671N103M409N124M285N23M` in `rustar`.
- **On `c163079` (value `10`):** STAR emits `6S6M292N24M23N17M612N47M`, whereas `rustar` emits `11S20M23N20M612N49M` (both `AS` `171`).
- **For witness `c344721` (value `50`, bundled here):** STAR writes `11S107M22N182M` (`AS` `277`, `1.73%` mismatch rate), while `rustar` writes `11S97M22N192M` (`AS` `281`, `1.04%` mismatch rate).

## Source Implementation & Patch (`fix.diff`)

- **STAR (`source/ReadAlign_mapOneRead.cpp` L59–87, `source/SuffixArrayFuns.cpp` L26–45, `source/stitchWindowAligns.cpp` L327):** runs the standard MMP chain (L59–79), then executes `maxMappableLength2strands(Shift, seedLength, iDir, ...)` (L81–87, even if `flagDirMap` skipped the chain) with `seedLength = min(P.seedSearchLmax, iDir==0 ? (splitR[0][ip]+splitR[1][ip]-Shift) : (Shift+1))`. Raw numeric comparison in `compareSeqToGenome` equates read `N` (`4`) with genome `N` (`4`), and `stitchWindowAligns.cpp` awards `scoreMatch` across the full initial piece.
- **Rust port (`src/align/seed.rs` L456–460):** runs `if params.seed_search_lmax > 0 && seed.length > params.seed_search_lmax { seed.length = params.seed_search_lmax; }`, shortening normal matches while keeping the uncut suffix-array interval—losing anchors instead of adding short candidates.

At default `--seedSearchLmax 0`, all five cells match (`evidence/logs/exp1.log`). Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) removes the truncation and appends STAR's capped extra search bounded forward by piece end and backward by read start. Built standalone in `SB11` (`evidence/results.tsv`) and verified across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) aligns all five cells—including both `N`-spanning cases—across SAM, `SJ.out.tab`, and `Log.final.out` (modulo `-nan%` `Y10-2` on `c343423`) without affecting any other cell.

## Reproducing `c344721` & Build Matrix

Run `./run.sh` to build indices and align `reads_1.fq` into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| File / Folder | Purpose |
|---|---|
| `genome.fa`, `reads_1.fq`, `case.bin` | Genome FASTA, single-end FASTQ read, and fuzzing seed |
| `run.sh`, `fix.diff` | Reproduction script and `32fbbc1` Rust patch |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched logs, experiment tables, and structured metadata |

| STAR Binary | rustar Binary | Outcome (`c344721`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (stock) | `rustar_ref` (stock) | `Aligned.out.sam` (1 each), `SJ.out.tab`, and `Log.final.out` (`1.73%` vs `1.04%` mismatch) differ |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, 43 patches) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical |

Stock `observed/run.log` (excluding timings, `@PG`/`@CO`, `-nan%`, mate order, and dual failures):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	0	chr1	4216	255	11S107M22N182M	*	0	0	GTGGGGCCGCTAGAAGCATTGACCCTTGATGTAGTCGCGCCACGCTCTATACTGCAGCAGTTTAGCTACCTGGGCAGGACACGTAGGAGTTACTCGTAGCAAAAGGGCGTCTTTTCACGAATCGGAATGGAGATACGGTATAGGTTCGTTCTTTGCCGAGTGGTTAGAGACTCTAATT
---
> r0	0	chr1	4216	255	11S97M22N192M	*	0	0	GTGGGGCCGCTAGAAGCATTGACCCTTGATGTAGTCGCGCCACGCTCTATACTGCAGCAGTTTAGCTACCTGGGCAGGACACGTAGGAGTTACTCGTAGCAAAAGGGCGTCTTTTCACGAATCGGAATGGAGATACGGTATAGGTTCGTTCTTTGCCGAGTGGTTAGAGACTCTAATTT
--- SJ.out.tab (STAR < > rustar)
1c1
< chr1	4323	4344	2	2	0	1	0	107
---
> chr1	4313	4334	1	1	0	1	0	97
```
