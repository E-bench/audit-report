# ALN-51 — `--seedPerReadNmax` Enforced Per Mate Instead of Across the Combined Read Pair

For paired-end inputs, STAR 2.7.11b counts stored pieces across both mates combined and aborts with fatal status `103` once their sum exceeds `--seedPerReadNmax`, whereas `rustar-aligner` (`32fbbc1`) checks each mate independently. Matched to **Y9-2** in the 119-witness formal baseline, this discrepancy is a `rustar-aligner` bug. When two mates stay individually within `--seedPerReadNmax` yet exceed it together, only upstream aborts. The default limit of `1000` is never reached in normal runs. Lowering that cap exposes the split immediately.

## Source Inspection & Threshold Sweeps (`c172788`)

On paired-end cell `c172788` (`../results/analysed_reproducers.tsv`, 2 x 100 bp in world `w2` at `--seedPerReadNmax 20`), upstream aborts with code `103` (`EXITING because of FATAL error: too many pieces pere read`). Meanwhile, `rustar_ref` exits `0` and maps `20M635N52M319N28M` / `31S69M` (`AS` `152`).

- **In STAR (`source/ReadAlign_storeAligns.cpp` L44–51):** whole-read counter `nP` spans mate 1 + spacer + mate 2, aborting `if (nP > P.seedPerReadNmax) exitWithError(...)`.
- **Within the Rust port (`src/align/seed.rs` L35–44, L189; `src/align/read_align.rs` L741–762):** `check_seed_per_read` runs per mate at the end of `find_seeds_at`, after which `read_align.rs` concatenates both vectors without rechecking their combined length.

Threshold runs (`evidence/logs/exp1.log`, `evidence/logs/b6_thresholds.txt`) establish that the pooled piece count equals `26` in both aligners:

| Configuration | STAR 2.7.11b | Stock `rustar_ref` | `rustar` + `fix.diff` (`SB6`) |
|---|---|---|---|
| Pair, `--seedPerReadNmax` `20, 21, 22, 25` | Exit `103` (fatal) | Exit `0`, pair mapped | Exit `1`, same fatal message |
| Pair, `--seedPerReadNmax` `26, 27, 28, 29, 30, 40, 60, 1000` | Exit `0` | Matches STAR | Matches STAR |
| Mate 1 alone or mate 2 alone, `--seedPerReadNmax 20` | Exit `0` | Matches STAR | — |

Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) calls `check_seed_per_read` on the concatenated paired seed list (exiting with status `1` vs STAR's `103`, a minor cosmetic difference). Compiled standalone on `32fbbc1` (build `SB6`) and run across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) resolves `c172788` without altering any other cell.

## Workspace Layout & Reproduction

Run `./run.sh` to build indices and execute both tools into `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| File / Folder | Description |
|---|---|
| `genome.fa`, `annotation.gtf`, `reads_1.fq`, `reads_2.fq` | Reference genome, annotation, and mate FASTQs decoded from `case.bin` |
| `run.sh`, `fix.diff` | Reproduction wrapper and standalone `32fbbc1` Rust patch |
| `observed/`, `evidence/`, `meta.json` | Stock `run.log`, patched logs, threshold tables, and structured metadata |

| STAR Build | rustar Build | Outcome (`c172788`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (stock) | `rustar_ref` (stock) | Exit differs: STAR fatal exit `103`, `rustar_ref` exit `0` |
| `STAR_ref` | `rustar_ALLRS` (43 patches, `../patches/ALL-rustar.diff`) | Equivalent (both exit with fatal error) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Equivalent (both exit with fatal error) |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Equivalent (both exit with fatal error) |

Harness comparisons skip outputs when both binaries fail, plus timings, `@PG`/`@CO`, `-nan%`, and mate order. Stock `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=103
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
0a1,2
> r0	99	chr2	2637	255	20M635N52M319N28M	=	3658	1090	CAGGACCAATTTCTAACGTGAGGGAGATTCCCGCAGGGGTTAACAAGGCGTACCATGGAGCTGTGCCGCAAGCATTGTTATGGTATCGTCTCCCTCGTCG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
> r0	147	chr2	3658	255	31S69M	=	2637	-1090	GGGTTAACAAGGCGTACCATGGAGCTGTGCCGCAAGCATTGTTATGGTATCGTCTCCCTCGTCGAACATCGTACTCGCGACTCGAGCTAATCGTTACAAA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
grep: out/star/SJ.out.tab: No such file or directory
0a1,2
> chr2	2657	3291	0	0	1	1	0	20
> chr2	3344	3662	1	1	0	1	0	28
```
