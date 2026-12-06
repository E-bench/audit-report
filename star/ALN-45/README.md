# ALN-45 — Half-Mapped Paired Reads Routed to `N_unmapped` Under `--quantMode GeneCounts`

Under `--quantMode GeneCounts`, STAR 2.7.11b quantifies paired-end reads carrying only a single mapped mate against gene annotations, whereas `rustar-aligner` (`32fbbc1`) increments `N_unmapped` in `ReadsPerGene.out.tab`. Known as **Y7-2** in the 119-witness formal baseline, this discrepancy is a `rustar-aligner` bug. On adapter- or quality-trimmed paired-end datasets lacking a minimum read-length filter, mates of sharply unequal length can pass default filters as single-mate hits (`R1`), causing the Rust port to shift counts out of genes or `N_noFeature` into `N_unmapped`.

## Witness `c208472` & Source Mechanism

Seven `quantMode` cells appear in `../results/analysed_reproducers.tsv`, but six (`c192396`, `c365729`, `c381794`, `c209303`, `c382642`, `c382669`) diverge solely because their underlying alignments differ ([ALN-01](../ALN-01/)) even without `--quantMode`. Only paired-end cell `c208472` (world `w4`: 1 bp unmapped mate 1 paired with a `100M` mate 2 at `chr1:52`, flag `153`) isolates the quantification logic. Companion defect [ALN-09](../ALN-09/) also adds an unmapped-mate SAM line (`r0 101 * ... uT:A:4`) in `rustar_ref`.

- **Upstream C++ (`source/ReadAlign_outputAlignments.cpp` L20–44):** every alignment surviving `mappedFilter` (`unmapType<0`) enters `alignedAnnotation()` and `geneCountsAddAlign()` (L298–308) before `writeSAM` stamps half-mapped pairs with `unmapType=4` (L209–214).
- **Rust port (`src/lib.rs` L3814–3820, `src/quant/mod.rs` L479–489):** calls `q.count_pe_read(&both_mapped, results.is_empty(), has_half_mapped)`, which immediately exits through `if unmapped || (both_mapped.is_empty() && half_mapped) { n_unmapped += 1; return; }`.

Consequently, STAR records `N_unmapped 0 0 0` and `N_noFeature 1 1 1` on `c208472`, while `rustar_ref` writes `N_unmapped 1 1 1` and `N_noFeature 0 0 0`.

## Patch Verification (`fix.diff`)

Dropping `--quantMode` leaves only the [ALN-09](../ALN-09/) SAM line (`evidence/logs/exp1.log`). Patch [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) delegates half-mapped pairs to `count_se_read` on the mapped mate using combined-read strand orientation—flipping the strand whenever mate 2 is the mapped partner, matching STAR's `Str` convention (untested in `c208472` because `chr1:52` overlaps no annotated gene).

Compiled standalone on `32fbbc1` across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) does not clear `c208472` completely because [ALN-09](../ALN-09/) still alters `Aligned.out.sam`. In ablation build `SB14` (`evidence/results.tsv`), `ReadsPerGene.out.tab` matches STAR identically while zero other cells change.

## Workspace Inventory & Observed Output

Invoke `./run.sh` to build both indices and write outputs under `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| File / Directory | Purpose |
|---|---|
| `genome.fa`, `annotation.gtf`, `reads_1.fq`, `reads_2.fq` | Reference sequence, GTF gene model, and paired FASTQs from `case.bin` |
| `run.sh`, `fix.diff` | Execution script and standalone `32fbbc1` Rust fix |
| `observed/`, `evidence/`, `meta.json` | Baseline `run.log`, patched build logs, experiment tables, and JSON metadata |

| STAR Binary | rustar Binary | Result (`c208472`, methods in [`../METHODS.md`](../METHODS.md)) |
|---|---|---|
| `STAR_ref` (stock) | `rustar_ref` (stock) | `Aligned.out.sam`: 0 STAR-only, 1 rustar-only; `ReadsPerGene.out.tab` differs |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, 43 patches) | Identical |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical |

Comparison rules skip timings, `@PG`/`@CO` headers, `-nan%`, mate record order, and mutual-error runs. From `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
0a1
> r0	101	*	0	0	*	chr1	52	0	A	I	NH:i:0	HI:i:0	AS:i:98	nM:i:0	uT:A:4
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
--- ReadsPerGene.out.tab (STAR < > rustar)
1c1
< N_unmapped	0	0	0
---
> N_unmapped	1	1	1
3c3
< N_noFeature	1	1	1
---
> N_noFeature	0	0	0
```
