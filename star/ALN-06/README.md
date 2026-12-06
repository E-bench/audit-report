# ALN-06 — Unguarded Zero-Base Division Prints `-nan%` for `Log.final.out` Mismatch Rate in STAR

Whenever an alignment run produces zero uniquely mapped reads (`0` mapped bases), STAR 2.7.11b divides `0` by `0` and writes `-nan%` on the `Mismatch rate per base, %` line of `Log.final.out`, whereas `rustar-aligner` (`32fbbc1`) guards the zero denominator and writes `0.00%`. Within the 119-witness formal baseline, this formatting discrepancy matches **`Y10-2`**.

## Attribution and Witness Context

- **Defect attribution:** Unguarded `0/0` floating-point division in STAR 2.7.11b (`source/Stats.cpp`); `rustar-aligner` guards the divisor intentionally (a documented formatting divergence).
- **Baseline correspondence:** Matches **`Y10-2`** in the 119-witness formal baseline.
- **Co-occurring bug in this witness:** Input witness `c004054` (default parameters, single-end) also triggers [`ALN-04`](../ALN-04/), which causes STAR to drop the read (`unmapped: other`) while `rustar_ref` classifies it under `% of reads mapped to too many loci: 100.00%` against `0.00%` in STAR. No separate patch file is bundled in this directory; applying [`ALN-04`](../ALN-04/)'s patch resolves the witness's alignment-category difference, leaving only the ignored `-nan%` line (see [`../dedup/`](../dedup/)).

## Running the Witness and Build Matrix

Invoke `run.sh` from this directory:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution completes in seconds and populates `out/star/` and `out/rustar/`. Unmodified `observed/run.log` shows clean zero exits and empty SAM / `SJ.out.tab` output (while `Log.final.out` carries both the [`ALN-04`](../ALN-04/) category shift and `-nan%` versus `0.00%`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Across reference and patched builds (build conventions, `evidence/out/` naming such as `evidence/out/sig_p1.txt` or `evidence/out/exp_e_gt1_*`, and build labels `rustar_ref`, `p1`, `v_*`, `STAR_fix`, `STAR_asan` alongside standard comparison exclusions are explained in [`../METHODS.md`](../METHODS.md)):

| STAR | rustar | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Log.final.out`: `% of reads mapped to too many loci` `0.00%` (STAR) against `100.00%` (`rustar`), plus `-nan%` against `0.00%` |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Identical, apart from the `-nan%` line of `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, apart from `-nan%` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, apart from `-nan%` (`Y10-2`) |

## Source Inspection and Campaign Evidence

Inside STAR 2.7.11b (`source/Stats.cpp` L87 / L124), per-base mismatch rate is computed directly as `double(mappedMismatchesN)/double(mappedBases)*100` (`mappedMM/mappedBases*100`) with no zero check on `mappedBases`. By contrast, `rustar-aligner` (`src/stats.rs` L397–411) checks whether the divisor is zero and returns `0.0` (`0.00%`).

Two fuzzing analyses encountered `ALN-06` across analyzed reproducers (`../results/analysed_reproducers.tsv`):
1. **Default-parameter alignment campaign:** Four cells in the `LOG: mismatch rate,unmapped categories` groups—`c000257`, `c004009`, `c004038`, and `c004054`—pair `ALN-06` (mismatch rate) with [`ALN-04`](../ALN-04/) (unmapped category). Once all three alignment patches from that campaign are applied, `-nan%` versus `0.00%` remains the sole raw difference in 34 of 46 cells lacking a uniquely mapped read (`evidence/cluster_logs/run_clean_ALL.txt`, ignored by the harness comparator).
2. **FASTQ surface campaign:** On `c387665` (a single read of 30 non-ACGT characters), `ALN-06` is the sole primary difference, and on `c387664` it acts as a secondary contributor. Hand-crafted variant `fq19` (a single 60-`N` read) isolates the exact `-nan%` versus `0.00%` line with no other divergence.

For production sequencing runs, `ALN-06` has negligible impact, surfacing only on tiny synthetic tests, empty inputs, or wrong-species FASTQ files where zero reads map uniquely. Remediation options follow `Y10-2` (either guard `mappedBases == 0` in STAR or format `0/0` as `-nan%` in `rustar` compatibility mode).

## Directory Contents

| File | Description |
|---|---|
| `annotation.gtf`, `genome.fa`, `reads_1.fq` | Annotation, reference FASTA, and single-end input decoded from `case.bin` (`c004054`) |
| `run.sh`, `observed/` | Reproduction script and captured logs (`run.log` and patched-build comparisons) |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, supporting campaign logs, and structured witness metadata |
