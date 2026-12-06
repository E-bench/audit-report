# Standalone Patch Attribution Matrix

To isolate bug boundaries, every individual patch was compiled alone and replayed across all 107 witnesses ([`fix_matrix.tsv`](fix_matrix.tsv), one row per diff). Under the same output comparison rules used by the witness scripts, a patch *eliminates* a witness discrepancy when outputs diverge on the baseline binary and match after applying that single diff.

Baseline binary selection follows three cases:

- Visible `rustar` bugs apply directly to unmodified `rustar-aligner` `32fbbc1` and run against `STAR_ref`.
- Masked `rustar` bugs—exposed only after earlier alignment fixes—apply atop `rustar` `32fbbc1` plus [`../patches/ALL-rustar.diff`](../patches/ALL-rustar.diff) (`rustar_ALLRS`) and run against `STAR_ref`.
- STAR patches apply to STAR `2.7.11b` and compare against either `rustar_ref` or `rustar_ALLRS` under the matching visibility rule.

## Matrix Outcomes

Zero standalone fixes introduce regressions on any witness. Out of 97 individual diffs, 76 completely resolve their own witness without assistance. Within the remaining 21 cases, partial discrepancies persist when tested solo. Usually, those inputs trigger a secondary root cause listed in the table below; once all patches are combined, every witness carrying a fix produces identical output.

| Patch File | Co-occurring Root Causes in Witness |
|---|---|
| [`ALN-08/fix.diff`](../ALN-08/fix.diff) | [ALN-09](../ALN-09/) |
| [`ALN-09/fix.diff`](../ALN-09/fix.diff) | [ALN-08](../ALN-08/) |
| [`ALN-12/fix.diff`](../ALN-12/fix.diff) | [ALN-09](../ALN-09/), [ALN-11](../ALN-11/), [ALN-13](../ALN-13/) |
| [`ALN-14/fix.diff`](../ALN-14/fix.diff) | — |
| [`ALN-14/fix_star.diff`](../ALN-14/fix_star.diff) | — |
| [`ALN-15/fix_star.diff`](../ALN-15/fix_star.diff) | [ALN-14](../ALN-14/) |
| [`ALN-17/fix.diff`](../ALN-17/fix.diff) | — |
| [`ALN-38/fix.diff`](../ALN-38/fix.diff) | [ALN-39](../ALN-39/), [ALN-40](../ALN-40/) |
| [`ALN-44/fix.diff`](../ALN-44/fix.diff) | [ALN-33](../ALN-33/) |
| [`ALN-45/fix.diff`](../ALN-45/fix.diff) | [ALN-09](../ALN-09/) |
| [`ALN-50/fix.diff`](../ALN-50/fix.diff) | [ALN-09](../ALN-09/) |
| [`SOLO-02/fix.diff`](../SOLO-02/fix.diff) | [ALN-01](../ALN-01/) |
| [`SOLO-03/fix.diff`](../SOLO-03/fix.diff) | [ALN-01](../ALN-01/) |
| [`SOLO-05/fix_star.diff`](../SOLO-05/fix_star.diff) | [ALN-01](../ALN-01/), [SOLO-06](../SOLO-06/) |
| [`SOLO-06/fix.diff`](../SOLO-06/fix.diff) | [ALN-01](../ALN-01/), [SOLO-04](../SOLO-04/) |
| [`SOLO-16/fix.diff`](../SOLO-16/fix.diff) | — |
| [`GTF-15/fix.diff`](../GTF-15/fix.diff) | [GTF-02](../GTF-02/), [GTF-05](../GTF-05/), [GTF-08](../GTF-08/), [GTF-10](../GTF-10/) |
| [`FASTQ-01/fix.diff`](../FASTQ-01/fix.diff) | — |
| [`FASTQ-02/fix_star.diff`](../FASTQ-02/fix_star.diff) | [FASTQ-03](../FASTQ-03/) |
| [`FASTQ-03/fix.diff`](../FASTQ-03/fix.diff) | [FASTQ-02](../FASTQ-02/) |
| [`FASTA-01/fix_star.diff`](../FASTA-01/fix_star.diff) | [FASTA-02](../FASTA-02/) |

Five entries marked `—` involve no separate co-occurring witness ID:
- In [ALN-14](../ALN-14/), each side's patch resolves half of the discrepancy (`rustar`'s diff leaves one `Log.final.out` statistic differing, whereas STAR's diff leaves the alignment mismatch).
- For [ALN-17](../ALN-17/), the attribution `rustar` patch matches STAR's uninitialized-slot behavior only on non-crashing runs.
- Because [SOLO-16](../SOLO-16/) surfaces only after [SOLO-09](../SOLO-09/) through [SOLO-15](../SOLO-15/) are applied, its `rustar_ALLRS` base binary still lacks those prerequisite STARsolo patches.
- Applying [`FASTQ-01/fix.diff`](../FASTQ-01/fix.diff) in isolation leaves the witness exit status unchanged until paired with the remaining input-validation patches.

Shared fixes that simultaneously resolve multiple witnesses define the merged bug groups in [`../README.md#distinct-bugs`](../README.md#distinct-bugs):

| Patch File(s) | Additional Witnesses Resolved | Mechanism for Overlap |
|---|---|---|
| [`GTF-01/fix.diff`](../GTF-01/fix.diff) ... [`GTF-16/fix.diff`](../GTF-16/fix.diff) | All 16 GTF witnesses | All 16 GTF witnesses share a unified rewrite porting STAR's GTF parser to `rustar` ([GTF-15](../GTF-15/) bundles a bounds-checked variant) |
| [`FASTA-02/fix.diff`](../FASTA-02/fix.diff), [`FASTA-03/fix.diff`](../FASTA-03/fix.diff), [`FASTA-04/fix.diff`](../FASTA-04/fix.diff) | [FASTA-01](../FASTA-01/) through [FASTA-04](../FASTA-04/) | One consolidated byte-level FASTA reader patch in `rustar` addresses all four cases |
| [`FASTQ-09/fix_star.diff`](../FASTQ-09/fix_star.diff), [`FASTQ-02/fix_star.diff`](../FASTQ-02/fix_star.diff), [`FASTQ-03/fix.diff`](../FASTQ-03/fix.diff) | [FASTQ-02](../FASTQ-02/), [FASTQ-03](../FASTQ-03/), [FASTQ-09](../FASTQ-09/) | Raw fuzzer FASTQ inputs combine missing trailing newlines, length mismatches, and blank lines simultaneously |
| [`ALN-13/fix.diff`](../ALN-13/fix.diff) | [ALN-12](../ALN-12/) | Witness [ALN-12](../ALN-12/) simultaneously triggers the score-0 transcript fallback of [ALN-13](../ALN-13/) |
| [`ALN-04/fix.diff`](../ALN-04/fix.diff) | [ALN-06](../ALN-06/) | STAR's `-nan%` mismatch rate ([ALN-06](../ALN-06/)) occurs whenever zero reads map uniquely, which in that witness stems from [ALN-04](../ALN-04/) |
| [`SOLO-16/fix.diff`](../SOLO-16/fix.diff) | [SOLO-09](../SOLO-09/), [SOLO-11](../SOLO-11/) | Rewriting multi-gene UMI accumulation for [SOLO-16](../SOLO-16/) replaces the exact loop governing [SOLO-09](../SOLO-09/) and [SOLO-11](../SOLO-11/) |
