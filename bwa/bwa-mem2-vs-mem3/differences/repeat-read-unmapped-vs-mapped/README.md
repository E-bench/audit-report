# Single-End Tandem-Repeat Read: Unmapped in `bwa-mem2` vs Mapped in `bwa-mem3`

When a single-end query lies strictly inside a multi-copy tandem repeat, `bwa-mem2` v2.2.1 outputs an unmapped SAM record (`FLAG=4`), whereas `bwa-mem3` v0.18.0 running `--compat=bwa-mem2` emits a primary alignment at `MAPQ=0`. Because `--compat=bwa-mem2` promises byte-identical SAM records to `bwa-mem2` v2.2.1 under matched `-t` and `-K`, `bwa-mem3` breaks its compatibility contract on this input class.

## Minimal Witness

Staged files [`ref.fa`](ref.fa) and [`reads.fq`](reads.fq) construct a minimal synthetic case:

```text
ref.fa   = (ACGT) x 300                                      1,200 bp contig (chr1)
reads.fq = ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC   50 bp exact match (q0)
```

Running both binaries with `-t 1 -K 100000000` against an index built by `bwa-mem2` v2.2.1 produces [`mem2.sam`](mem2.sam) and [`mem3.sam`](mem3.sam):

```text
mem2.sam: q0  4  *     0    0  *    *  0  0  ACGT...AC  IIII...II  AS:i:0   XS:i:0
mem3.sam: q0  0  chr1  421  0  50M  *  0  0  ACGT...AC  IIII...II  NM:i:0   MD:Z:50  AS:i:50  XS:i:50
```

Even though `q0` matches `chr1` without substitutions or gaps, `bwa-mem2` drops every candidate alignment and reports `AS:i:0`. Meanwhile `bwa-mem3` aligns `q0` at `chr1:421` with `AS:i:50`, `XS:i:50`, and `MAPQ=0`—matching upstream `bwa` 0.7.19 (`q0 0 chr1 421 0 50M`) rather than `bwa-mem2`.

## Controlled Trigger Thresholds

Sweeping 312 synthetic parameter combinations in [`../../trigger-matrix.csv`](../../trigger-matrix.csv) (`1–6 bp` repeat motifs, `10–300` copies, `30–150 bp` queries, interior vs boundary-spanning placement, single vs paired reads) pinpoints exact activation boundaries:

| Experimental Dimension | Observed Divergence Rate |
| --- | --- |
| Query strictly inside tandem array | 64 / 78 cases differ |
| Query crossing repeat edge into unique flanking bases | 0 / 78 cases differ |
| Single-end query | 64 / 107 cases differ |
| Paired-end insert fully inside tandem array | 0 / 107 cases differ |
| Copy count `10 / 20 / 50 / 100 / 300` (interior single-end) | `0/4`, `1/10`, `17/18`, `22/22`, `24/24` |

Divergence starts near 20–50 tandem copies and reaches 100% from 100 copies upward. Varying motif length (`1–6 bp`) or query length (`30–150 bp`) leaves that boundary unchanged. Across larger random campaigns, this mechanism accounted for 817 of 1,015 mismatches in `findings2` and 1,786 of 2,175 mismatches in `findings3` (with the remaining `-a` mismatches documented in [`../repeat-read-with-all-alignments/`](../repeat-read-with-all-alignments/)).

## Reproduction

Execute [`run.sh`](run.sh) with paths to both executables:

```sh
MEM2=/path/to/bwa-mem2 MEM3=/path/to/bwa-mem3 ./run.sh
```

Script execution rebuilds the `bwa-mem2` index on `ref.fa`, runs both aligners at `-t 1 -K 100000000`, strips SAM headers, compares [`mem2.sam`](mem2.sam) against [`mem3.sam`](mem3.sam), and prints `DIFFERENT`.
