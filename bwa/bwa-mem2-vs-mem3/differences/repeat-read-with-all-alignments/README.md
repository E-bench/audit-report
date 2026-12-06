# Secondary-Alignment Fan-Out (`-a`) on Tandem-Repeat Reads: 2 vs 35 SAM Records

Passing `-a` (emit all found alignments for single-end or unpaired reads) turns the repeat-interior mapping discrepancy from [`../repeat-read-unmapped-vs-mapped/`](../repeat-read-unmapped-vs-mapped/) into a large SAM line-count mismatch. Because `bwa-mem2` v2.2.1 classifies a repeat-contained read as unmapped, `-a` still yields a single unmapped line for that query; `bwa-mem3` v0.18.0 (`--compat=bwa-mem2`) maps the read and therefore outputs its primary hit plus every secondary repeat locus.

## Witness Inputs and SAM Output

Staged file [`reads.fq`](reads.fq) contains two `30 bp` single-end queries aligned against repeat-rich [`ref.fa`](ref.fa):

- First, `q0` (`ANTTAACAACGNNNNNNNNNNNNNCNNNNN`) carries 18 `N` bases and stays unmapped (`FLAG=4`) in both programs.
- Second, `q1` (`AGAAGAAGAAGAAGAAGAAGAAGAAGAAGA`) consists of ten consecutive `AGA` trinucleotide repeats lying strictly inside a tandem array on `chr2`.

Comparing [`mem2.sam`](mem2.sam) against [`mem3.sam`](mem3.sam) shows 2 total lines versus 35:

```text
mem2.sam (2 lines total):
  q0  4    *     0     0  *    *  0  0  ANTTAACAACGNNNNNNNNNNNNNCNNNNN  ...  AS:i:0  XS:i:0
  q1  4    *     0     0  *    *  0  0  AGAAGAAGAAGAAGAAGAAGAAGAAGAAGA  ...  AS:i:0  XS:i:0

mem3.sam (35 lines total):
  q0  4    *     0     0  *    *  0  0  ANTTAACAACGNNNNNNNNNNNNNCNNNNN  ...  AS:i:0  XS:i:0
  q1  0    chr2  1925  0  30M  *  0  0  AGAAGAAGAAGAAGAAGAAGAAGAAGAAGA  ...  NM:i:0  MD:Z:30  AS:i:30  XS:i:30
  q1  256  chr2  1922  0  30M  *  0  0  *                               *    NM:i:0  MD:Z:30  AS:i:30
  ... (32 additional FLAG=256 secondary records spanning chr2:1877..1976)
```

Without `-a`, `q1` registers as a 1-vs-1 `unmapped-vs-mapped` difference. Enabling `-a` adds 33 secondary records (`FLAG=256`), accounting for all 198 `record-count` cases in `findings2` and all 389 `record-count` cases in `findings3`.

## Running the Reproducer

Invoke [`run.sh`](run.sh) with both binaries specified:

```sh
MEM2=/path/to/bwa-mem2 MEM3=/path/to/bwa-mem3 ./run.sh
```

Indexing runs via `bwa-mem2`, after which both aligners execute `mem -a -t 1 -K 100000000 ref.fa reads.fq` and report `mem2: 2 records, mem3: 35 records`.
