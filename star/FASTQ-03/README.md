# FASTQ-03 — Missing Sequence/Quality Length Check in `rustar` Causes Worker Panic (`fastq.rs:472`), Late SAM-Writer Error, or Silent Acceptance

Unlike STAR 2.7.11b, `rustar-aligner` (`32fbbc1`) never verifies that a FASTQ record's sequence and quality lines have equal length when reading input. Depending on whether quality is shorter or longer than sequence — and whether the read maps — `rustar` panics inside a worker thread at `src/io/fastq.rs:472`, fails partway through writing `Aligned.out.sam`, or silently accepts an invalid unmapped record (`exit=0`). Newly identified outside the 119-witness formal baseline (absent from `DATAPOINTS.md` and `rustar`'s `DIVERGENCE.md`), this is a `rustar` bug.

## Three Failure Modes in Code

STAR checks lengths immediately in `source/readLoad.cpp` L63-70 (`if ((uint) readInStream.gcount() != LreadOriginal+1)`) and aborts with exit code `104` (`quality string length is not equal to sequence length`).

In `rustar`, `noodles-fastq` `0.23.0` (`src/io/reader/record.rs` L12-29, `read_record`) reads four lines with zero length comparison, and `next_in_current_file` (`src/io/fastq.rs` L199-243) copies both byte vectors unchecked. Every single-end read then passes through `clip_read` (`src/io/fastq.rs` L460-473, called from `src/lib.rs` L1986):

```rust
end = seq.len() - clip3p;
(seq[start..end].to_vec(), qual[start..end].to_vec()) // line 472
```

- When quality is shorter (`qual.len() < seq.len()`), slicing `qual[start..end]` with `seq.len()` panics at line 472 inside the worker task (`Error: alignment error: alignment task panicked`), killing truncated downloads or mid-record disk-full cuts without naming the offending read.
- For mapped reads with surplus quality bytes (`qual.len() > seq.len()`), `clip_read` passes the record through without panicking, and `noodles-sam` `0.90.0` (`src/io/writer/record/quality_scores.rs` L17-40) rejects the length mismatch only when serializing the mapped alignment, halting after writing a partial SAM line.
- Meanwhile, if an overlong-quality read stays unmapped, `noodles-sam` never writes it; `rustar` counts the read and exits `0` silently.

## Affected Cells and Patch Validation

Two primary cells (`c387674` and `c387676`) and two secondary cells (`c387684`, decoded here from `case.bin`, and `c387685`) appear in `../results/analysed_reproducers.tsv` (conventions in [`../METHODS.md`](../METHODS.md); logs in `evidence/out/`):

- On `c387674` (`@\nT\n+` = `40 0a 54 0a 2b`), STAR exits `104` while `rustar` panics at `src/io/fastq.rs:472:36: range end index 1 out of range for slice of length 0`.
- Across `c387676` (`@\nA\n+\nIII`), STAR exits `104` whereas `rustar` exits `0` (read counted, unmapped).
- Inside `c387685`, `rustar` panics with `range end index 122 out of range for slice of length 121`.
- During `c387684` (60 bases, 61 qualities, no final newline), `rustar` exits `1` in the SAM writer (`sequence-quality scores length mismatch: expected 60, got 61`), whereas unpatched STAR exits `0` and maps the read because [FASTQ-02](../FASTQ-02/) overwrites the 61st quality byte.

Controlled hand variations (`evidence/out/exp_e_fq1_STARref_rustarref.txt`, `evidence/out/exp_e_fq3_*`) confirm all three branches. Inputs `fq18` (59 qualities), `fq35` (second record with 5 qualities), and `fq15d` (EOF immediately after `+`) panic at `:472` in `rustar` while STAR errors cleanly. Input `fq18b` (61 qualities) triggers the `noodles-sam` writer error after leaving an incomplete SAM record on disk.

Applying [`fix.diff`](fix.diff) (`patch -p1` on unmodified `rustar` `32fbbc1`, build `v_val`) compares sequence and quality lengths inside `next_in_current_file` and returns an input error naming the read. During campaign experiments, a companion stacked patch (`fix_after_FASTQ-01.diff`) layered that same check onto [FASTQ-01](../FASTQ-01/) and also rejected empty sequences to match STAR. Under `v_val`, `c387674` and `c387676` stop with clean input errors in both tools, while `c387684` and `c387685` replace their late writer error and panic with that upfront input error. Because `raw.fq` (`c387684`) also hits [FASTQ-02](../FASTQ-02/) in unpatched STAR, building [`fix.diff`](fix.diff) standalone across all 107 witnesses does not clear `c387684`'s harness diff alone, though it clears [FASTQ-02](../FASTQ-02/) (`c387676`); conversely, the STAR patches of [FASTQ-02](../FASTQ-02/) and [FASTQ-09](../FASTQ-09/) clear this witness (see [`../dedup/`](../dedup/)).

## Reproducing Locally

Run `./run.sh` with both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs are written to `out/star/` and `out/rustar/` within seconds.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_fix2` | `rustar_ALL2` | same (both exit with an error) |

Builds: `_ref` unmodified; `rustar_ALLRS` with the first 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 `rustar` patches; `STAR_fix2` with all 13 STAR patches. Excluded from diffing: logs/timings, `@PG`/`@CO`, `Log.final.out`'s `-nan%` line, mate order, and outputs when both programs fail.

Captured `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=1
--- Aligned.out.sam (STAR < > rustar)
1c1
< 0	0	chr1	11008	255	60M	*	0	0	TTGGCCGTGTGTCGCTCAAGCGTTAGTAAGGCAGCAGGAACTAGGAACTAATGCACATTC	IIIIIIIIIIIIIIIIIIIITAACAAGCGGTTGACGTCTTTACATAGAGGGTCAAGTAGG	NH:i:1	HI:i:1	AS:i:59	nM:i:0
---
> 0	0	chr1	11008	255	60M	*	0	0	TTGGCCGTGTGTCGCTCAAGCGTTAGTAAGGCAGCAGGAACTAGGAACTAATGCACATTC	
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

## Directory Contents

| Item | Description |
|---|---|
| `annotation.gtf` | Gene annotation |
| `genome.fa` | Reference FASTA |
| `raw.fq` | Fuzzed FASTQ input (`c387684`) |
| `run.sh` | Builds both indexes, runs read mapping, and prints exit codes plus SAM/SJ diffs |
| `observed/` | Unpatched `run.log` and small output files, plus `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Upfront sequence/quality length check for `rustar` `32fbbc1` (`patch -p1`) |
| `case.bin` | Fuzz test case decoded into the inputs above |
| `evidence/` | Experiment logs (`evidence/out/`) |
| `meta.json` | Machine-readable witness summary |
