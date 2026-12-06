# FASTQ-06 — SAM `SEQ` Column Preserves Raw Input Bytes in STAR Yet Normalizes Non-ACGT Characters to `N` in `rustar`

Inside `Aligned.out.sam`, STAR 2.7.11b prints the original input read characters (`Read0`), whereas `rustar-aligner` (`32fbbc1`) retains only its internal `0..4` numeric base representation and outputs uppercase `A/C/G/T/N` (reverse-complemented on the minus strand). Within the 119-witness formal baseline, this is a known, documented `rustar` divergence matching **`Y5-4`**. No patch was written (see `Y5-4` for design trade-offs on lowercase bases, `.` placeholders, and IUPAC ambiguity codes).

## Source Paths and `SEQ` Differences

- **STAR:** `source/SequenceFuns.cpp` L16-54 encodes bases for alignment while `source/ReadAlign_outputTranscriptSAM.cpp` L196-206 and L232 emit `Read0` into the SAM `SEQ` field.
- **`rustar`:** `src/io/fastq.rs` L412-420 (`encode_base`) maps every byte outside `A/C/G/T/a/c/g/t` to `4` (`N`), and `src/io/sam.rs` L1589-1606 reconstructs `SEQ` strictly from those `0..4` codes.

Three primary cells (`c387669`, `c387670`, and `c387672` decoded here from `case.bin`) and seven secondary cells (`c387660 c387661 c387662 c387663 c387666 c387667 c387673`) in `../results/analysed_reproducers.tsv` (conventions in [`../METHODS.md`](../METHODS.md); logs in `evidence/out/`) illustrate how non-ACGTN sequence bytes render in `SEQ`:

- `c387669` (byte `0x44`, IUPAC `D`): STAR writes `...GTCGDTCAAG...`, `rustar` writes `...GTCGNTCAAG...`.
- `c387670` (spaces and `I`): STAR writes ` AND II`, `rustar` writes `NANNNNN`.
- `c387672` (bytes `7d 24 .. 7f ff`, `}$TT\x7f\xff`): STAR writes raw bytes (reverse-complemented via its lookup table), whereas `rustar` writes `N`s.

Controlled variations highlight an edge case where STAR's raw output breaks SAM syntax:

- Passing IUPAC `D` at position 15 (`fq23`) produces identical mapping coordinates and CIGAR in both tools, differing solely as `D` vs `N` in `SEQ`.
- On `fq21` (`NUL` byte mid-read), STAR truncates `SEQ` at the `NUL` (writing just 30 characters for a `60M` alignment because `Read0` is formatted as a C string, yielding malformed SAM), whereas `rustar` outputs a valid 60-character `SEQ` with `N`.
- Once co-occurring issues are removed from `c387660-663`, `c387666`, `c387667`, and `c387673` (`evidence/out/exp_e_fq2_cell_variants.txt`), only `SEQ`/`QUAL` text differences remain.

## Running the Reproducer

Launch `./run.sh` with paths to both aligners:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, outputs land under `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Aligned.out.sam`: only STAR 1, only rustar 1 |
| `STAR_ref` | `rustar_ALLRS` | differs: `Aligned.out.sam`: only STAR 1, only rustar 1 |
| `STAR_ref` | `rustar_ALL2` | differs: `Aligned.out.sam`: only STAR 1, only rustar 1 |
| `STAR_fix2` | `rustar_ALL2` | differs: `Aligned.out.sam`: only STAR 1, only rustar 1 |

Builds: `_ref` unmodified; `rustar_ALLRS` with the first 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 `rustar` patches; `STAR_fix2` with all 13 STAR patches. Comparisons ignore logs/timings, `@PG`/`@CO`, `Log.final.out`'s `-nan%` line, mate order, and runs where both programs fail.

Captured `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
grep: out/star/Aligned.out.sam: binary file matches
0a1
> 1	16	chr1	7251	255	60M	*	0	0	AGATTAGCGTATAACCGATAAACTGATATACAGNNAANNTGTCTCGCTAGTCATGCCGTG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII	NH:i:1	HI:i:1	AS:i:55	nM:i:0
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

## Included Artifacts

| File | Description |
|---|---|
| `annotation.gtf` | Gene annotation |
| `genome.fa` | Reference FASTA |
| `raw.fq` | Fuzzed FASTQ input (`c387672`) |
| `run.sh` | Builds both indexes, aligns `raw.fq`, and compares SAM/SJ outputs |
| `observed/` | Stock `run.log` and small outputs, plus `run_<STAR build>_<rustar build>.log` logs |
| `case.bin` | Fuzz test case decoded into the inputs above |
| `evidence/` | Hand-variation and cell-variant logs (`evidence/out/`) |
| `meta.json` | Structured witness metadata (no patch file written) |
