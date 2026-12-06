# ALN-37 — `--outSAMtlen 2` Ignored by STAR's Text SAM Writer on Protruding Pairs

When `--outSAMtlen 2` is combined with text SAM output, STAR 2.7.11b silently ignores the flag and emits mode-1 template lengths, whereas `rustar-aligner` (`32fbbc1`) computes the documented mode-2 span. In the 119-witness formal baseline, this discrepancy corresponds to **F6** part (a); round one addressed only part (b) ([ALN-36](../ALN-36/), sign handling on equal start coordinates). Fault rests with STAR's internal inconsistency between its SAM and BAM writers rather than a logic error in the Rust port.

## Reproduction & Workspace Layout

Running the witness script builds fresh genome indices for both binaries and compares their alignments within seconds:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs land under `out/star/` and `out/rustar/`.

| Path | Description |
|---|---|
| `genome.fa`, `annotation.gtf` | Reference sequence and gene model |
| `reads_1.fq`, `reads_2.fq` | Paired-end input mates |
| `case.bin` | Raw fuzzing seed decoded into the inputs above |
| `run.sh` | Indexing and alignment driver printing exit statuses and diffs |
| `fix.diff` | Compatibility patch (`patch -p1` on `rustar 32fbbc1` after `../patches/ALL-rustar.diff`) |
| `observed/` | Baseline capture (`run.log`) and patched comparison logs (`run_<STAR build>_<rustar build>.log`) |
| `evidence/`, `meta.json` | Experimental logs/tables and structured witness metadata |

## Observed Behavior Across Builds

Unmodified `rustar-aligner` already diverges on this input (`c142020`) due to earlier defects—chiefly `Y4-1`—so the TLEN mismatch becomes cleanly isolated only after applying the initial 43-patch bundle (`../patches/ALL-rustar.diff`, build `rustar_ALLRS`). Across the 107-witness deduplication suite ([`../dedup/`](../dedup/)), building [`fix.diff`](fix.diff) atop `32fbbc1 + ALL-rustar.diff` eliminates the remaining difference for this witness without disturbing any other case.

| STAR Binary | rustar Binary | Outcome |
|---|---|---|
| `STAR_ref` (unmodified) | `rustar_ref` (unmodified) | `Aligned.out.sam` differs: 2 STAR-only lines, 2 rustar-only lines |
| `STAR_ref` | `rustar_ALLRS` (first 43 patches) | `Aligned.out.sam` differs: 2 STAR-only lines, 2 rustar-only lines |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical aside from mate-record ordering (`Y10-5`) |
| `STAR_fix2` (all 13 STAR patches) | `rustar_ALL2` | Identical aside from mate-record ordering (`Y10-5`) |

 Harness comparisons ignore runtime logs, `@PG`/`@CO` headers, `Log.final.out` `-nan%` formatting, mate-record ordering, and runs where both executables fail. Full build definitions and methodology appear in [`../METHODS.md`](../METHODS.md).

Captured diff from `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1,2c1,2
< r0	161	chr1	1851	255	100M	=	1911	65	CAAGTAAACGACTAACTACACACGGGCGGCTGGGTAGAGTCGCGGCCTAACCCTCAGATGAAAAAGAACTGAAGCCTAGCTTGTGAGCTACTTGCAAGTA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	81	chr1	1911	255	5M	=	1851	-65	AAAAA	IIIII	NH:i:1	HI:i:1	AS:i:103	nM:i:0
---
> r0	83	chr1	1911	255	5M	=	1851	-100	AAAAA	*****	NH:i:1	HI:i:1	AS:i:103	nM:i:0
> r0	163	chr1	1851	255	100M	=	1911	100	CAAGTAAACGACTAACTACACACGGGCGGCTGGGTAGAGTCGCGGCCTAACCCTCAGATGAAAAAGAACTGAAGCCTAGCTTGTGAGCTACTTGCAAGTA	********************************************************************************
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

## Root-Cause Code Audit & Verification

To expose a numerical gap between TLEN modes 1 and 2, paired mates must protrude past each other—a geometry produced here through `--peOverlapNbasesMin` (omitting that parameter makes the outputs agree). Two analyzed reproducers from `../results/analysed_reproducers.tsv` (`cells.txt`: `c142129` and `c142020`) exhibit the split:

| Reproducer Cell | Mate Coordinates | STAR TLEN | rustar TLEN |
|---|---|---|---|
| `c142129` | Forward `chr2:432-432`, reverse `chr2:422-436` | `+5 / -5` | `-15 / +15` |
| `c142020` | Forward `chr1:1851-1950`, reverse `chr1:1911-1915` | `+65 / -65` | `+100 / -100` |

Mode 1 measures from the forward mate's start to the reverse mate's end, assigning `+` to whichever mate comes first in transcript order. Conversely, mode 2 spans from the leftmost to the rightmost mapped genomic base and assigns `+` to the mate owning the leftmost coordinate.

Inspecting both codebases pinpoints why text SAM diverges while BAM does not:
- Within `source/ReadAlign_outputTranscriptSAM.cpp` (L222–224), the C++ SAM writer unconditionally prints `exons[last].end - exons[0].start` with `+` on the transcript-initial mate; `P.outSAMtlen` is never referenced in that file.
- Meanwhile, `source/ReadAlign_alignBAM.cpp` (L85–88, L566–575) properly implements mode 2 for BAM output.
- Inside `src/io/sam.rs` (L1520–1539, `paired_tlen`), `rustar-aligner` (`32fbbc1 + ALL-rustar.diff`) applies mode-2 calculation uniformly across SAM and BAM.

Dropping `--outSAMtlen 2` eliminates the discrepancy immediately once `Y10-5` mate order is normalized (`evidence/logs/exp.txt`, section ALN-37). Applying [`fix.diff`](fix.diff) (test build `f6a`, gating mode 2 behind BAM output only) brings both `c142129` and `c142020` into exact agreement with upstream SAM output after `Y10-5` normalization and changes zero other analyzed cases (`evidence/logs/all_f6a_normq.txt`). BAM emission itself was not exercised because the patch leaves BAM paths untouched. Under `cargo test`, `io::sam::tests::test_out_sam_tlen_mode2_contained_pair` fails with [`fix.diff`](fix.diff) applied because that unit test explicitly pins mode-2 TLEN under default SAM output (`evidence/logs/unit_tests.txt`).

Because [`fix.diff`](fix.diff) intentionally imitates an upstream bug solely for byte-level SAM parity, maintainers can either ship that compatibility shim or retain the documented mode-2 calculation and record the divergence.
