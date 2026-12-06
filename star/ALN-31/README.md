# ALN-31 — Signed 32-Bit Overflow Wraps SAM HI Tags Starting at 2^31

Whenever `outSAMattrIHstart` plus an alignment's hit offset reaches `2^31` (`2147483648`), `rustar-aligner` (`32fbbc1`) overflows 32-bit signed arithmetic and emits negative `HI` tags (`HI:i:-2147483648`), whereas STAR 2.7.11b sums in unsigned 64-bit arithmetic (`HI:i:2147483648`). Within the 119-witness formal baseline, this matches known defect `Y15-9` and adds the boundary value `2147483647`, where the first alignment stays positive and the second wraps.

Fault lies in `rustar`, though real-world relevance is zero since `--outSAMattrIHstart` is set to `0` or `1` in standard workflows. Built standalone on `32fbbc1` and verified across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes the overflow on this witness.

## Arithmetic Overflow Trace

Two reproducer cells (`cells.txt`, from `../results/analysed_reproducers.tsv`) exercise extreme `--outSAMattrIHstart` values:
- `c142563` (`--outSAMattrIHstart 2147483648`, `NH:i:1`): STAR writes `HI:i:2147483648` while `rustar` writes `HI:i:-2147483648`.
- `c338129` (`--outSAMattrIHstart 2147483647`, `NH:i:2`): both aligners write `HI:i:2147483647` on the first alignment, while the second carries `HI:i:2147483648` in STAR vs `HI:i:-2147483648` in `rustar`.

In STAR, `source/Parameters.h` L158 declares `uint outSAMattrIHstart` (64-bit unsigned), and `source/ReadAlign_outputTranscriptSAM.cpp` L284 formats `"\tHI:i:"<<iTrOut+P.outSAMattrIHstart` as an unsigned 64-bit sum. Conversely, `src/io/sam.rs` L1616 and L2008 in `rustar` (along with L863 and L648) compute `Value::from(hit_index as i32 - 1 + ih_start as i32)`, casting the `u32` option into `i32` and wrapping on overflow.

## Boundary Sweeps & 64-Bit Patch

Sweeping `--outSAMattrIHstart` on `c338129` against `rustar_ref` (`evidence/variants.log`, section ALN-31) pinpoints the wrap boundaries. Values `0` and `2147483646` show no discrepancy; `2147483647` wraps the second `HI`; `2147483648` wraps both; and `4294967295` (`u32::MAX`) yields `-1` and `0` in `rustar` compared with `4294967295` and `4294967296` in STAR.

Computing the sum in 64 bits and serializing an unsigned 32-bit integer above `i32::MAX` forms [`fix.diff`](fix.diff) (another option is rejecting `--outSAMattrIHstart` above `2^31 - 1 - 10000`). Tested in build `y159`, `c142563` matches STAR completely and `c338129` matches apart from `-nan%` (`Y10-2`). One representation limit remains: sums above `2^32 - 1` (such as the second alignment at start `4294967295`) wrap to `0` in `rustar` while STAR prints `4294967296`, because the SAM tag value type lacks a 64-bit integer variant.

## Witness Run & Build Table

Execute [`run.sh`](run.sh) with paths to both programs:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are populated.

| STAR Build | rustar Build | Comparison |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: 1 record per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALLRS` | Identical except for the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` | Identical except for the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | Identical except for the `-nan%` line in `Log.final.out` (`Y10-2`) |

Unmodified builds carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Excluded comparison items—timings, `@PG`/`@CO`, mate record order, `Log.final.out` `-nan%`, and dual-failure outputs—follow [`../METHODS.md`](../METHODS.md).

Captured diff in `observed/run.log` (witness `c338129`):

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
2c2
< r0	256	chr1	1397	3	6M709N6M	*	0	0	CAATCGAACCTT	IIIIIIIIIIII	NH:i:2	HI:i:2147483648	AS:i:10	nM:i:0
---
> r0	256	chr1	1397	3	6M709N6M	*	0	0	CAATCGAACCTT	IIIIIIIIIIII	NH:i:2	HI:i:-2147483648	AS:i:10	nM:i:0
--- SJ.out.tab (STAR < > rustar)
```

| File | Role |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF annotation and genome FASTA |
| `reads_1.fq` | Single-end FASTQ reads (mate 1) |
| `run.sh` | Builds indices, runs alignment, and prints exit codes plus diffs |
| `observed/` | Baseline `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | 64-bit `HI` tag patch (`patch -p1` on `rustar` `32fbbc1`) |
| `case.bin`, `meta.json` | Raw fuzz input and structured metadata for `c338129` |
| `evidence/` | Boundary-sweep log (`evidence/variants.log`) |
