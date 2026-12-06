# ALN-18 — `Chimeric.out.junction` CIGAR Columns Computed From Pre-Clip Read Lengths (With Unsigned Wraparound on Pairs) in STAR

When read clipping (`--clip3pNbases`, `--clip5pNbases`, or `--clip3pAdapterSeq`) is combined with chimeric detection (`--chimSegmentMin > 0`), STAR 2.7.11b computes leading, mate-gap, and trailing soft clips in columns 12 and 14 of `Chimeric.out.junction` from *pre-clipping* unsigned read lengths (`readLengthOriginal` / `readLengthPairOriginal`) while indexing post-clip read offsets—shifting 5'-clipped bases onto the 3' soft clip and underflowing 64-bit unsigned integers on pairs. By contrast, `rustar-aligner` (`32fbbc1` + `ALL-rustar.diff`) computes soft clips against actual clipped lengths. Within the 119-witness formal baseline, this discrepancy matches **`Y7-6`**.

## Attribution and Baseline Context

- **Defect attribution:** Compatibility divergence (`rustar-aligner` differs from STAR, whose own `Chimeric.out.junction` CIGAR arithmetic misplaces 5' clips onto the 3' end and wraps negative unsigned differences on pairs).
- **Baseline correspondence:** Known mechanism **`Y7-6`** in the 119-witness formal baseline, expanded here with poly-A adapter clipping (`--clip3pAdapterSeq polyA`) and a mate clipped completely to zero bases (`c000093`).
- **Visibility and standalone patch check:** On witness `c355965`, unmodified `rustar` also diverges due to earlier bugs (`Y4-1` / [`ALN-01`](../ALN-01/) foremost). Built standalone on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses, [`fix.diff`](fix.diff) removes `c355965`'s discrepancy; see [`../dedup/`](../dedup/).

## Observed Behavior and `run.sh` Harness

Run `run.sh` from this directory:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are written. On `c355965` (100-nt single-end read with `--clip5pNbases 2`), `rustar` emits `62M36S` and `62S36M` (summing to the 98-nt clipped read), whereas STAR appends the two 5'-clipped bases onto the trailing 3' soft clips (`62M38S` and `62S36M2S`), as captured in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
--- Chimeric.out.junction (STAR < > rustar)
1c1
< chr1	18498	+	chr1	14968	+	0	0	1	r0	18436	62M38S	14969	62S36M2S
---
> chr1	18498	+	chr1	14968	+	0	0	1	r0	18436	62M36S	14969	62S36M
```

Across reference and patched builds ([`../METHODS.md`](../METHODS.md)):

| STAR | rustar | Comparison result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs in `Chimeric.out.junction` (`62M38S` / `62S36M2S` against `62M36S` / `62S36M`) |
| `STAR_ref` | `rustar_ALLRS` (`../patches/ALL-rustar.diff`, first 43 patches) | Differs in `Chimeric.out.junction` |
| `STAR_ref` | `rustar_ALL2` (all 67 rustar patches) | Identical, modulo `-nan%` in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` (13 STAR patches) | `rustar_ALL2` | Identical, modulo `-nan%` (`Y10-2`) |

## Source Inspection and Experimental Checks

Five analyzed reproducers (`../results/analysed_reproducers.tsv`, `cells.txt`: `c171344 c355965 c355939` alone, plus `c000091 c000093` alongside `ALN-23`) demonstrate columns 12 and 14 across clipping modes:

| Cell | Clipping parameter | STAR columns 12 / 14 | `rustar` columns 12 / 14 |
|---|---|---|---|
| `c171344` (SE, 100 nt) | `--clip3pNbases 1` | `33M67S` / `33S66M1S` | `33M66S` / `33S66M` |
| `c355965` (SE, 100 nt) | `--clip5pNbases 2` | `62M38S` / `62S36M2S` | `62M36S` / `62S36M` |
| `c355939` (SE, 320 nt) | `--clip3pAdapterSeq polyA` (1 nt clipped) | `137M183S` / `137S182M1S` | `137M182S` / `137S182M` |
| `c000093` (PE, mate 2 clipped away) | `--clip5pNbases 10 10` | `74S87M898N54M15S` / `1S79M18446744073709551541S` | No chimera before `ALN-23` |

Inside STAR 2.7.11b (`source/ReadAlign_outputTranscriptCIGARp.cpp` L13, L25–26, L55), leading, inter-mate, and trailing soft clips subtract post-clip `EX_R` coordinates (`ClipMate::clip` shortens reads in `ClipMate_clip.cpp` L13–24) from `readLengthOriginal[leftMate]` and `readLengthPairOriginal`. Because those variables are unsigned (`uint`), paired-end subtraction can underflow (`5 - 1 - 79 = -75` on `c000093`, formatted as `18446744073709551541S`). Meanwhile, `rustar-aligner` (`src/chimeric/detect.rs` L439–492, `cigar_p`) uses clipped `read.read_length[left]` and `pair_len()` passed into the aligner (`src/lib.rs` L2057, L3697).

Three experiments confirm the exact behavior:
1. Dropping the clip flags (`evidence/logs/mini_ALLRS.txt`) makes all outputs match STAR modulo `Y10-2` `-nan%` in two cases.
2. Varying `--clip5pNbases` across `1`, `5`, and `20` on `c355965` (`evidence/logs/exp.txt`, section `ALN-18`) increases STAR's trailing `S` operation by the exact clip count each time.
3. Applying [`fix.diff`](fix.diff) passes explicit lengths to `cigar_p` and rewrites columns 12 and 14 in `src/lib.rs` (`junction_cigars_original_lengths`) using STAR's pre-clip unsigned arithmetic. Unsigned wraparound is preserved deliberately to verify zero residual differences; a clean variant would clamp at zero. Build `y76` (`evidence/logs/all_y76_normq.txt`) makes `c171344`, `c355965`, `c355939`, and all three clip-sweep variants identical to STAR. Zero other cases change. Adding `ALN-23` in build `emptymate` makes `c000091` and `c000093` match byte-for-byte too, `18446744073709551541S` included.

## Witness Contents

| File | Description |
|---|---|
| `genome.fa`, `reads_1.fq` | Reference FASTA and single-end input decoded from `case.bin` (`c355965`) |
| `run.sh`, `observed/` | Execution script and recorded `run.log` plus patched-build logs |
| `fix.diff` | Compatibility patch (`patch -p1` on `rustar` `32fbbc1` after `../patches/ALL-rustar.diff`) |
| `case.bin`, `evidence/`, `meta.json` | Raw fuzz input, clip-sweep logs, and structured witness metadata |
