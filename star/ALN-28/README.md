# ALN-28 — Unchecked Combination of --outFilterType BySJout and --outSJtype None

Requesting `--outFilterType BySJout` together with `--outSJtype None` makes STAR 2.7.11b abort at startup with exit code `102`, whereas `rustar-aligner` (`32fbbc1`) accepts the flags, aligns the reads, and exits `0`. Not included in the 119-witness formal baseline, this newly found divergence reflects a missing parameter check in `rustar`.

Because unpatched `rustar` (`rustar_ref`) also differs on witness `c174538` due to earlier bugs (`Y4-1` chief among them), applying the initial 43-patch set (`../patches/ALL-rustar.diff`) is required to isolate the exit-status mismatch. Standalone verification of [`fix.diff`](fix.diff) on `32fbbc1 + ALL-rustar.diff` across all 107 witnesses ([`../dedup/`](../dedup/)) brings both binaries into agreement.

## Reproducing Witness c174538

Execute [`run.sh`](run.sh) with paths to both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Finishing in seconds, the script writes all outputs under `out/star/` and `out/rustar/`.

| File | Description |
|---|---|
| `genome.fa` | Reference FASTA |
| `reads_1.fq` | Single-end FASTQ input (mate 1) |
| `run.sh` | Builds genome indices, runs mapping, and prints exit statuses plus diffs |
| `observed/` | Baseline `run.log` with small output artifacts (indices omitted) and patched `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Validation guard (`patch -p1` on `rustar` `32fbbc1` after `../patches/ALL-rustar.diff`) |
| `case.bin` | Binary fuzz seed for `c174538` |
| `evidence/` | Parameter-probe logs (`evidence/logs/exp.txt`) |
| `meta.json` | Structured summary of this witness |

Recorded output in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=102
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
0a1
> r0	0	chr1	5362	255	100M	*	0	0	AAGACGCCCTCGATGCTCCCTTGTGTAAGTCTGACTGGAAATAAAATTGAATCACTGCGCCGTGCCAACAGCAGAAGTTGATAATCTCGCATTGCCTGTA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
```

## Cross-Build Behavior

| STAR Build | rustar Build | Observed Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: indexing exits `0` on both sides; alignment exits `102` in STAR vs `0` in `rustar` |
| `STAR_ref` | `rustar_ALLRS` | Differs: indexing exits `0` on both sides; alignment exits `102` in STAR vs `0` in `rustar` |
| `STAR_ref` | `rustar_ALL2` | Matches (both aligners exit with an error) |
| `STAR_fix2` | `rustar_ALL2` | Matches (both aligners exit with an error) |

Reference binaries (`_ref`) are unmodified upstream releases; `rustar_ALLRS` adds the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Excluded from file comparisons are runtime logs, `@PG`/`@CO` headers, mate record ordering, the `-nan%` line in `Log.final.out`, and outputs from runs where both tools fail (see [`../METHODS.md`](../METHODS.md)).

## Validation Logic & Patch Assessment

Both `--outSJtype None` and `--outFilterType BySJout` are required to trigger reproducer cell `c174538` (`cells.txt`, listed in `../results/analysed_reproducers.tsv`). When both flags appear, STAR exits with code `102` and prints `"EXITING because of FATAL input ERROR: --outFilterType BySJout requires --outSJtype Standard"`.

In STAR, `source/Parameters.cpp` L1178-1182 enforces that cross-option rule directly. By contrast, `src/params/mod.rs` L2242-2251 on `32fbbc1 + ALL-rustar.diff` validates only that `--outSJtype` itself holds a legal value.

Testing either flag on its own produces identical outputs (`evidence/logs/exp.txt`, section ALN-20 / ALN-28). Adding the cross-option check in [`fix.diff`](fix.diff) (verified in build `parchk`) causes the Rust binary to exit with an error just like STAR. Even so, `rustar`'s unpatched execution is benign: it still filters alignments against its internal splice-junction table while simply omitting `SJ.out.tab`. Maintainers can therefore either apply [`fix.diff`](fix.diff) for strict CLI parity or retain and document the more permissive behavior.
