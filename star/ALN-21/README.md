# ALN-21 — Per-Mate Clipping Flags Rejected by Single-Value CLI Declarations

In paired-end runs that pass two space-separated arguments to `--clip3pAdapterMMp`, `--clip3pAfterAdapterNbases`, or `--clip5pAfterAdapterNbases`, `rustar-aligner` (`32fbbc1`) aborts during CLI parsing with exit code `2`, whereas STAR 2.7.11b maps the reads and exits `0`. Within the 119-witness formal baseline, this matches known mechanism `F12`: while `F12` originally listed `--clip3pAdapterSeq` and `--clip3pAdapterMMp`, three reproducer cells here expose identical `clap` declaration failures on `--clip3pAfterAdapterNbases` and `--clip5pAfterAdapterNbases`.

Published paired-end STAR pipelines routinely pass two values for adapter trimming (such as `--clip3pAdapterSeq A B --clip3pAdapterMMp 0.1 0.1`), giving this command-line incompatibility moderate practical impact—though it fails loudly at startup rather than corrupting alignments silently. Applying [`fix.diff`](fix.diff) directly to `rustar` `32fbbc1` and testing across all 107 witnesses ([`../dedup/`](../dedup/)) resolves the failure.

## Command-Line Failure & Reproduction

Invoke [`run.sh`](run.sh) to index `genome.fa` and run paired-end alignment with both programs:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs land under `out/star/` and `out/rustar/` within seconds.

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=2
--- Aligned.out.sam (STAR < > rustar)
grep: out/rustar/Aligned.out.sam: No such file or directory
1,2d0
< r0	99	chr1	9418	255	100M	=	9568	250	ATCTCTAATAAGGGTACCTTCATTGTGACATGAGGGAACGAGATGACCCCCGGTGTCTTCTCACGGGGTGCTTAGGCCCGCACTCGGTTGTCGGAATCGA	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
< r0	147	chr1	9568	255	100M	=	9418	-250	TTGAATCCGGGAGGTTCTTCTGACTCCCCGTTCGAAAACGCGCGGGGTATGTGTAGCGGAGGTACAGGTCCTACGCACAATTATACTTCAAAGGACCGTC	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Above is `observed/run.log` from witness `c184743`. Across patched builds, parity holds once the first patch set is present:

| STAR Build | rustar Build | Comparison |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: indexing exits `0` in both; alignment exits `0` in STAR vs `2` in `rustar` |
| `STAR_ref` | `rustar_ALLRS` | Identical |
| `STAR_ref` | `rustar_ALL2` | Identical |
| `STAR_fix2` | `rustar_ALL2` | Identical |

Here `_ref` denotes unmodified binaries, `rustar_ALLRS` applies the first 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` includes all 13 STAR patches. Ignored fields—timings, `@PG`/`@CO`, mate order, `Log.final.out` `-nan%`, and dual-error outputs—follow [`../METHODS.md`](../METHODS.md).

## Option Parsing & Mate Assignment

Three paired-end reproducer cells (`cells.txt`, from `../results/analysed_reproducers.tsv`) trigger this failure: `c180831` (`--clip3pAdapterMMp 0.05 0.05`), `c184743` (`--clip3pAfterAdapterNbases 50 50`), and `c186704` (`--clip5pAfterAdapterNbases 10 10`). When invoked, `rustar` exits with code `2` (`error: unexpected argument '0.05' found`, `'50'`, or `'10'`) before creating any output files.

Under paired-end mode, STAR accepts a single clipping argument only when that token disables clipping (`-`, `0` for `*Nbases`, or a lone `--clip3pAdapterMMp` with no adapter specified). Whenever a user enables `--clip3pAfterAdapterNbases`, `--clip5pAfterAdapterNbases`, or an adapter with `--clip3pAdapterMMp`, STAR requires two values—making the sole valid STAR syntax fail in `rustar`.

Source comparison pinpoints both halves of the mismatch.

- **STAR 2.7.11b** (`source/ParametersClip_initialize.cpp`): L43-54 replicates a single no-clipping sentinel (`-` or `0`) across mates. At L58-81, `adSeq`, `adMMp`, `NafterAd`, and `N` must each contain `readNmates` entries; otherwise STAR aborts with exit code `102`.
- **rustar** (`32fbbc1`): `src/params/mod.rs` L601-615 defines `clip3pAdapterSeq`, `clip3pAdapterMMp`, `clip3pAfterAdapterNbases`, and `clip5pAfterAdapterNbases` as scalar `String`, `f64`, `u32`, and `u32` fields. Consequently `clap` rejects the second mate's value as a stray positional token. Inside `src/clip/mod.rs` L57-82 (`clip_params_from`), that scalar is broadcast to both mates. Meanwhile `--clip5pNbases` and `--clip3pNbases` (L586-592) already accept one or two values.

## Experimental Matrix & Patch

Updating all four CLI definitions to accept one or two values and selecting each mate's entry in `clip_params_from` forms [`fix.diff`](fix.diff). Built as `f12` on top of `ALN-01`, the patch makes all three cells match STAR across every compared output (`evidence/class_f12.tsv`). Combining this fix with `ALN-22` in build `known4` requires the merged patch `evidence/patches/clipall.diff`, since both edits touch overlapping lines in `clip_params_from`.

Single-value probes in `evidence/extra.log` on `rustar_ref` also confirm the converse `F12` asymmetry. Passing `--clip3pAfterAdapterNbases 50` or `--clip5pAfterAdapterNbases 10` on paired-end inputs makes STAR exit `102` (`"has to contain 2 values to match the number of mates"`), whereas `rustar` runs. Strict compatibility could reject those single-argument forms too. By contrast, `--clip3pAdapterMMp 0.05` (without an adapter) and `--clip3pAfterAdapterNbases 0` succeed in both aligners.

## Directory Layout

| Entry | Contents |
|---|---|
| `genome.fa` | Reference FASTA |
| `reads_1.fq`, `reads_2.fq` | Paired-end FASTQ inputs (mates 1 and 2) |
| `run.sh` | Index-and-align driver printing exit codes and diffs |
| `observed/` | Baseline `run.log` plus `run_<STAR build>_<rustar build>.log` transcripts |
| `fix.diff` | Standalone `rustar` patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz testcase |
| `evidence/` | `class_f12.tsv`, `extra.log`, and combined `patches/clipall.diff` |
| `meta.json` | Structured metadata for this witness |
