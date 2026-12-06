# Differential Compatibility Audit: `bwa-mem3 --compat=bwa-mem2` vs `bwa-mem2` v2.2.1

Version 0.18.0 of `bwa-mem3` advertises byte-for-byte identical SAM alignment records to `bwa-mem2` v2.2.1 whenever `@PG` headers are excluded and thread count (`-t`) plus batch size (`-K`) match. To test that compatibility claim end to end, standalone fuzzing campaigns generated synthetic reference contigs and read sets, executed both binaries under matched flags, stripped `@` header lines, and compared every emitted SAM line.

Currently this benchmark runs outside the coverage-guided harness because no `target.toml` or instrumentation adapter exists yet. Even without coverage feedback, blind differential generation uncovered thousands of reproducible SAM mismatches.

## Experimental Configuration

| Parameter | Setting |
| --- | --- |
| Baseline binary (`side a`) | `bwa-mem2` v2.2.1 official `x64-linux` prebuilt release (dispatches to AVX-512 on test hosts) |
| Candidate binary (`side b`) | `bwa-mem3` v0.18.0 compiled from source with Clang 20.1.6 (`libdeflate` and `libomp` linked) |
| Reference index | Built exclusively by `bwa-mem2` v2.2.1, since `bwa-mem2` cannot load `bwa-mem3` index files |
| CLI invocation | `mem [-a] [-M] [-Y] [-P] [-L n] [-D x] [-w n] [-r x] [-c n] ... -t 1 -K 100000000 <ref> <reads>` |
| Comparison oracle | Exact SAM record match after removing `@` header lines, plus process exit code |
| Input space | Synthetic references (`0.6–20 kb`: `1–6 bp` tandem repeats, `N` runs, homopolymers, GC skew) and `20–300 bp` single/paired reads (`50–2,500 bp` inserts, `0–10%` substitutions, indels, `N` bases) |

Fixing `-t 1` and `-K 100000000` satisfies every precondition stated by `--compat=bwa-mem2`.

## Campaign Results and Trigger Conditions

Across three multi-core runs totaling 4,622 archived witnesses, two failure modes dominated early 15-option sweeps, while a later 34-option sweep exposed additional scoring and filtering discrepancies.

| Campaign | Scope | Total Divergences | `unmapped-vs-mapped` | `record-count` | `fields` / `flag` |
| --- | --- | --- | --- | --- | --- |
| `findings2` | 384 cores, 20 min, 15 option sets | 1,015 | 817 | 198 | 0 |
| `findings3` | 384 cores, broader inputs, 15 option sets | 2,175 | 1,786 | 389 | 0 |
| `findings4` | Expanded 34-option-set sweep | 1,432 | 168 | 1,111 | 149 / 4 |

When a single-end read falls completely inside a long tandem repeat under default scoring, `bwa-mem2` leaves that read unmapped (`FLAG=4`), whereas `bwa-mem3 --compat=bwa-mem2` aligns it at `MAPQ=0`. Passing `-a` magnifies that single discrepancy into a multi-line count mismatch because `bwa-mem3` prints every secondary repeat locus it discovered. No third divergence pattern appeared across all 3,190 cases from `findings2` and `findings3`.

To isolate structural boundaries, [`scripts/matrix.py`](scripts/matrix.py) evaluated 312 controlled combinations recorded in [`trigger-matrix.csv`](trigger-matrix.csv):

| Controlled Factor | Diverging Cases |
| --- | --- |
| Read contained strictly inside tandem repeat | 64 / 78 |
| Read spanning repeat boundary into unique sequence | 0 / 78 |
| Single-end layout | 64 / 107 |
| Paired-end layout with both mates inside repeat | 0 / 107 |
| Repeat copy count `10 / 20 / 50 / 100 / 300` (single-end, inside) | `0/4`, `1/10`, `17/18`, `22/22`, `24/24` |

Neither read length (`30–150 bp`) nor motif unit length (`1–6 bp`) shifts that threshold. Once tandem copies reach 100 or more, every single-end internal read diverges.

Within `findings3`, however, 414 of 2,175 differing inputs (`19%`) are paired-end. Because `scripts/matrix.py` places the entire paired insert inside the repeat array, both aligners agree there; when one mate sits inside a repeat while its partner anchors in unique sequence, the repeat-contained mate still triggers the mismatch.

## Referee Arbitration Against Upstream `bwa` 0.7.19

Running original `bwa` 0.7.19 (compiled from source using its native index) resolves which implementation drifted. On the minimal single-end repeat witness, `bwa` 0.7.19 maps the read (`q0 0 chr1 421 0 50M`), matching `bwa-mem3`. One synthetic input therefore exposes two separate specification failures:

- Stock `bwa-mem2` v2.2.1 leaves an exact-match repeat-interior read unmapped even though its stated charter is identical output to `bwa`.
- Under `--compat=bwa-mem2`, `bwa-mem3` emits `bwa`'s mapped alignment rather than reproducing `bwa-mem2`'s unmapped record, violating its mode selector (`--compat=bwa-mem` targets original `bwa`, whereas `--compat=bwa-mem2` targets `bwa-mem2`).

Determinism holds across every parameter sweep tested. Changing reference length (`1.2 kb` to `10 Mb`), repeat copy count (`300` to `2,500,000`), score threshold `-T` (`1–60`), seed occurrence cap `-c` (`50–50,000`), or batch size `-K` never alters either binary's answer.

Broader CLI flags in `findings4` cut both ways when refereed by `bwa` 0.7.19 (see [`attribution.txt`](attribution.txt), [`recheck.txt`](recheck.txt), and [`differences/README.md`](differences/README.md)): custom penalties (`-A 2 -B 6`), `-z 50`, and `-L 1` show `bwa-mem2` departing from `bwa`, whereas `-k 19`, `-D 0.8`, `-I 400`, `-h 5,1`, and `-P` show `bwa-mem3` departing from both `bwa` and `bwa-mem2`.

## Repository Contents and Reproduction

- [`all-findings.tar.xz`](all-findings.tar.xz) — compressed archive (21 MB) containing all 4,622 diverging test directories (`ref.fa`, `reads.fq`, `a.sam`, `b.sam`, and `diff.txt`).
- [`findings-manifest.tsv`](findings-manifest.tsv) — tab-separated index listing campaign, case ID, difference class, CLI flags, pairing mode, reference length, read count, and byte sizes.
- [`differences/repeat-read-unmapped-vs-mapped/`](differences/repeat-read-unmapped-vs-mapped/) — minimal 1.2 kb single-end witness (`50 bp` exact repeat read).
- [`differences/repeat-read-with-all-alignments/`](differences/repeat-read-with-all-alignments/) — `-a` secondary-alignment amplification witness (`2` vs `35` SAM lines).

Execute a witness directly from its folder:

```sh
cd differences/repeat-read-unmapped-vs-mapped
MEM2=/path/to/bwa-mem2 MEM3=/path/to/bwa-mem3 ./run.sh
```

Replaying this 4,622-case corpus (plus two companion seeds) against instrumented builds of stock `bwa-mem2` 2.3 also exposed allocator-sensitive memory corruption and aborts documented in [`../bwa-mem2-ub-and-crashes/README.md`](../bwa-mem2-ub-and-crashes/README.md).

## Scope Boundaries

- **Intentionality in `bwa-mem2`.** Whether `bwa-mem2` deliberately drops unanchored repeat-interior reads or drops them by accident remains an upstream maintainer question; empirical divergence from `bwa` 0.7.19 is confirmed.
- **Synthetic genomes.** All references were synthetically generated to stress repeat density rather than sampled from human whole-genome sequencing runs.
- **Single-threaded execution.** Every comparison fixed `-t 1` and `-K 100000000`; multi-threaded scheduling and batch-boundary interactions were not varied here.
