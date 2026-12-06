# Deduplicated SAM Divergence Classes

Across three fuzzing campaigns (`findings2`, `findings3`, and `findings4`), 4,622 archived test cases produced non-identical SAM output between `bwa-mem2` v2.2.1 and `bwa-mem3` v0.18.0 (`--compat=bwa-mem2`). Grouping those outputs by structural SAM delta yields four distinct categories:

| Divergence Class | Stored Cases | Structural Signature |
| --- | --- | --- |
| `unmapped-vs-mapped` | 2,771 | `bwa-mem2` emits `FLAG=4` (unmapped); `bwa-mem3` maps the read at `MAPQ=0` |
| `record-count` | 1,698 | Line counts diverge under secondary-alignment fan-out (`-a` or `-z`) |
| `fields` | 149 | Both aligners map the sequence, yet `POS`, `CIGAR`, `MAPQ`, `FLAG`, or auxiliary tags disagree |
| `flag` | 4 | Mapped alignments select opposite strands or discordant flag bits |

Two minimal reproducers in sibling folders illustrate the primary repeat-containment behavior:

- [`repeat-read-unmapped-vs-mapped/`](repeat-read-unmapped-vs-mapped/) — single-end `50 bp` exact repeat query left unmapped by `bwa-mem2` (`1` vs `1` record).
- [`repeat-read-with-all-alignments/`](repeat-read-with-all-alignments/) — `-a` Secondary expansion on a `30 bp` `AGA` repeat query (`2` vs `35` records).

## Three-Way Referee Attribution (`bwa` 0.7.19)

While `findings2` and `findings3` exercised 15 basic flag combinations, `findings4` expanded coverage across 34 CLI option sets and surfaced `fields`, `flag`, and `-z` `record-count` mismatches. Running upstream `bwa` 0.7.19 on identical inputs and flags breaks ties between the two derivatives.

Sampling 79 non-default cases in [`../attribution.txt`](../attribution.txt) shows two-way drift:

| Referee Verdict | Sampled Cases | Interpretation |
| --- | --- | --- |
| `bwa == bwa-mem3` (`mem2-deviates`) | 65 | `bwa-mem2` departs from upstream `bwa`; `bwa-mem3` matches `bwa` rather than `bwa-mem2` |
| `bwa == bwa-mem2` (`mem3-deviates`) | 6 | `bwa-mem3` departs from both `bwa` and `bwa-mem2` |
| `all-differ` | 8 | Every binary produces a distinct SAM output |

Breaking down those 79 sampled runs (plus targeted checks in [`../recheck.txt`](../recheck.txt)) by CLI flag isolates which subsystem diverges:

| Option Set | Divergence Class | Referee Breakdown |
| --- | --- | --- |
| `-z 50` | `record-count` | 58 `mem2-deviates`, 5 `all-differ` |
| `-A 2 -B 6` | `fields` | 7 `mem2-deviates`, 3 `all-differ` |
| `-L 1` | `fields` | `mem2-deviates` in [`../recheck.txt`](../recheck.txt); 1 `mem3-deviates` in [`../attribution.txt`](../attribution.txt) |
| `-k 19` | `fields` | 2 `mem3-deviates` (`bwa == bwa-mem2`) |
| `-D 0.8`, `-I 400`, `-h 5,1`, `-P` | `fields` | `mem3-deviates` (`bwa == bwa-mem2` in [`../recheck.txt`](../recheck.txt) and [`../attribution.txt`](../attribution.txt)) |

Under custom scoring (`-A 2 -B 6`) and Z-best heuristics (`-z 50`), `bwa-mem2` itself diverges from `bwa` 0.7.19. Conversely, seed-length (`-k 19`), chain-drop (`-D 0.8`), insert-distribution (`-I 400`), XA-tag (`-h 5,1`), and mate-SW (`-P`) paths expose genuine regressions inside `bwa-mem3`.

## Sanitizer Verification on `bwa-mem3`

Zero sanitizer errors surfaced in `bwa-mem3` v0.18.0. Compiling `bwa-mem3` with Clang 20 AddressSanitizer and UndefinedBehaviorSanitizer (`USE_MIMALLOC=0`) and replaying 3,206 stored divergences plus thousands of fresh synthetic cases stayed completely clean. Although a default `mimalloc`-linked build triggered one exit-time invalid-free warning under Valgrind, rebuilding identical source code with `USE_MIMALLOC=0` removed that report, isolating it to `mimalloc` teardown rather than aligner logic.

Stock `bwa-mem2` fared much worse. Multiple heap-safety defects and uninitialized reads appear under ASan and `jemalloc`; see [`../../bwa-mem2-ub-and-crashes/README.md`](../../bwa-mem2-ub-and-crashes/README.md) for complete root-cause traces.
