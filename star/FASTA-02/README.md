# FASTA-02 — Non-ASCII Sequence Bytes (`>= 0x80`) Dropped by STAR via Signed `char` Cast vs. Encoded as `N` in `rustar`

Inside FASTA sequence lines, bytes in `0x80..0xFF` are silently discarded by STAR 2.7.11b yet counted as `N` bases (`4`) by `rustar-aligner` (`32fbbc1`). Within the 119-witness formal baseline, this matches the high-byte half of **`Y12-1`**. Rather than an outright crash, the split reflects differing strictness: STAR's skip is an accidental side effect of signed `char` arithmetic, whereas `rustar` treats any byte `>= 32` outside `ACGT` as `N`.

To mirror STAR, [`fix.diff`](fix.diff) (`patch -p1` on `rustar` `32fbbc1`, the combined FASTA patch shared across `FASTA-02`/`R3`/`R4`) filters out bytes `>= 0x80`. Built standalone and tested across all 107 witnesses, [`fix.diff`](fix.diff) removes the divergence here (`case.bin` = `c387658`) and simultaneously clears [FASTA-01](../FASTA-01/), [FASTA-03](../FASTA-03/), and [FASTA-04](../FASTA-04/); the patches in [FASTA-03](../FASTA-03/) and [FASTA-04](../FASTA-04/) likewise clear this witness (see [`../dedup/`](../dedup/)).

## Reproduction and Baseline Logs

Invoke `./run.sh` with both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Both indexes build within seconds under `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/chrLength.txt` differs; `idx/chrNameLength.txt` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Unmodified binaries use `_ref`; `rustar_ALLRS` bundles the initial 43 `rustar` patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` bundles all 67 `rustar` patches; `STAR_fix2` bundles all 13 STAR patches. Excluded from comparison: logs and timings, `@PG`/`@CO`, the `-nan%` line in `Log.final.out`, mate order, and dual-failure runs (details in [`../METHODS.md`](../METHODS.md)).

Captured `observed/run.log`:

```
star exit=0
rustar exit=0
differs: chrLength.txt
differs: chrNameLength.txt
differs: Genome
differs: genomeParameters.txt
differs: Log.out
```

## Signed vs. Unsigned Byte Classification

In STAR, `source/genomeScanFastaFiles.cpp` L64-67 (`if (int(lineIn.at(ii))>=32) ++N;`) and `source/SequenceFuns.cpp` L183 (`if (int(R0[jj]) < 32) continue;`) widen a signed `char` to `int`. Bytes `0x80..0xFF` convert to negative integers, so STAR drops them just like ASCII control codes. Consequently, `chrLength.txt` and `chrNameLength.txt` are shorter in STAR by the count of high bytes, altering `Genome`, `SA`, and `SAindex`. Whenever bases follow such a skipped byte on the same line, STAR also misplaces those trailing bases ([FASTA-01](../FASTA-01/)).

In `rustar` (`src/genome/fasta.rs` L74-86), the guard tests `byte < 32` on an unsigned `u8` after UTF-8 stream validation at L31-32. Every byte `>= 0x80` reaches the wildcard arm `_ => 4` (`N`).

Minimal trigger: `>1\nAC\xcc\x81` (`3e 31 0a 41 43 cc 81`, cell `c387658`), giving chromosome length `2` in STAR versus `4` in `rustar`. Cells `c387654` and `c387657` use `\xc2\xaf`, while `c387655` uses `\xcc\x81`. All four inputs are valid UTF-8. In practice, this affects FASTA files containing pasted UTF-8 non-breaking spaces or accented letters inside sequence lines. Curated public assemblies rarely contain them.

## Experimental Evidence

Four analyzed cells (`../results/analysed_reproducers.tsv`, logs in `evidence/out/`) have this byte-range discrepancy as their primary cause (`c387654 c387655 c387657 c387658`), while `c387646` involves it secondarily:

- Under stock binaries, `chrLength` reports `1` vs `3` (`c387654`, `c387657`), `5` vs `7` (`c387655`), and `2` vs `4` (`c387658`).
- Applying [`fix.diff`](fix.diff) (`if !(32..0x80).contains(&byte) { continue; }`, tested in builds `v_fasta` and `p1`) makes `chrLength` agree across all four cells and renders `c387658` (whose high bytes sit at line end) completely identical. Cells `c387654`, `c387655`, and `c387657` retain only `Genome`/`SA`/`SAindex` diffs caused by [FASTA-01](../FASTA-01/), which vanish once compared against `STAR_fix` (`evidence/out/sig_v_fasta.txt`, `evidence/out/sig_rustar_p1_vs_STAR_fix.txt`).
- Hand-built input `fa_fe2` (`>c\n\xc3\xa9T`) yields `chrLength` `1` vs `3` on `rustar_ref` and becomes byte-identical when patched `rustar` runs alongside patched STAR.

## Directory Guide

| Path | Contents |
|---|---|
| `raw.fa` | Input FASTA (`c387658`) |
| `run.sh` | Builds both genome indexes and prints differing index filenames |
| `observed/` | Unpatched `run.log` and small outputs, plus `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Combined FASTA compatibility patch for `rustar` `32fbbc1` (`patch -p1`) |
| `case.bin` | Fuzz test case decoded to `raw.fa` |
| `evidence/` | Verification logs and signature tables (`evidence/out/`) |
| `meta.json` | Machine-readable witness summary |
