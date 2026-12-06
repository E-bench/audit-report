# SOLO-08 — Missing Whitelist Barcode Length Check Against --soloCBlen in rustar-aligner

When `--soloCBlen 15` is paired with a 16-nucleotide `whitelist.txt`, STAR 2.7.11b aborts immediately with exit code `104`. Instead, `rustar-aligner` (`32fbbc1`) omits cross-checking the loaded whitelist width against `--soloCBlen`, exits `0`, and writes a complete `Solo.out/` directory. Worse yet, 2-bit integer packing allows 15-nt read barcodes to collide with 16-nt whitelist entries beginning with `'A'`, producing silent false-positive exact matches. Absent from the 119-witness formal baseline, this missing check surfaces in witness `c387960` (which also triggers [`ALN-01`](../ALN-01/)). Every mismatched run risks silent corruption.

Built standalone on `rustar-aligner` `32fbbc1` and evaluated across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) resolves the discrepancy completely: `rustar-aligner` rejects mismatched whitelist lengths with exit code `1` and STAR's error message without altering any other witness (`cmp_O1O9.txt`).

## Whitelist Loading and 2-Bit Packing Collision

In witness `c387960` (`../results/analysed_reproducers.tsv`; `--soloBarcodeReadLength 0` is also set solely so `rustar-aligner` accepts the 26-nt barcode read), STAR terminates immediately:

```
EXITING because of FATAL ERROR in input CB whitelist file: whitelist.txt the total length of barcode sequence is 16 not equal to expected 0
```

(Notice STAR's diagnostic prints `bL` rather than `cbL` for the expected length.) Meanwhile, `rustar-aligner` finishes normally and classifies the read under `noNoWLmatch`.

Comparing both implementations shows why `rustar-aligner` accepts mismatched lengths and can misassign barcodes:

- `source/ParametersSolo.cpp` (L310–318) in STAR verifies that every line in the whitelist equals `cbL`.
- `src/solo/whitelist.rs` (L392–425) in `rustar-aligner` infers the whitelist width from line 1 and checks only that subsequent whitelist lines match line 1; `src/solo/mod.rs` (L1546–1555) never compares that loaded width against `params.solo_cb_len`. During read processing (`src/solo/whitelist.rs` L498–537), `rustar-aligner` packs the 15-nt read sequence into a `u64` and queries the 16-nt `u64` lookup table directly.

## Perturbation Experiments (D0–D5)

Six variants of `c387960` (`exp_base.txt`) confirm both the missing length check and the `'A'`-prefix collision:

| Variant | Setup | STAR | rustar (`32fbbc1`) |
|---|---|---|---|
| `D0` | Original (`--soloCBlen 15`, 16-nt whitelist) | exit `104` | exit `0` |
| `D1` | `--soloCBlen 17` with 16-nt whitelist | exit `104` | exit `0` |
| `D3` | 25-nt barcode read, default `--soloBarcodeReadLength` | exit `104` | exit `0` |
| `D4` | `--soloCBlen 16` matching 16-nt whitelist | exit `0` | identical output |
| `D2` | Whitelist trimmed to 15 nt | exit `0` | identical output |
| `D5` | Read barcode `AATTTGGTGATCGCT` (last 15 bases of whitelist entry `AAATTTGGTGATCGCT`) | exit `104` | exit `0`, `yesWLmatchExact 1` |

Variant `D5` demonstrates the silent corruption hazard: because nucleotide `'A'` packs to zero (`00`), a 15-nt barcode shares the exact `u64` representation of a 16-nt whitelist barcode prefixed with `'A'`. When a user accidentally pairs a whitelist from another chemistry with the wrong `--soloCBlen`, STAR halts immediately, whereas unpatched `rustar-aligner` returns near-empty matrices or false exact matches. Applying [`fix.diff`](fix.diff) closes that gap.

## Build Comparison and `observed/run.log`

| STAR build | rustar build | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, error exit; rustar ok, ok |
| `STAR_ref` | `rustar_ALLRS` | same (both exit with an error) |
| `STAR_ref` | `rustar_ALL2` | same (both exit with an error) |
| `STAR_fix2` | `rustar_ALL2` | same (both exit with an error) |

Conventions (see [`../METHODS.md`](../METHODS.md)): `_ref` denotes stock builds, `rustar_ALLRS` includes the first 43 rustar patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 rustar patches, and `STAR_fix2` includes all 13 STAR patches. Harness comparisons ignore runtime logs, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate ordering, and outputs from runs where both aligners exit nonzero.

`observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=104
rustar exit=0
Only in out/rustar/Solo.out: Barcodes.stats
Only in out/rustar/Solo.out: Gene
```

## Running the Witness and Directory Contents

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Running `./run.sh` completes in seconds and populates `out/star/` and `out/rustar/`.

| Item | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference annotation and genome FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | 26-nt barcode reads, cDNA reads, and 16-nt whitelist |
| `run.sh` | Comparison harness script |
| `observed/` | Stock `run.log`, small output files, and patched logs |
| `fix.diff` | `rustar-aligner` `32fbbc1` validation patch (`patch -p1`) |
| `case.bin` | Raw fuzzer seed |
| `evidence/` | Experiment logs (`exp_base.txt`, `cmp_O1O9.txt`) |
| `meta.json` | Structured metadata |
