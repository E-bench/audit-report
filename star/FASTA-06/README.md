# FASTA-06 — Unfilled `(uint)-1` Sentinel in STAR `genomeSAindex` Causes False Internal `BUG` Exit or Spurious Poly-`T` `SAiMarkN` Flag

STAR 2.7.11b's `SAindex` builder assumes suffix `0` (the lexicographically smallest suffix across both strands) contains at least `genomeSAindexNbases` valid `A/C/G/T` bases. Whenever suffix `0` hits an `N` or chromosome boundary earlier than `genomeSAindexNbases`, deeper `ind0` slots stay at `(uint)-1`. Two bugs follow. Either STAR aborts with `BUG: next index is smaller than previous, EXITING` (code `104`), or it writes a stray `SAiMarkN` bit onto the preceding length's poly-`T` k-mer.

Newly uncovered outside the 119-witness formal baseline and absent from `DATAPOINTS.md`, this STAR defect directly refutes the claim in `rustar`'s `DIVERGENCE.md` section `3.1a` that GTF-free indexes are always byte-identical. Unlike `X1-3` (a separate `genomeSAindex` defect driven by binary-search step `isaStep > 1` where STAR *misses* a flag), every cell here has `isaStep == 1` (`nSA < 4^4`). Here STAR writes an *extra* flag or aborts outright. Applying [`fix_star.diff`](fix_star.diff) (`patch -p1` on STAR 2.7.11b) eliminates this witness's divergence when built standalone across all 107 witnesses (see [`../dedup/`](../dedup/)).

## Sentinel Wrap in `genomeSAindex.cpp`

Two primary cells (`c387642` from `case.bin`, and `c387659`) and four secondary cells (`c387653 c387654 c387656 c387657` in `../results/analysed_reproducers.tsv`) exercise both failure modes:

- In `source/genomeSAindex.cpp`, lines 119-123 initialize `ind0[ii]=-1` (`(uint)-1`) for each prefix depth `iL`, and lines 140-145 mark `N`-containing prefixes at `genomeSAindexStart[iL1]+ind0[iL1]`. Lines 147-160 accept a prefix via `if ( indPref > ind0[iL] || isa==0 )`, abort via `else if ( indPref < ind0[iL] )` -> `BUG`, and backfill unused slots on lines 168-172.
- **False `BUG` exit (`c387642`, `>c\nGAc` = `3e 63 0a 47 41 63` at `--genomeSAindexNbases 4`):** sorted suffixes begin `AC$, C$, C$, GAC$, ...`. Suffix `0` (`AC$`) terminates at depth `2`, leaving `ind0[2]` at `-1`. When `GAC$` reaches depth `3`, `indPref > ind0[2]` fails against unsigned `-1`, `isa == 0` is false, and `indPref < ind0[2]` fires STAR's internal `BUG` exit (`104`), whereas `rustar` exits `0`.
- **Stray `SAiMarkN` bit (`c387659`, `>c\nT`):** when a suffix encounters `N` (or spacer) at depth `iL1` while `ind0[iL1]` is still `-1`, writing to `genomeSAindexStart[iL1] + ind0[iL1]` targets `genomeSAindexStart[iL1] - 1` — the final slot of depth `iL1 - 1` (the poly-`T` k-mer). On `c387659`, only `SAindex` differs, with 1-mer `T` carrying `SAiMarkN` in STAR and not in `rustar` (inspected with `evidence/cl/saidx.py`).

In `rustar` (`src/index/sa_index.rs` L378), `ind0_local: [Option<u64>; 32] = [None; 32]` avoids integer sentinels. Lines 408-424 skip `N`-marking whenever a level is `None` (though a comment there mistakenly states STAR never hits that state on real genomes), and lines 427-436 accept the first k-mer at each depth via `None => true`. Only tiny or synthetic references whose globally smallest suffix across both strands hits `N` or chromosome end within `genomeSAindexNbases` bases can trigger this. Any genome containing a poly-`A` or poly-`T` run of length `genomeSAindexNbases` followed by a valid base is immune.

## Sweeps and Patch Verification

Controlled experiments (`evidence/out/`, build conventions in [`../METHODS.md`](../METHODS.md)) confirm both branches:

- On stock binaries (`evidence/out/exp_e_fa1_STARref_rustarref.txt`), `GAC` and `GAc\n` abort with `BUG`; `AAAAGAC` and `AAAGAC` (where suffix `0` has 4 valid bases) succeed; `GACAAA` (smallest suffix `AAA$`) aborts with `BUG`; `GAc` succeeds at `--genomeSAindexNbases 2` and aborts at `3`. Single-base `T` and `A` set the spurious flag on 1-mer `T` in STAR alone, whereas `C`, `AAAAT`, and `AAAAC` match identically.
- Compiling `STAR_fix` with [`fix_star.diff`](fix_star.diff) (two guards in `genomeSAindexChunk`: skip `N`-marking while `ind0` is `-1`, and accept the first index recorded at any depth) renders `c387642` and `c387659` byte-identical to unpatched `rustar_ref` across every index file (`evidence/out/sig_rustar_ref_vs_STAR_fix.txt`). Against `rustar_p1`, hand cases `GAC`, `GACAAA`, `T`, `A`, and `NA` match too (`evidence/out/exp_e_fa1_STARfix_rustarP1.txt`). No code change is needed in `rustar` — only a note alongside `X1-3` in `DIVERGENCE.md` `3.1a`.

## Reproducing the Witness

Run `./run.sh` with both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs land in `out/star/` and `out/rustar/` within seconds.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR error exit, rustar ok |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR error exit, rustar ok |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR error exit, rustar ok |
| `STAR_fix2` | `rustar_ALL2` | same |

Build legend: `_ref` unmodified; `rustar_ALLRS` with the first 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 `rustar` patches; `STAR_fix2` with all 13 STAR patches. Comparisons skip logs/timings, `@PG`/`@CO`, `Log.final.out`'s `-nan%` line, mate order, and runs where both binaries fail.

Recorded `observed/run.log`:

```
star exit=104
rustar exit=0
differs: Log.out
```

## Files in This Directory

| Item | Description |
|---|---|
| `raw.fa` | Short FASTA input (`>c\nGAc`, cell `c387642`) |
| `run.sh` | Runs `genomeGenerate` with both tools and reports exit codes plus differing index files |
| `observed/` | Unpatched `run.log` and small outputs, plus `run_<STAR build>_<rustar build>.log` logs |
| `fix_star.diff` | Sentinel guards in `genomeSAindexChunk` for STAR 2.7.11b (`patch -p1`) |
| `case.bin` | Fuzz seed decoded into `raw.fa` |
| `evidence/` | `SAindex` decoder (`cl/saidx.py`) and experiment logs (`evidence/out/`) |
| `meta.json` | Structured witness facts |
