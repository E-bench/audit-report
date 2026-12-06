# SOLO-12 — Ambiguous `1MM_multi` Barcodes on Multi-Gene Reads Dropped by rustar Instead of Posterior Resolution

When `--soloMultiMappers` runs with a `1MM_multi*` barcode matching policy (including default `1MM_multi`), STAR 2.7.11b resolves multi-gene reads whose barcodes sit 1 mismatch away from multiple whitelist entries using Bayesian posterior weights, or counts rejected reads under `noTooManyWLmatches`. In `rustar-aligner` (`32fbbc1`), `MultiGeneRecord` stores no candidate barcodes. Ambiguous multi-gene reads vanish silently. Neither `UniqueAndMult-*.mtx`, `yesWLmatch`, nor `noTooManyWLmatches` records them.

Absent from the 119-witness formal baseline and `ROOT_CAUSES.md` (distinct from `Y6-4`, which concerns float summation order inside an existing posterior calculation), this missing code path explains the unattributed symptom noted in `rustar-aligner`'s `DIVERGENCE.md` section 5 (`"STARsolo GeneFull multi-mappers ... STAR counts one multi-gene read whose barcode needed 1MM_multi correction, and rustar-aligner drops it"`). Witness `c462338` (`--soloFeatures Gene GeneFull --soloMultiMappers PropUnique`, accounting for 1 of the 83 analyzed cases in `cells.txt` and `../results/analysed_reproducers.tsv`; note that in the broader multi-mapper batch unpatched runs can also differ via `Y4-1`) isolates the discrepancy cleanly. Built standalone on `32fbbc1 + ../patches/ALL-rustar.diff` and run across all 107 witnesses (see [`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes the difference completely.

## Reproduction and Observed `GeneFull` Diff

Execute `./run.sh` to build genome indices and compare outputs in `out/star/` and `out/rustar/`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

| STAR build | rustar build | Comparison outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `Solo.out/GeneFull/Features.stats`, `Summary.csv`, `raw/UniqueAndMult-PropUnique.mtx` |
| `STAR_ref` | `rustar_ALLRS` | differs: `Solo.out/GeneFull/Features.stats`, `Summary.csv`, `raw/UniqueAndMult-PropUnique.mtx` |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Build suffixes (documented in [`../METHODS.md`](../METHODS.md)): `_ref` stock; `rustar_ALLRS` with the first 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 rustar patches; `STAR_fix2` with all 13 STAR fixes (logs, `@PG`/`@CO`, `-nan%` in `Log.final.out`, mate ordering, and dual failures omitted).

`observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
diff -r out/star/Solo.out/GeneFull/Features.stats out/rustar/Solo.out/GeneFull/Features.stats
7c7
<                                         yesWLmatch              1
---
>                                         yesWLmatch              0
diff -r out/star/Solo.out/GeneFull/raw/UniqueAndMult-PropUnique.mtx out/rustar/Solo.out/GeneFull/raw/UniqueAndMult-PropUnique.mtx
3,5c3
< 26 12 2
< 8 5 0.5
< 10 5 0.5
---
> 26 12 0
diff -r out/star/Solo.out/GeneFull/Summary.csv out/rustar/Solo.out/GeneFull/Summary.csv
8c8
< Reads Mapped to GeneFull: Unique+Multiple GeneFull,0.5
---
> Reads Mapped to GeneFull: Unique+Multiple GeneFull,0
```

## Candidate Barcode Handling in Both Codebases

Inside `c462338`, read `r0` carries sequence `GAAGGCCGCCATGCTT`—one substitution away from both `GAAGGGCGCCATGCTT` and `GAAGGACGCCATGCTT`—while aligning across seven genomic loci spanning two `GeneFull` features (rows 8 and 10). Read `r1` carries `GAAGGGCGCCATGCTT` as an exact whitelist match, giving `GAAGGGCGCCATGCTT` winning posterior probability for `r0` (cell 5). Consequently, STAR writes `8 5 0.5` and `10 5 0.5`, `yesWLmatch 1`, and `Reads Mapped to GeneFull: Unique+Multiple GeneFull,0.5`; `rustar-aligner` writes zero entries and `0` for both statistics.

Comparing record ingestion shows why `r0` disappears in `rustar-aligner`:

- STAR's `source/SoloReadFeature_record.cpp` (L105–114, L239–243 `outputReadCB`) serializes multi-gene reads with `cbMatch` and `cbMatchString`, one record per candidate gene. During collation in `source/SoloReadFeature_inputRecords.cpp` (L68–107), `cbmatch > 1` selects the candidate passing `pmax >= cbMinP * ptot` or increments `noTooManyWLmatches` (L104–106, tallied once per read at L116–117). Accepted multi-gene reads increment `nReadPerCBmulti1` (L121–127), which feeds `yesWLmatch` (`SoloFeature_countCBgeneUMI.cpp` L55, `SoloFeature_collapseUMIall.cpp` L25).
- In `rustar-aligner`'s `src/solo/mod.rs` (L2086–2100 at `32fbbc1`; L2102–2116 with `ALL-rustar.diff`), the `GeneAssignment::Ambiguous` branch of `process_read` pushes a `MultiGeneRecord` (`mod.rs` L1204–1211) only when `if let Some(cb) = cb_resolved` holds. Because `cb_resolved` is `None` for `CbMatch::Multi`—and `MultiGeneRecord` lacks a `candidates` vector unlike `SoloMultiRecord` for unique-gene reads—the read is neither resolved nor counted in `noTooManyWLmatches`.

## Controlled Variants (`cP4a`–`cP4g`) and Fix

Seven variants in `evidence/experiment_inputs.tgz` (`sum_xa0.txt`, `sum_xallp8.txt`) test accepted and rejected posteriors alike:

| Variant | Modification | STAR | `rustar_ALLRS` | `rustar` + `SOLO-09`..`16` |
|---|---|---|---|---|
| `cP4a` | `c462338` (`PropUnique`, `1MM_multi`) | two `0.5` entries; `yesWLmatch 1` | no entry; `yesWLmatch 0` | matches STAR |
| `cP4b` | Give `r0` an exact barcode | two `0.5` entries | same | same |
| `cP4c` | Remove `r1` (zero exact reads for both candidates) | no entry; `noTooManyWLmatches 1` | no entry; `noTooManyWLmatches 0` | matches STAR |
| `cP4d` | `--soloCBmatchWLtype 1MM` | no entry (rejected upstream) | same | same |
| `cP4e` | `--soloCBmatchWLtype 1MM_multi_pseudocounts` (posterior `2/3 < 0.975`) | no entry; `noTooManyWLmatches 1` | no entry; `noTooManyWLmatches 0` | matches STAR |
| `cP4f` | Add exact read for second candidate too (posterior `1/2`) | no entry; `noTooManyWLmatches 1` | no entry; `noTooManyWLmatches 0` | matches STAR |
| `cP4g` | `Uniform` instead of `PropUnique` | two `0.5` entries | no entry | matches STAR |

Whenever the posterior rejects `r0` (`cP4c`, `cP4e`, `cP4f`), matrices agree and only `noTooManyWLmatches` in `Features.stats` and `Summary.csv` differs. Patch [`fix.diff`](fix.diff) adds `candidates` to `MultiGeneRecord`, captures `CbMatch::Multi` multi-gene reads in `process_read`, resolves them via `resolve_multi_cb` inside `write_gene_matrix`, and counts rejected reads in `noTooManyWLmatches`. Though small in read count, this case surfaces routinely on real `--soloMultiMappers` datasets, as `rustar-aligner`'s own parity suite demonstrated.

## Directory Contents

| Path | Role |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF and genome FASTA |
| `barcode.fq`, `cdna.fq`, `whitelist.txt` | Barcode/UMI reads, cDNA reads, and whitelist |
| `run.sh` | Automated runner |
| `observed/` | Baseline `run.log`, small output files, and patched logs |
| `fix.diff` | Patch for `rustar-aligner` `32fbbc1` atop `../patches/ALL-rustar.diff` (`patch -p1`) |
| `case.bin` | Binary fuzz seed (`c462338`) |
| `evidence/` | Variant archive (`experiment_inputs.tgz`) and cluster logs |
| `meta.json` | Structured metadata |
