# ALN-30 — Preset Attribute Merging Enables intronMotif Filtering While Duplicate Tags Collapse

When `--outSAMattributes` begins with a preset keyword (`Standard`, `All`, or `None`) followed by extra tag names, STAR 2.7.11b honors only the first word and ignores the rest, whereas `rustar-aligner` (`32fbbc1`) unions every token into a bitset—causing `Standard XS` not only to emit `XS` tags, but also to switch on `--outSAMstrandField intronMotif` and alter spliced alignments. Conversely, when a tag name is repeated (`NH NH HI`), STAR emits duplicate tags in violation of the SAM specification while `rustar` deduplicates them cleanly.

Within the 119-witness formal baseline, both behaviors correspond to known entry `Y15-1`, with the alignment-changing cascade through `XS` newly established here. Attribution splits by form: on `Standard XS`, `rustar` diverges from STAR (though STAR silently dropping trailing arguments is questionable and user commands passing `--outSAMattributes Standard XS` on unstranded data with non-canonical unannotated junctions experience dropped or re-mapped reads); on repeated tags, STAR writes invalid SAM and `rustar`'s deduplicated output should be kept. Standalone testing of [`fix.diff`](fix.diff) on `32fbbc1` across all 107 witnesses ([`../dedup/`](../dedup/)) resolves the preset divergence.

## Observed Run & Build Matrix

Run [`run.sh`](run.sh) to build indices and execute witness `c154558`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Finishing in seconds, execution writes to `out/star/` and `out/rustar/`. Below is `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
1c1
< r0	0	ctg19	36	255	65M120N35M	*	0	0	GTATATTGGGAAAGTTTGATTCCCCTGCCGTATAGTGTTCATCGGCTCCGGAGCTTCAGCAGACTCGAAATTGGTATGCCGTTATCGCCTAGCACCCCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
---
> r0	0	ctg19	36	255	65M120N35M	*	0	0	GTATATTGGGAAAGTTTGATTCCCCTGCCGTATAGTGTTCATCGGCTCCGGAGCTTCAGCAGACTCGAAATTGGTATGCCGTTATCGCCTAGCACCCCAG	IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII
--- SJ.out.tab (STAR < > rustar)
```

| STAR Build | rustar Build | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: 1 record per side in `Aligned.out.sam` |
| `STAR_ref` | `rustar_ALLRS` | Identical |
| `STAR_ref` | `rustar_ALL2` | Identical |
| `STAR_fix2` | `rustar_ALL2` | Identical |

Unpatched binaries carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` includes all 13 STAR fixes. Excluded comparison fields—timings, `@PG`/`@CO`, mate order, `Log.final.out` `-nan%`, and dual-failure outputs—follow [`../METHODS.md`](../METHODS.md).

## Two Divergent Attribute Forms

Five reproducer cells (`cells.txt`, from `../results/analysed_reproducers.tsv`) fall into two `--outSAMattributes` patterns.

- **`--outSAMattributes Standard XS`** (`c154558`, `c338559`, and paired-end `c163040`): On `c154558`, `c338559`, and read `r1` of `c163040`, STAR emits `NH HI AS nM` while `rustar` appends `XS:A:+/-` on spliced records. On read `r0` of `c163040` (a pair inside a `GTT` repeat), STAR emits `76M` + `59M32N17M` (`NH:i:1`, `AS:i:142`, `nM:i:0`, non-canonical junction). Because `rustar` enables `intronMotif`, it drops that undefined-strand transcript and reports two fallback loci (`NH:i:2`): `76M` + `53M26N23M` (`AS:i:134`, `nM:i:8`, canonical `CT/AC` junction) plus `76M` + `59M17S` (`AS:i:133`), shifting `SJ.out.tab` as well.
- **`--outSAMattributes NH NH HI`** (`c158298` and `c341339`): STAR writes `NH:i:1 NH:i:1 HI:i:1`, whereas `rustar` writes `NH:i:1 HI:i:1`.

## Parser & Stitcher Trace

In STAR (`source/Parameters_samAttributes.cpp` L49-57), `outSAMattributes.at(0)` alone governs preset handling. When word `0` is `None`, `All`, or `Standard`, STAR populates the fixed tag list and never inspects subsequent tokens. Otherwise every word is appended in order, repeats included. At L172-178, encountering `XS` sets `outSAMstrandField.type=1` (`intronMotif`), a branch never reached under `Standard XS`. When `intronMotif` is active, `source/stitchWindowAligns.cpp` L133-135 discards any spliced transcript containing an unannotated junction of undefined strand.

Inside `rustar`, `src/params/sam.rs` L361-382 converts each token to a bitflag and accumulates `acc |= flag`, combining presets with trailing tags while collapsing repeats. Downstream in `src/params/mod.rs` L2135-2145, `out_sam_attributes.contains(XS)` sets `out_sam_strand_field = "intronMotif"`, engaging the stitcher's strand filter.

## Controlled Experiments & Remediation

Running with default attributes (`evidence/default_variant.txt`) produces zero differences on `c163040`, `c154558`, and `c338559`. Probing alternative lists on `c163040` (`evidence/extra.log`, `rustar_ref`) shows complete agreement under `Standard` alone, `XS` alone, and `NH HI AS nM XS`. In the latter two runs, STAR itself parses `XS`, enables `intronMotif`, and drops the non-canonical junction of `r0` identically to `rustar`. That confirms the ignored trailing word—not the strand filter—drives the `r0` discrepancy.

Ignoring trailing words whenever token `0` is `None`, `All`, or `Standard` forms [`fix.diff`](fix.diff). Alternatively, maintainers may retain and document `rustar`'s union behavior while continuing to avoid duplicate tags. Verified in build `known4`, `c154558`, `c338559`, and `c163040` (both reads, `SJ.out.tab`, and `Log.final.out`) match STAR completely. Repeated-tag cells `c158298` and `c341339` remain unchanged because `rustar` stores attributes as a flag set.

## Directory Contents

| Entry | Description |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF annotation and genome FASTA |
| `reads_1.fq` | Single-end FASTQ reads (mate 1) |
| `run.sh` | Builds indices, runs both tools, and prints exit codes and diffs |
| `observed/` | Unmodified `run.log` with small output files plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | Preset-parsing patch (`patch -p1` on `rustar` `32fbbc1`) |
| `case.bin`, `meta.json` | Raw fuzz seed and structured witness metadata for `c154558` |
| `evidence/` | `default_variant.txt` and `extra.log` |
