# ALN-29 — Missing Mate-Index and Mapping-Status Suffixes in Unmapped.out.mate* Headers

Under `--outReadsUnmapped Fastx`, STAR 2.7.11b appends `" <mate>:N: "` (plus a paired-end mapping-status token such as `00`) to every FASTQ header in `Unmapped.out.mate1` and `Unmapped.out.mate2`, whereas `rustar-aligner` (`32fbbc1`) writes `@<name>` alone. Matching known entry `Y5-7` in the 119-witness formal baseline, this output-formatting discrepancy originates in `rustar`.

Pipelines that pair unmapped FASTQ records by the first whitespace-delimited token are unaffected, while downstream scripts that inspect the trailing mate-status digits (`00`, `01`, or `10`) to classify or re-map reads fail to parse `rustar`'s headers. Built standalone on `32fbbc1` and evaluated across all 107 witnesses ([`../dedup/`](../dedup/)), [`fix.diff`](fix.diff) removes the witness diff.

## Header Format Divergence

Three reproducer cells (`cells.txt`, from `../results/analysed_reproducers.tsv`) exercise `--outReadsUnmapped Fastx` on genuinely unmapped reads. Nucleotide sequences and Phred quality lines agree across all three cells; only header lines differ:

| Cell IDs | Output File | STAR Header | rustar Header |
|---|---|---|---|
| `c215508`, `c386511` (single-end) | `Unmapped.out.mate1` | `@r0 0:N: ` (with trailing space) | `@r0` |
| `c223497` (paired-end) | `Unmapped.out.mate1` / `mate2` | `@r0 0:N:  00` / `@r0 1:N:  00` | `@r0` / `@r0` |

Three other `outReadsUnmapped` cells encountered during triage (`c209483`, `c382835`, `c217472`) were actually `ALN-01` instances: STAR aligned the read while unpatched `rustar` left it unmapped in `Unmapped.out.mate*`. Once `ALN-01` is patched, both aligners map those reads.

In STAR (`source/ReadAlign_outputAlignments.cpp` L259-273), the unmapped FASTQ writer prints `readNameMates[im] <<" "<<im<<":"<< readFilter <<": "<< readNameExtra[im]`, followed on paired-end runs by `<<" "<< int(mateMapped[0]) << int(mateMapped[1])`. Conversely, `src/io/fastq.rs` L27-32 (`write_record`) in `rustar` emits `@` plus `name`, using bare identifiers gathered without suffixes at `src/lib.rs` L2017-2024 and L2233-2239 (single-end) as well as L3645-3657 and L3971-3977 (paired-end).

## Patch Results & Remaining Scope

Appending ` <mate>:N: `—and, for pairs, the two mate-mapped digits derived from the half-mapped state—forms [`fix.diff`](fix.diff). Verified in build `known4`, `Unmapped.out.mate*` outputs on `c215508`, `c386511`, and `c223497` become byte-identical to STAR, leaving only the `Y10-2` `-nan%` line in `Log.final.out`.

Two scope limits apply to [`fix.diff`](fix.diff). Because `rustar` discards original FASTQ header comments and Illumina filter flags during read loading (`Y5-1`), the patch hardcodes `N` for the filter flag and omits `readNameExtra`; inputs carrying `1:Y:` headers or trailing comments still require addressing `Y5-1`. Half-mapped pairs (status `10` or `01`) were also absent from the three cells, leaving that branch untested.

## Build Matrix & Witness Execution

Invoke [`run.sh`](run.sh) to build indices and run witness `c386511`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` receive the outputs.

| STAR Binary | rustar Binary | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | Differs: `Unmapped.out.mate1` differs |
| `STAR_ref` | `rustar_ALLRS` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_ref` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |
| `STAR_fix2` | `rustar_ALL2` | Identical apart from the `-nan%` line in `Log.final.out` (`Y10-2`) |

Unmodified upstream binaries carry `_ref`, `rustar_ALLRS` applies the first 43 fixes (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust fixes, and `STAR_fix2` applies all 13 C++ fixes. Ignored diff items—timings, `@PG`/`@CO`, mate record order, `Log.final.out` `-nan%`, and dual-failure outputs—follow [`../METHODS.md`](../METHODS.md).

Transcript in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

| Artifact | Contents |
|---|---|
| `annotation.gtf`, `genome.fa` | Reference GTF annotation and genome FASTA |
| `reads_1.fq` | Single-end FASTQ reads (mate 1) |
| `run.sh` | Index-and-align runner printing exit codes and diffs |
| `observed/` | `run.log` and small output files from `_ref`, plus `run_<STAR build>_<rustar build>.log` |
| `fix.diff` | Unmapped FASTQ header patch (`patch -p1` on `rustar` `32fbbc1`) |
| `case.bin`, `meta.json` | Raw fuzz seed and structured metadata for `c386511` |
| `evidence/` | Supporting analysis directory |
