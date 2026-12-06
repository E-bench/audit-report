# GTF-09: Mixed-Strand Exons Within One Transcript Retained by `STAR` Yet Dropped From `rustar` Tables

When exon rows sharing one `transcript_id` carry conflicting `+` and `-` strand symbols, `STAR 2.7.11b` keeps the transcript under its first exon's strand while `rustar-aligner` (`32fbbc1`) purges it from transcriptome tables. Within the 119-witness formal baseline, both trigger and mechanism match `Y3-3` (case B, opposing strands), placing fault on the Rust port. Bundled directory witness `c387723` (`raw.gtf`, decoded from `case.bin` under default flags) also involves [GTF-02](../GTF-02/), [GTF-03](../GTF-03/), and [GTF-08](../GTF-08/).

## Minimal Trigger and Table-vs-Junction Split

Across `../results/analysed_reproducers.tsv`, `c387721` is the primary-cause cell for `GTF-09`, while `c387723` and `c387725` include it as a secondary contributor. Two exon rows in `c387721` form the minimal conflicting transcript:

```text
chr1	s	exon	9	76	.	-	.	transcript_id G5.t1
chr1	s	exon	97	5	.	+	.	transcript_id G5.t1
```

Encountering opposing strands on `G5.t1`, `src/quant/transcriptome.rs` (L277–293) logs `transcript G5.t1 has inconsistent chromosome/strand across exons — skipping`. All four Rust transcriptome tables then record zero transcripts, and `sjdbList.fromGTF.out.tab` stays empty. Yet `sjdbList.out.tab` still matches on `c387721` because `rustar`'s junction pass inserts the splice site anyway! Meanwhile, `STAR` (`source/GTF.cpp` L138–144 and `source/GTF_transcriptGeneSJ.cpp` L118–138) adopts the initial exon's strand without rejecting mixed-strand rows, outputting one two-exon transcript plus junction `chr1 77 96 - 1`.

## Diagnostic Probes and Port Verification

Targeted tests in `evidence/` (with build definitions in [`../METHODS.md`](../METHODS.md)) isolate the strand conflict:

- **Clean two-exon probe (`g14`):** Giving `T1` one `+` exon and one `-` exon leaves zero transcripts in `rustar` versus one transcript and junction `chr1 201-300` in `STAR`.
- **Ported GTF check (`v_gtf` / `p1`):** Equipping `rustar` with the ported C++ GTF logic and two `sjdb` patches yields byte-identical index files (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`) across every one of the 52 exit-`0` GTF cells (`evidence/out/sig_p1.txt`).
- **Practical relevance:** Trans-spliced transcripts or merged annotations with strand-flipped exons hit this path, as documented under `Y3-3`.

## Build Matrix and Local Reproduction

Execute `./run.sh` to run `genomeGenerate` with both binaries on `c387723`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs land in `out/star/` and `out/rustar/` within seconds. Unmodified builds produce `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: exonGeTrInfo.tab
differs: exonInfo.tab
differs: genomeParameters.txt
differs: Log.out
differs: sjdbInfo.txt
differs: sjdbList.fromGTF.out.tab
differs: sjdbList.out.tab
differs: transcriptInfo.tab
```

Patched Rust builds restore full agreement across all four configurations:

| C++ Binary | Rust Binary | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/exonGeTrInfo.tab` differs; `idx/exonInfo.tab` differs; `idx/sjdbInfo.txt` differs; `idx/sjdbList.fromGTF.out.tab` differs; `idx/sjdbList.out.tab` differs; 1 more files |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Unmodified builds carry `_ref`, `rustar_ALLRS` applies the initial 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Excluded from evaluation are runtime logs, wall-clock timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate ordering, and runs where both programs fail.

## Patch Details and Directory Manifest

Bundled [`fix.diff`](fix.diff) (`patch -p1` against `rustar 32fbbc1`) ports `GTF.cpp` and `GTF_transcriptGeneSJ.cpp` into `src/junction/star_gtf.rs` (hooked into `GenomeIndex::build_prep` and `generate_streaming` during `genomeGenerate`). Standalone across all 107 witnesses, [`fix.diff`](fix.diff) eliminates `GTF-09` together with [GTF-01](../GTF-01/)–[GTF-08](../GTF-08/) and [GTF-10](../GTF-10/)–[GTF-16](../GTF-16/), while the shared `fix.diff` in [GTF-01](../GTF-01/)–[GTF-08](../GTF-08/), [GTF-10](../GTF-10/)–[GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) resolves `GTF-09` as well ([`../dedup/`](../dedup/)).

| Path | Role |
|---|---|
| `genome.fa` | Reference genome sequence |
| `raw.gtf` | Fuzzed GTF input (`c387723`) |
| `fix.diff` | Rust GTF-port patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Binary fuzz testcase |
| `run.sh` | Harness building both indexes and comparing tables |
| `observed/` | Unmodified `run.log`, small output tables, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Probe logs and summary tables |
| `meta.json` | Machine-readable witness record |
