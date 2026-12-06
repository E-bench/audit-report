# FASTQ-05 — Out-of-Range FASTQ Quality Bytes (`< '!'` or `> '~'`) Copied Verbatim by STAR vs. Clamped to `'!'` or Rejected in `rustar`

Quality bytes outside printable SAM range `'!'..'~'` (`33..=126`) pass straight through STAR 2.7.11b untouched — corrupting SAM column structure whenever spaces or `TAB`s appear — whereas `rustar-aligner` (`32fbbc1`) saturates bytes below `33` to `'!'` (Phred `0`) and aborts (`exit=1`, `Error: I/O error: invalid input parameter`) mid-line on bytes above `126`. Newly cataloged outside the 119-witness formal baseline (absent from `DATAPOINTS.md` and `rustar`'s `DIVERGENCE.md`), this represents a strictness split on damaged FASTQ inputs. No patch was written.

## Reproduction and Observed Matrix

Invoke `./run.sh` with both binaries:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Results populate `out/star/` and `out/rustar/` in seconds.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_fix2` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |

Build key: `_ref` unmodified; `rustar_ALLRS` carries the initial 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` carries all 67 `rustar` patches; `STAR_fix2` carries all 13 STAR patches. Omitted from diffing: logs/timings, `@PG`/`@CO`, `Log.final.out`'s `-nan%` line, mate order, and runs where both binaries fail (methodology in [`../METHODS.md`](../METHODS.md)).

Output in `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=1
--- Aligned.out.sam (STAR < > rustar)
grep: out/star/Aligned.out.sam: binary file matches
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

## Phred Conversion vs. Raw Byte Output

During FASTQ loading, STAR reads `Qual` via `getline(Qual, ...)` (`source/readLoad.cpp` L64) and streams `Qual0` directly into `Aligned.out.sam` (`source/ReadAlign_outputTranscriptSAM.cpp` L43 and L198-202) without interpreting quality values.

In `rustar`, `fastq_qual_to_phred` (`src/io/sam.rs` L1466-1468) computes `b.saturating_sub(33)` to construct `QualityScores` (L1596-1605), which `noodles-sam` `0.90.0` (`src/io/writer/record/quality_scores.rs` L20-29) validates against `score <= b'~' - b'!'` (`93`). Bytes `< 33` saturate to Phred `0` and print as `'!'`; bytes `> 126` yield Phred `> 93`, raising `io::ErrorKind::InvalidInput` halfway through writing the SAM record.

Only corrupted FASTQ files hit this path — legacy Phred+64 encodings stay inside `64..=126` (`--readQualityScoreBase` is tracked separately under `Y15-2`). Documenting the divergence suffices; if exact byte parity is desired, `rustar` would have to bypass `noodles` quality serialization, whereas keeping strict validation would benefit from an upfront input check that names the malformed read instead of emitting `invalid input parameter`.

## Cells and Hand Variations

Three primary cells (`c387668`, `c387671`, and `c387682` decoded here from `case.bin`) and four secondary cells (`c387667 c387669 c387670 c387685`) appear in `../results/analysed_reproducers.tsv` (`evidence/out/`):

- With space (`0x20`, `c387668` and `c387669`), `QUAL` prints as `IIIIIIII1 12 12 12III...` in STAR versus `IIIIIIII1!12!12!12III...` in `rustar` (`c387668`).
- Whenever horizontal `TAB` (`0x09`, `c387670` and `c387671`) appears, an unescaped `TAB` inside STAR's `QUAL` column shifts subsequent SAM fields so `rustar`'s tags appear as extra optional tags.
- Upon encountering high byte `0xB6` (`c387682`), `rustar` exits `1` with `Error: I/O error: invalid input parameter`.
- Controlled hand tests (`evidence/out/exp_e_fq1_STARref_rustarref.txt`) confirm each boundary: `fq09b` (space) and `fq10` (`TAB`) emit `!` in `rustar` vs raw bytes in STAR, while `fq11` (`0x7F`) and `fq12` (`0xB6`) abort `rustar` with `invalid input parameter`.
- Once [FASTQ-01](../FASTQ-01/) and [FASTQ-03](../FASTQ-03/) are patched, cell `c387685` (containing quality bytes `0xAC, 0xB5, 0xB7, 0xB0`) reaches this same writer error.

## Witness Files

| Entry | Contents |
|---|---|
| `annotation.gtf` | Reference annotation |
| `genome.fa` | Reference FASTA |
| `raw.fq` | Fuzzed FASTQ carrying quality byte `0xB6` (`c387682`) |
| `run.sh` | Indexes with both tools, aligns `raw.fq`, and reports exit codes and diffs |
| `observed/` | Unpatched `run.log` and small outputs, plus `run_<STAR build>_<rustar build>.log` logs |
| `case.bin` | Binary fuzz input decoded into the files above |
| `evidence/` | Hand-variation logs (`evidence/out/`) |
| `meta.json` | Machine-readable metadata (no patch file written) |
