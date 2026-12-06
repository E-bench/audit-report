# FASTQ-09: Empty FASTQ Lines Vanish from STAR's Chunk Buffer

An empty line inside a FASTQ record silently disappears during chunk ingestion in `STAR 2.7.11b`, shifting every subsequent line upward by one slot. Depending on which line is blank, the C++ aligner either aborts on a misaligned header or consumes the next record's header as quality scores! Within the 119-witness formal baseline, the empty-sequence form matches `Y12-14` (`c387675`), whereas bundled witness `c387678` exposes a new empty-quality variant of the exact same buffer under-read. Fault rests with `STAR 2.7.11b` for reading one byte before the current line buffer, while `rustar-aligner` (`32fbbc1`) treats zero-length reads as valid records.

## Reproduction and Build Matrix

Run both aligners under default parameters via `./run.sh`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Outputs land in `out/star/` and `out/rustar/` within seconds. On bundled reproducer `c387678` (`raw.fq`), unmodified binaries record `observed/run.log`:

```text
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=0
rustar exit=1
--- Aligned.out.sam (STAR < > rustar)
--- SJ.out.tab (STAR < > rustar)
grep: out/rustar/SJ.out.tab: No such file or directory
```

Testing across the cumulative patch sets shows parity once the C++ fix set is applied:

| STAR Binary | `rustar` Binary | Outcome |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALLRS` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_ref` | `rustar_ALL2` | differs: exit: STAR ok, ok, rustar ok, error exit |
| `STAR_fix2` | `rustar_ALL2` | same (both exit with an error) |

Unmodified builds carry the `_ref` suffix; `rustar_ALLRS` incorporates the first 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 Rust patches, and `STAR_fix2` includes all 13 C++ patches. Harness comparisons omit log files, execution timings, SAM `@PG`/`@CO` lines, `-nan%` entries in `Log.final.out`, mate ordering, and artifacts produced when both executables error out.

## Buffer Under-Read Mechanism

Two analyzed reproducers in `../results/analysed_reproducers.tsv` have this defect as their primary cause (`c387675` and `c387678`, with zero secondary cells):

1. **Blank sequence row (`c387675`, minimal bytes `@ \n\n+\n\n@0\n...`):** `STAR` exits `104` reporting `wrong read ID line format ... Offending line for read # 2`, whereas `rustar-aligner` exits `0` and maps the second read.
2. **Missing quality row (`c387678`, minimal bytes `@\n\x14\x01\x00\x00GA]CT\n+\n\n@q2`):** `STAR` exits `0`, while `rustar-aligner` exits `1` with `failed to fill whole buffer`.

Inside `source/ReadAlignChunk_processChunks.cpp` (L284–296, `fastqReadOneLine`), reading a bare newline yields `gcount == 1` (`lenIn == 1`). Without checking `lenIn >= 2`, the code evaluates `arrIn[lenIn-2]`, indexing one byte prior to the current line—the previous newline (`< 33`). Thus `lenIn` resets to `0`. Nothing enters the chunk buffer. Under `c387675` (`Y12-14`), losing the sequence row shifts later lines upward until header validation aborts. On `c387678`, losing the quality row causes `readLoad` to treat the following chunk line—`@q2 2 N 0` (9 characters)—as quality scores for the 9-base read; because both strings measure 9 bytes, length checks pass and truncated record `@q2` goes completely unnoticed.

Meanwhile, `noodles-fastq` `0.23.0` (`src/io/reader/record.rs`, L12–29) accepts empty sequence and quality lines as a valid zero-length record, then raises `UnexpectedEof` (`failed to fill whole buffer`) at L84–91 and L93–106 when record 2 (`@q2`) ends before its `+` separator.

## Experimental Evidence and Patch Coverage

Targeted variations in `evidence/out/` (with build definitions in [`../METHODS.md`](../METHODS.md)) confirm every step of this chain:

- **Zero-length read probes (`fq17`, `fq17b`, `fq36`):** Placing an empty-sequence, empty-quality record either first or last aborts the C++ binary while the Rust port aligns the remaining read.
- **Co-occurring header blank in `c387675` (`fq43`):** Because `c387675` begins with `@ ` (trailing space before LF), [FASTQ-10](../FASTQ-10/) makes `STAR` read `+` as a second header token and report `wrong read ID line format`. Changing `@ ` to `@a` in `fq43` yields the classic `Y12-14` message (`quality string length is not equal to sequence length`), while `rustar` accepts both inputs.
- **Coincidental length match in `c387678` (`fq46`, `fq47`):** Lengthening `@q2` to `@q23` (`fq46`, turning chunk line `@q23 2 N 0` into 10 characters against a 9-base sequence) triggers STAR's quality-length error, and inserting a real 9-character quality string before `@q2` (`fq47`) also makes STAR fail. Although the internal chunk array was not dumped directly, those two probes prove STAR accepted `c387678` solely because the swallowed second header matched the first read's 9-byte length.
- **Patched behavior (`fix_star.diff`):** Guarding `arrIn[lenIn-2]` with `lenIn >= 2` retains empty lines inside the chunk. Under that patch, `fq43` and `fq17` halt with `short read sequence line: 0` and `c387678` halts with `quality string length is not equal to sequence length`, matching `rustar` with the [FASTQ-03](../FASTQ-03/) patches (`evidence/out/exp_e_fq4_STARfix_rustarP1.txt`, `evidence/out/sig_rustar_p1_vs_STAR_fix.txt`); `c387675` still stops at `wrong read ID line format` in STAR since [FASTQ-10](../FASTQ-10/) remains unpatched.

Adapter or quality trimmers run without a minimum-length cutoff frequently emit zero-length FASTQ records, causing `STAR` to fail with a misleading error while `rustar` tallies an unmapped read. Applying [`fix_star.diff`](fix_star.diff) (`patch -p1` on `STAR 2.7.11b`, shared with [FASTQ-02](../FASTQ-02/)) standalone across all 107 witnesses eliminates both `FASTQ-09` and [FASTQ-03](../FASTQ-03/), and [FASTQ-02](../FASTQ-02/)'s patch removes `FASTQ-09` as well (see [`../dedup/`](../dedup/)). On the Rust side, `FASTQ-03/fix_after_FASTQ-01.diff` rejects empty reads if error parity is preferred over counting them unmapped.

## Included Files

| File | Role |
|---|---|
| `annotation.gtf` | Gene annotation input |
| `genome.fa` | Reference genome FASTA |
| `raw.fq` | Fuzzed FASTQ reads (`c387678`) |
| `fix_star.diff` | C++ patch (`patch -p1` against `STAR 2.7.11b`) |
| `case.bin` | Binary fuzz witness decoded into input files |
| `run.sh` | Harness building both indexes and comparing alignment runs |
| `observed/` | Unmodified `run.log`, small outputs, and `run_<STAR build>_<rustar build>.log` traces |
| `evidence/` | Hand-crafted test logs and comparison tables |
| `meta.json` | Machine-readable witness summary |
