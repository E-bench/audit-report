# GTF-15: Out-of-Chromosome Exon Start Causes `STAR` Out-of-Bounds Reads (`SIGSEGV`) and `rustar` Slice Panics

An exon whose end coordinate falls inside its chromosome while its start coordinate lies beyond the chromosome—or parses from a negative number—creates a splice junction extending outside the genome buffer. Absent from the 119-witness formal baseline, `DATAPOINTS.md`, and `rustar`'s `DIVERGENCE.md`, this dual defect crashes or corrupts both tools: `STAR 2.7.11b` performs out-of-bounds memory reads (`SIGSEGV` or a silently corrupted index), while `rustar-aligner` (`32fbbc1`) panics at `src/junction/sjdb_insert.rs:234`. Bundled witness `c387696` (`raw.gtf`, decoded from `case.bin` under default flags) also involves [GTF-02](../GTF-02/), [GTF-05](../GTF-05/), [GTF-08](../GTF-08/), and [GTF-10](../GTF-10/).

## Minimal Triggers and Dual Crash Mechanics

Five reproducers in `../results/analysed_reproducers.tsv` trace primarily to `GTF-15` (`c387696`, `c387698`, `c387699`, `c387700`, `c387701`), and one additional cell (`c387712`) includes it as a secondary factor. Two minimal inputs showcase both coordinate shapes:

- **Huge start (`c387700`):** `chr1\tf\texon\t11111118\t3\t.\t-\t.\ttranscript_id G1.t1` paired with `chr1\tf\texon\t6\t1\t\t-\t\te; transcript_id G1.t1`.
- **Negative start (`c387701`):** `chr1\tf\texon\t-6\t1.\t\"; transcript_id\"G1.t1`, where unsigned extraction reads `-6` as $2^{64}-6$.

Because `source/GTF.cpp` (L84–90) checks only whether `ex2` exceeds chromosome length, any exon with a valid end passes `STAR`'s sole range filter regardless of `ex1`. Consequently, the intron preceding that exon ends near `ex1`—far outside the genome! Two C++ out-of-bounds reads follow:

1. In `source/GTF_transcriptGeneSJ.cpp` L122 (and L149), `genome.chrBin[exonLoci[iex][exS] >> gChrBinNbits]` indexes past `chrBin`. When `start` is $2^{64}-7$ (`c387701`), that address is unmapped and `STAR` dies with `SIGSEGV` before writing `sjdbList.fromGTF.out.tab`.
2. Whenever `chrBin` happens to hit mapped memory (`c387698`, `c387699`, `c387700`), `STAR` writes `sjdbList.fromGTF.out.tab` (with junctions `chr1 2 9999998`, `chr1 3 11111118`, `chr1 2 11111117`) and then dies with `SIGSEGV` inside `source/sjdbPrepare.cpp` (L37–47) when reading `G[sjdbE[ii]-1]` / `G[sjdbE[ii]]` roughly 10 MB past the genome buffer.

On the Rust side, `src/junction/gtf.rs` (L225–256) performs no chromosome bounds checks. Whether building the same junction (`c387700`) or mapping an unknown-contig exon onto `chr1` (`c387696`: `1\t\texon\t1018550\t3`, see [GTF-10](../GTF-10/) / `R18`), `prepare_junction` (L338, called from `src/index/mod.rs` L340–352) invokes `compute_shifts` in `src/junction/sjdb_insert.rs` (L226–239). Indexing `forward[ei - jj_l as usize]` at L234:17 with `ei > n_genome_real` panics with `index out of bounds` (whereas `STAR` exits `0` on `c387696` because it drops that exon and builds zero junctions).

## Sanitizer, Debugger, and Probe Diagnostics

Memory tools and hand-built probes in `evidence/` (build notation in [`../METHODS.md`](../METHODS.md)) pin down every fault address:

- **AddressSanitizer (`STAR_asan`, `evidence/out/asan/c387698.log`..`c387701.log`):** All four cells report their first invalid read inside `GTF::transcriptGeneSJ` at `GTF_transcriptGeneSJ.cpp:122:29`; `c387701` faults on an unmapped address right there.
- **Debugger and Valgrind (`evidence/out/gdb2_star_ref.txt`, `evidence/out/gdb_star_ref.txt`):** With ASLR enabled under `gdb`, `c387698` and `c387699` segfault inside `sjdbPrepare` at `movzbl -0x1(%rcx,%rsi,1)` (`G[sjdbE-1]`, called from `sjdbInsertJunctions`), while `c387701` segfaults in `GTF::transcriptGeneSJ`. Valgrind on `c387698` logs an 8-byte invalid read in `GTF::transcriptGeneSJ` followed by a fatal 1-byte read in `sjdbPrepare`.
- **ASLR sensitivity:** Disabling ASLR inside `gdb` (`evidence/out/gdb_star_ref.txt`) allowed `STAR_ref` to finish `c387698`, `c387699`, and `c387700` without crashing, whereas six normal runs of `c387698` crashed all six times.
- **Padding corruption (`g13`, `g13c`):** Exon `9999999–500` (`g13c`) triggers `STAR` `SIGSEGV` and `rustar` panic at `:234`. Closer to the 12,000-bp `chr1` boundary, exon `20000–500` (`g13`) crashes neither binary: both insert junction `chr1 401-19999` into the post-`chr1` padding bytes, so `STAR` exits `0` with a silently corrupted index!
- **Bounds patch (`v_bounds`):** Applying `fix.diff` ahead of `prepare_junction` turns the `c387696` and `c387700` panics into clean error `genome index error: splice junction ... lies outside the genome`. Combined with the GTF port, `c387696` matches `STAR` and `c387698`–`c387701` exit with a GTF error.

## Build Matrix and Harness Run

Execute `./run.sh` on bundled witness `c387696`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, `out/star/` and `out/rustar/` are populated. Unmodified builds produce `observed/run.log`:

```text
star exit=0
rustar exit=101
differs: chrLength.txt
differs: chrNameLength.txt
differs: chrName.txt
differs: chrStart.txt
differs: exonGeTrInfo.tab
differs: exonInfo.tab
differs: geneInfo.tab
differs: Genome
differs: genomeParameters.txt
differs: Log.out
differs: SA
differs: SAindex
differs: sjdbInfo.txt
differs: sjdbList.fromGTF.out.tab
differs: sjdbList.out.tab
differs: transcriptInfo.tab
```

Cumulative Rust patches resolve the witness mismatch:

| C++ Binary | Rust Binary | Result on `c387696` |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, rustar error exit |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Unmodified builds carry `_ref`, `rustar_ALLRS` applies the initial 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Diffing omits logs, timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate ordering, and runs where both programs fail.

## Patch Behavior and Workspace Files

Although triggered only by malformed coordinates (`start > end` past the contig end, or negative `start`), crashing or silently indexing genome padding warrants guards on both sides. For `STAR`, exon rows with `ex1 > chrLength`, `ex1 == 0`, or `ex1 > ex2` should be skipped. On the Rust side, bundled [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`) validates genome bounds on every splice junction—including `--sjdbFileChrStartEnd`. Built standalone on `32fbbc1` across all 107 witnesses, [`fix.diff`](fix.diff) converts the panic into a clean error and therefore **does not** remove `c387696`'s exit-status difference by itself; instead, the GTF-port `fix.diff` from [GTF-01](../GTF-01/)–[GTF-14](../GTF-14/) and [GTF-16](../GTF-16/) removes `GTF-15`'s witness difference on `c387696` (see [`../dedup/`](../dedup/)).

| Path | Description |
|---|---|
| `genome.fa` | Reference FASTA |
| `raw.gtf` | Fuzzed GTF input (`c387696`) |
| `fix.diff` | Rust junction-bounds guard (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz input |
| `run.sh` | Harness running `genomeGenerate` on both tools |
| `observed/` | Unmodified `run.log`, small output files, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | ASAN, `gdb`, Valgrind, and probe logs |
| `meta.json` | Structured witness metadata |
