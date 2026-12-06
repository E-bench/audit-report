# FASTQ-01 — Trailing Control, Space, or High-Bit Byte (`< 33` as Signed `char`) Stripped by STAR Yet Retained as `3'` `N` by `rustar`

At the end of every FASTQ sequence and quality line, STAR 2.7.11b strips one trailing byte whose signed `char` value sits below `33` — covering `0x00..0x20` (control characters and space) as well as `0x80..0xFF`. Unmodified `rustar-aligner` (`32fbbc1`, backed by `noodles-fastq` `0.23.0`) removes only `LF` and at most one `CR`, keeping that final byte as an extra `3'` `N` base (`4`). Newly identified outside the 119-witness formal baseline (absent from `DATAPOINTS.md` and `rustar`'s `DIVERGENCE.md`), this split is deliberate in STAR (`"remove control char at the end"`). `rustar` lacks that trim.

Although [`fix.diff`](fix.diff) (`patch -p1` on `rustar` `32fbbc1`) ports that trailing-byte strip, building [`fix.diff`](fix.diff) standalone across all 107 campaign witnesses does not clear this witness's harness diff on `raw.fq` (`case.bin` = `c387677`, `@\n\x00\n+\n1`). Trimming `\x00` leaves an empty read, so STAR aborts (`short read sequence line: 0`) whereas `rustar` rejects empty sequences only once paired with later validation patches (`rustar_ALLRS`; see [`../dedup/`](../dedup/)).

## Code Comparison and Downstream Symptoms

In STAR (`source/ReadAlignChunk_processChunks.cpp` L284-296), `fastqReadOneLine` executes `if ( int(arrIn[lenIn-2]) < 33 ) --lenIn;` on both the sequence line (L148) and the quality line (L155). Signed `char` casts make `0x80..0xFF` negative, trimming them too. Conversely, `noodles-fastq` `0.23.0` (`src/io/reader/record.rs` L31-50) trims only `\n` and `\r\n`, after which `rustar` (`src/io/fastq.rs` L211 and L223-224) maps non-ACGT bytes via `encode_base` to `4` (`N`) and copies quality bytes untouched.

Ten primary cells (`c387660 c387661 c387662 c387663 c387664 c387666 c387667 c387673 c387677 c387685` in `../results/analysed_reproducers.tsv`, zero secondary cells; methodology in [`../METHODS.md`](../METHODS.md)) stem from this 1-bp length shift. Minimal byte patterns include `...ATTC\x00\n` (`43 00 0a`, `c387660-667/673`), `@\n\x00\n+\n1` (`40 0a 00 0a 2b 0a 31`, `c387677`), and `\xb5\xb8\xbe\xb8\n` (`c387685`):

- `Average input read length` rises from `60` in STAR to `61` in `rustar`, changing `c387666`'s CIGAR from `7S20M10499N33M` to `7S20M10499N33M1S`.
- Across `c387660-663`, `c387667`, and `c387673`, nudging read length from `60` to `61` pushes `0.66 * length` score/length cutoffs high enough that reads mapped by STAR fail as `too short` in `rustar`.
- When `c387677` loses its sole `\x00` byte, sequence length drops to `0`; STAR exits `104` (`short read sequence line: 0`) while `rustar` continues.
- For `c387685`, trimming the sequence's trailing high byte in STAR equalizes lengths, whereas `rustar` panics because quality is one byte shorter than sequence ([FASTQ-03](../FASTQ-03/)).

Real-world triggers include hand-edited or exported FASTQ lines ending in a trailing space or `TAB`, or `NUL`-padded records. Standard `CRLF` files lose `CR` on sequence and quality lines in both tools (though STAR fails earlier on the header's `CR`, `Y12-13`).

## Experimental Breakdown

Logs in `evidence/out/` trace how [`fix.diff`](fix.diff) interacts with co-occurring FASTQ quirks:

- Hand-crafted inputs (`evidence/out/exp_e_fq1_*`) isolate each byte class. Specifically, `fq04` (trailing space on sequence and quality) gives STAR `60M` vs `rustar` `60M1S` ending in `N` / `!`, `fq03` (trailing `NUL` on sequence, 60 qualities) and `fq20` (trailing `0xB8` on sequence) map in STAR and panic in `rustar`, and `fq22` (`@\n\0\n+\n1`) makes STAR fail with `short read sequence line: 0`.
- Notice why `c387660-664`, `c387666`, `c387667`, and `c387673` succeeded in STAR at all: their quality lines carry one extra byte with no trailing newline, which [FASTQ-02](../FASTQ-02/) overwrites. Two STAR quirks balanced each other. Removing the trailing `NUL` and extra quality byte while assigning a plain ASCII read name (`evidence/out/exp_e_fq2_cell_variants.txt`) makes coordinates and CIGAR strings match (`c387666`: both `7S20M10499N33M`), leaving only `FASTQ-04`/`R11`/`R12`/`R16`.
- Building `v_strip` ([`fix.diff`](fix.diff) alone — dropping one trailing `(b as i8) < 33` byte from sequence and quality, which is not exact if `< 33` precedes `CR LF`) restores 60-bp reads in `rustar`. Masked secondary causes then surface: `c387660-663`, `c387667`, and `c387673` map and halt in the SAM writer on read names ([FASTQ-04](../FASTQ-04/)), `c387666` stops on its 61st quality byte ([FASTQ-02](../FASTQ-02/)/`R9`), `c387664` differs only via `ALN-06`, and `c387685` halts on quality bytes ([FASTQ-05](../FASTQ-05/)).
- Pairing `rustar` `p1` (strip + length check) against `STAR_fix` (with the [FASTQ-02](../FASTQ-02/) patch) makes `c387660-664`, `c387666`, `c387667`, `c387673`, and `c387677` exit with matching input errors in both tools (`evidence/out/sig_rustar_p1_vs_STAR_fix.txt`).

## Reproducing the Witness

Run `./run.sh` with paths to both aligners:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Within seconds, outputs appear in `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: exit: STAR ok, error exit, rustar ok, ok |
| `STAR_ref` | `rustar_ALLRS` | same (both exit with an error) |
| `STAR_ref` | `rustar_ALL2` | same (both exit with an error) |
| `STAR_fix2` | `rustar_ALL2` | same (both exit with an error) |

Builds: `_ref` unmodified; `rustar_ALLRS` with the first 43 patches (`../patches/ALL-rustar.diff`); `rustar_ALL2` with all 67 `rustar` patches; `STAR_fix2` with all 13 STAR patches. Omitted from comparison: logs/timings, `@PG`/`@CO`, `Log.final.out`'s `-nan%` line, mate order, and runs where both programs fail.

Recorded `observed/run.log`:

```
star genomeGenerate exit=0
rustar genomeGenerate exit=0
star exit=104
rustar exit=0
--- Aligned.out.sam (STAR < > rustar)
```

## Directory Inventory

| File | Purpose |
|---|---|
| `annotation.gtf` | Gene annotation |
| `genome.fa` | Reference FASTA |
| `raw.fq` | Fuzzed FASTQ input (`c387677`) |
| `run.sh` | Indexes with both tools, aligns `raw.fq`, and prints exit codes plus diffs |
| `observed/` | Unpatched `run.log` and small output files, plus `run_<STAR build>_<rustar build>.log` logs |
| `fix.diff` | Trailing `(b as i8) < 33` strip patch for `rustar` `32fbbc1` (`patch -p1`) |
| `case.bin` | Fuzz seed decoded into the inputs above |
| `evidence/` | Hand-variant and cell-variant experiment logs (`evidence/out/`) |
| `meta.json` | Machine-readable witness record |
