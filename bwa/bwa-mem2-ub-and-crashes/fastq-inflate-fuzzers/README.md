# Differential Stream Fuzzers for FASTQ Parsing and DEFLATE Decompression

Replacing `kseq_read` and single-threaded `zlib` with an in-buffer zero-copy FASTQ scanner (`src/fastq_fast.h`), pipelined I/O workers, and `libdeflate`-based gzip/BGZF decompression demands strict equivalence proofs. Clean sequencing files are easy. Truncated tails, embedded `NUL` bytes, and batch-straddling corruptions are where fast parsers diverge. Four staged harnesses in this directory test those exact boundaries.

## 1. In-Buffer FASTQ Scanner vs `kseq_read` (`fastq_fast_diff.cpp`)

Inside `src/fastq_fast.h`, `fastq_view` locates newlines with `memchr` and scans header whitespace using SSE2 masks directly over the `kstream` buffer. Whenever a complete four-line FASTQ record sits inside the current window, `fastq_view` returns zero-copy slices in place. If a record crosses a buffer refill, starts with `>` (FASTA), contains `NUL` bytes, mismatches sequence and quality lengths, or breaks header rules, `fastq_view` returns `false` without moving `ks->f->begin`. At that point, `kseq_read` resumes from the exact same byte.

Harness [`fastq_fast_diff.cpp`](fastq_fast_diff.cpp) checks that handoff over complete multi-record streams:

- **During stream synthesis,** `make_stream` mixes valid records with targeted corruptions: `/1` and `/2` suffixes, optional comments, `\r\n` vs `\n` line endings, FASTA lines, embedded `\0`/`\v`/`\f` bytes, unequal quality lengths, blank lines, bit flips, and truncated EOFs.
- **Across four refill modes,** `source_read` delivers identical streams in full buffers, random `[1..length]` slices, `[1..300]` byte chunks, or alternating `1..40` byte micro-reads under randomized `ks->strict` and `copy_comment` settings.
- **For equivalence checking,** each stream runs once through `kseq_read` alone and once alternating `fastq_view` with `kseq_read` fallbacks. Every accepted record must match `kseq_read`'s trimmed fields and leave `ks->f->begin` at the identical stream offset.

Run 20,000 multi-record streams by default, or pass an explicit count and seed:

```sh
./fastq_fast_diff 50000 1
```

## 2. Vendored DEFLATE / BGZF Decoder vs `zlib` (`inflate_diff.cpp`)

Stock `libdeflate` accepts several non-canonical RFC 1951 bitstreams that `zlib` rejects. Consequently, linking unmodified `libdeflate` would silently accept damaged `.fq.gz` inputs where stock `bwa-mem2` stops with `[gzread]`. Instead, NuBWA vendors a modified decoder (`ext/libdeflate-inflate`, called via `nubwa_inflate`) that accepts only streams `zlib` accepts; rejected blocks fall back to `zlib` so stock's exact diagnostic prints.

Multi-threaded fuzzer [`inflate_diff.cpp`](inflate_diff.cpp) compares three layers against `zlib`:

1. **On raw DEFLATE (`compare_raw`),** `nubwa_inflate_deflate_ex` must match `inflateInit2(-15)` on acceptance, output bytes, and consumed input length, using exact-sized `std::vector<uint8_t>` copies so AddressSanitizer traps any 1-byte overread.
2. **Within streaming decode (`stream_case`),** `DeflateStream::decode` runs under randomized capacities, stop thresholds, and bounded lookahead windows against `zlib`.
3. **Under gzip and BGZF framing (`gzip_cases` / `compare_gzip`),** valid DEFLATE payloads are wrapped with BGZF (`BC` subfield) or gzip headers plus valid, bit-flipped, truncated, or trailing-byte CRC32/ISIZE trailers and checked against `inflateInit2(15 + 16)`.

Before random fuzzing starts (300,000 streams in `make check`; 1,000,000 default CLI cases across `--threads 1..4` from grammar synthesis, mutations, splices, and real BGZF blocks), `Worker::directed()` tests over 30 deterministic RFC 1951 boundary cases:

- Out-of-range `HDIST > 30` (`hdist31`, `hdist32`) and `HLIT > 286` (`hlit287`, `hlit288`),
- Reserved fixed-Huffman literal/length codes `286`/`287` and distance codes `30`/`31`,
- Empty, single-codeword, incomplete, and oversubscribed literal/length or offset Huffman trees,
- Degenerate precode trees (empty, single-codeword, symbol `16` first, or symbol `18` running past header end).

When compiled with `-DINFLATE_DIFF_STOCK`, [`inflate_diff.cpp`](inflate_diff.cpp) links unmodified `libdeflate` and immediately logs the `DISAGREE:*` cases eliminated by `nubwa_inflate`:

```sh
./inflate_diff --cases 1000000 --threads 4 --seed 1
```

## 3. End-to-End Pipelined FASTQ Regression Suite (`fastq_io_regress.sh`)

Shell script [`fastq_io_regress.sh`](fastq_io_regress.sh) and generator [`fastq_io_gen.py`](fastq_io_gen.py) compare stock `bwa-mem2` against NuBWA across more than 140 end-to-end scenarios:

- **With asymmetric mates and fatal errors,** inputs test empty mates against `21,000` reads, off-by-one tails, a pair-name mismatch at read `12,001`, and a valid gzip member followed by a bad-CRC member (checking exit status and fatal `[gzread]` / mismatch messages).
- **At `-K` batch boundaries,** `qual_over`, `qual_under`, `qual_missing`, and `seq_only` corruptions land at stream start, midpoint, EOF, and `Kb - 1` / `Kb` / `Kb + 1`, alongside five EOF truncations and missing trailing newlines.
- **Under memory and line-size stress,** calibrated `-C` comments hit exact `8 MiB ± 1` SAM lines, while 300 reads carrying `1 MiB` names at `-K 1000` verify that peak RSS stays within `1.5 GiB` of stock.
- **Across non-regular files,** tests cover `-o`, `-` stdin in either mate position, FIFOs, `<(...)` process substitution, `/dev/stdin` (confirming stream fallback), and `BWA_IO_STOCK=1`.

```sh
./fastq_io_regress.sh /path/to/bwa-mem2 /path/to/nubwa /path/to/ref.fa R1.fq R2.fq /tmp/io_work
```
