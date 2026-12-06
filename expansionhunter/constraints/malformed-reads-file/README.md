# Input Constraint: Alignment Inputs Must Be Valid SAM or BAM

Streaming alignment files must conform to SAM and BAM format rules: headers must declare every referenced contig (`@SQ` lines in SAM text), read names (`QNAME`) must not exceed `254` characters, and each CIGAR string must span the exact length of its query sequence.

## Thread-Count Self-Divergence in Upstream v5.0.0

On malformed alignment streams, ExpansionHunter v5.0.0 (`9f5db1d`) does not even agree with itself across thread counts. File `in/reads.sam` contains an `@HD`-only header, one leading unmapped read, and subsequent records mapped to undeclared `chr1`. Executing `EH=... NUEH=... ./run.sh` illustrates how background read-ahead changes the exit status:

```text
EH=... NUEH=... ./run.sh          (in/reads.sam: @HD header only, unmapped record first, then chr1 records)
eh --threads 1 -> exit=0
eh --threads 2 -> exit=1          [E::sam_parse1] no SQ lines present in the header / Failed to extract a record
eh --threads 8 -> exit=1
nueh --threads 1 -> exit=0
nueh --threads 8 -> exit=1
nueh --threads 8 --decode-threads 0 -> exit=0
nueh --threads 1 --decode-threads 4 -> exit=1
```

Both programs stop streaming immediately at the first unmapped record, prior to reaching the invalid `chr1` line. Background decompression changes that timing. Whenever htslib 1.10.2 attaches a thread pool, worker threads parse ahead into later records and report `[E::sam_parse1] no SQ lines present in the header` (`Failed to extract a record`) during the initial read call. Upstream v5.0.0 creates that pool whenever `--threads` exceeds `1` (`sample/HtsStreamingSampleAnalysis.cpp`, `htsDecompressionThreads`), whereas NuExpansionHunter sizes it from `--decode-threads` (which defaults to `--threads`). Under default CLI flags both binaries agree at every thread count. Divergence appears only when `--decode-threads` is set apart from `--threads`.

Two other format violations show identical read-ahead sensitivity: `256`-character query names (`"query name too long"`) and SAM CIGAR strings that do not match the sequence length (`"CIGAR and query sequence are of different length"`, first seen when an early generator revision emitted `10S1M` on a `10`-base read).

## Generator Filtering

By default, `[adapter] invalid_reads_files = 0` in `target.toml` keeps the `locus` surface from emitting `@SQ`-free SAM headers, read names over `254` bytes, or soft clips longer than the read. Raw `sam` and `bam` surfaces still mutate bytes freely. Neither raw surface passes `--decode-threads`, so both binaries configure identical htslib pool counts.

## Shared htslib Thread Double-Join Crash (`sam.c:2340`)

Compressed files whose headers htslib parses as malformed SAM text (`Header includes @SQ line ... with no LN: tag`) crash both binaries with `SIGSEGV` at `--threads 4`. Call stacks match in both binaries: `HtsFileStreamer::~HtsFileStreamer()` invokes `hts_close`, and bundled htslib's `sam_state_destroy` (`sam.c:2340`) joins a worker thread that was joined already. AddressSanitizer flags `"Joining already joined thread"` across `542` inputs in `main4`, `668` in `main5`, and `2,474` in the `NuEH-v0.2` sanitizer replay. Because bundled htslib 1.10.2 causes this double join on out-of-spec files, `dfz_compare` exempts runs where both sanitizer builds die with that signature.
