# Input Constraint: BAM Streams Must End Between Complete Records

A BAM file must end between two complete alignment records, not inside one.

## Evidence of Undefined Behaviour in pre

BAM's `block_size` is the length of the rest of the record (SAMv1 §4.2); a file that ends earlier is not a BAM file. pre (MACS3 `ee5def7`) does not check this: `BAMParser.build_fwtrack` reads `block_size` bytes with `fread` and parses what it gets, so its result is whatever the partial bytes happen to say. pr756 (`170556d`) does not check either and silently drops the incomplete record. main (`1479c3c`) rejects the file since `6a5f2df` ("reject truncated BAM alignment records", documented in `docs/source/docs/SAMBAMBAMPE.md`, "Truncated BAM input"). The result is three behaviours, none of them the original's by design.

## Differential Behaviour Outside the Domain

`run.sh` (`PRE=... PR756=... [MAIN=...] ./run.sh`) runs `callpeak --nomodel`. The last of `31` records declares `3,421,042` bytes, and `13,814` follow:

```text
t.bam:          pre   exit=1  IndexError: list index out of range   (the partial record's refID is 800)
                pr756 exit=0  peaks from the first 30 records
                main  exit=1  EOFError: Truncated BAM record body: expected 3421042 bytes, found 13814
t_whole.bam:    (cut after record 30, the control) all three exit 0; pre and pr756 write the same peaks
```

## Sanitizer Report on Such Input

On the builds with sanitizers, pre stops with an AddressSanitizer heap-buffer-overflow in `bampe_pe_binary_parse` (`Parser.py` line `186`, `data[24:32]` through a C pointer): `BAMPEParser.build_petrack` passes it the partial record that `fread` returned, `17` bytes where `block_size` declared `1,768,122,476`. The input (`63886bce7ed7.bin`, `-f BAMPE`) has `l_text = -1`, which all three versions skip with `seek(l_text + tell())`, one byte back. The header walk of the `bam` surface follows the three versions in this and finds the record truncated.

## Harness Configuration

In `harness/target.toml`, `[adapter] truncated_bam = 0` (the default) makes the `bam` surface reject streams that end inside an alignment record in `dfz_decode`.
