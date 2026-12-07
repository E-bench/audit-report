# Input Constraint: BAM Records Must Have a `block_size` of at Least `32`

Every alignment record of a BAM file must have a `block_size` of at least `32`, the size of its fixed fields.

## Evidence of Undefined Behaviour in pre

A record consists of its `32` bytes of fixed fields followed by its variable fields, and `block_size` is its length (SAMv1 §4.2). pre (MACS3 `ee5def7`) does not check this. With `block_size` `0`, `fread(0)` returns nothing and `bam_fw_binary_parse`/`bampe_pe_binary_parse` return at `if not data` (a guard for the end of the file: "does it really happen without raising struct.error?"), so the record is skipped. With `1` to `31` they read the fields through a C pointer past the record's bytes, which is undefined behaviour. pr756 (`170556d`) rejects the file (`Invalid BAM record: block_size is 0`, a check new in the pull request), and main (`1479c3c`) still does.

## Differential Behaviour Outside the Domain

`run.sh` (`PRE=... PR756=... [MAIN=...] ./run.sh`) runs `callpeak -f BAMPE` on a file with `2` records of pairs followed by `6` records with `block_size` `0`:

```text
t.bam:          pre   exit=0     the empty records skipped
                pr756 exit=1     Exception: Invalid BAM record: block_size is 0
                main  exit=1     the same
t_whole.bam:    (without the 6 records, the control) pre and pr756 end alike (no fragment model on 1 pair)
```

This is one of the inputs on which side a (pre) differs from side b (pr756) and side b equals side c (main) (`c=b`): the pull request added the check and main kept it. The input lies outside what pre defines, so it is recorded here as a constraint and not as a finding.

## Harness Configuration

In `harness/target.toml`, `[adapter] bam_record_shorter_than_core = 0` (the default) makes the `bam` surface reject streams with such records in `dfz_decode`. With `1` they are generated, tagged `invalid-bam-framing`.
