# Input Constraint: BAM `block_size` Must Not Be Negative

Every alignment record of a BAM file must have a `block_size` of `0` or more.

## Evidence of Undefined Behaviour in pre

`block_size` is the length of the rest of the record (SAMv1 §4.2), at least the `32` bytes of its fixed fields. pre (MACS3 `ee5def7`) does not check it. `BAMParser.build_fwtrack` calls `fread(block_size)`, and Python's `read` with a negative count reads to the end of the file. The rest of the file therefore becomes one alignment (its first `32` bytes are parsed as one, the remainder is ignored), and pre stops there without a message. pr756 (`170556d`) rejects the file (`Invalid BAM record: block_size is -1`, a check new in the pull request), and main (`1479c3c`) still does.

## Differential Behaviour Outside the Domain

`run.sh` (`PRE=... PR756=... [MAIN=...] ./run.sh`) runs `callpeak --nomodel`. Record `53` of the file has `block_size` `-1`, and `9,660` bytes follow it:

```text
t.bam:          pre   exit=0  51 reads read, peaks written; the 9,660 bytes after the record are not read
                pr756 exit=1  Exception: Invalid BAM record: block_size is -1
                main  exit=1  the same
t_whole.bam:    (cut before record 53, the control) all three exit 0 with 51 reads; pre and pr756 write the same peaks
```

This is one of the inputs on which side a (pre) differs from side b (pr756) and side b equals side c (main) (`c=b`): the pull request added the check and main kept it. The input lies outside what pre defines, so it is recorded here as a constraint and not as a finding.

## Harness Configuration

In `harness/target.toml`, `[adapter] negative_bam_block_size = 0` (the default) makes the `bam` surface reject streams with such records in `dfz_decode`. With `1` they are generated, tagged `invalid-bam-framing`.
