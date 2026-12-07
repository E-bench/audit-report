# Input Constraint: BAM Read Name and CIGAR Must End Within `block_size`

In every alignment record of a BAM file, the read name and CIGAR must end inside the record: `32 + l_read_name + 4 * n_cigar_op ≤ block_size`.

## Evidence of Undefined Behaviour in pre

`block_size` is the length of the whole record, its variable fields included (SAMv1 §4.2). pre (MACS3 `ee5def7`) does not check this bound. For a read on the minus strand, `bam_fw_binary_parse` takes the CIGAR as `data[32 + l_read_name : … + 4 * n_cigar_op]`, where `data` is a C pointer to the record's bytes. With a longer read name or CIGAR it therefore reads the memory after the record, which is undefined behaviour: the read's end, and so its position, come from whatever lies there. pr756 (`170556d`) checks the bound (`Invalid BAM record: CIGAR runs past the record`, new in the pull request), and main (`1479c3c`) still does.

## Differential Behaviour Outside the Domain

`run.sh` (`PRE=... PR756=... [MAIN=...] ./run.sh`) runs `callpeak --nomodel`. Records `113` and `117` of `150` are on the minus strand: one gives `l_read_name` `243` and a CIGAR of `1` op in a record of `116` bytes, the other `60,417` CIGAR ops in a record of `116` bytes.

```text
t.bam:          pre   exit=0  peaks written, with the two reads at positions read from memory after their records
                pr756 exit=1  Exception: Invalid BAM record: CIGAR runs past the record
                main  exit=1  the same
t_whole.bam:    (without the two records, the control) all three exit 0; pre and pr756 write the same peaks
```

This is one of the inputs on which side a (pre) differs from side b (pr756) and side b equals side c (main) (`c=b`): the pull request added the check and main kept it. The input lies outside what pre defines, so it is recorded here as a constraint and not as a finding.

## Harness Configuration

In `harness/target.toml`, `[adapter] bam_fields_past_record = 0` (the default) makes the `bam` surface reject streams with such records in `dfz_decode`. With `1` they are generated, tagged `invalid-bam-framing`.
