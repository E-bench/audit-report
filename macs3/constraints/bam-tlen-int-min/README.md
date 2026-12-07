# Input Constraint: BAM TLEN Must Not Be `-2^31`

No alignment record of a BAM file may have a TLEN of `-2^31`.

## Evidence of Undefined Behaviour in pre

SAMv1 (§1.4, TLEN) gives the field the range `[-2^31+1, 2^31-1]`. pre (MACS3 `ee5def7`) takes the fragment length of a BAMPE pair as `abs(tlen)` on a C `int` (`bampe_pe_binary_parse`), which for `-2^31` is undefined behaviour (on these builds the value stays `-2^31`). pr756 (`170556d`) deliberately computes the same value without undefined behaviour (`0 - (unsigned) tlen`), and main (`1479c3c`) has pr756's code.

## Behaviour Outside the Domain

`run.sh` (`PRE=... PR756=... [MAIN=...] ./run.sh`) runs `callpeak -f BAMPE` with a limit of `60` s per run. Record `184` of `302`, a first mate on the minus strand, has TLEN `-2^31`:

```text
t.bam:        pre, pr756, main: mean fragment size -14221552.0 bp, still running after 60 s (pre-computing the
              p-value table for that fragment size)
t_fixed.bam:  (that TLEN set to the pair's span, the control) all three end at once with the same output
```

Both the recorded difference (in one run, pre ended with an error after `0.4` s while pr756 kept running) and the time the three versions take come from a fragment size that no valid input can produce.

## Harness Configuration

In `harness/target.toml`, `[adapter] bam_tlen_int_min = 0` (the default) makes the `bam` surface reject such streams in `dfz_decode`. With `1` they are generated, tagged `invalid-bam-framing`.
