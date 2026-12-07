# Input Constraint: BEDPE and FRAG Coordinates Must Be Integers

The start and end of every data line of a BEDPE or FRAG file must be integers.

## Evidence of Undefined Behaviour in pre

The columns are integer coordinates. pre (MACS3 `ee5def7`) parses them with C's `atoi`, which takes the leading digits and ignores the rest (`1203r1` becomes `1203`, `start` becomes `0`). main (`1479c3c`) treats that as a defect and rejects such lines since `408d6e0` ("fix BEDPE and FRAG coordinate validation (#815)", issue `#815`, part of `#757`: "Start `10junk` or end `20junk`: numeric prefix accepted").

## Differential Behaviour Outside the Domain

`run.sh` (`PRE=... PR756=... [MAIN=...] ./run.sh`) runs `callpeak -f FRAG --nomodel` with a limit of `60` s per run. Line `91` of the file is `chr1  1203r1  932251  0  BC4-1  256`:

```text
t.tsv:        pre   still running after 60 s
              pr756 exit=1  ValueError: cannot resize this array: it does not own its data   (a pileup worker)
              main  exit=1  Invalid start coordinate b'1203r1': expected an integer
t_fixed.tsv:  (the start written 1203, the control) all three exit=1 with the same IndexError (another line)
```

With that start numeric, or with the line replaced by a valid one (count `0`, count `1`, long or short), pre and pr756 (`170556d`) agree.

## Harness Configuration

In `harness/target.toml`, `[adapter] nonnumeric_fragment_coordinate = 0` (the default) makes the `text` surface reject such files in `dfz_decode`. With `1` they are generated, tagged `nonnumeric-coordinate`.
