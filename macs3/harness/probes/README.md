# Probes of the Pull Request's Changes

`probes.py` calls MACS3's Python API at `53` places where pull request 756 changed code, and compares the three versions' outputs line by line.

## What the Probes Exercise

Each probe uses the inputs most likely to show a change of behaviour: values at the new code's thresholds (`2^24`, `65,536` elements, `26` sub-peak letters, rounding ties), repeated calls and call order, appends and references to a track's arrays, and unusual but valid parser input. Each probe prints one line, and each names the change it targets (file and line in `170556d`).

```sh
<launcher> --dfz-script probes.py      # PROBES_FROM=<n> starts at probe n
```

## Results

The probes ran on the reference builds, with `1` and `8` CPUs. pre (`ee5def7`) and pr756 (`170556d`) differed on `13` probes, and main (`1479c3c`) agreed with pr756 on all of them:

| Probes | What | Recorded as |
|---|---|---|
| P01 | `FWTrack.filter_dup` while a caller holds the list of strands | a ≠ b = c, [`api-filter-dup-under-weakref`](../../bugs/api-filter-dup-under-weakref/) |
| P25 | an array held across `append_petrack` is replaced when the track grows | exemption ([`../../README.md`](../../README.md), "Behaviour Changed on Purpose"): documented by the pull request |
| P05, P06, P13, P14, P26, P27 | a parser appends to a finalized track | input constraint (pre raises `IndexError`) |
| P50, P52 | a caller used after `destroy()` | input constraint (pre fails) |
| P28 | `set_rlengths` after `buf_size` was changed | input constraint |
| P08, P09 | BAM with duplicate reference names, a refID past the references | input constraint (invalid BAM) |

main differed from pr756 on P12 (a BAMPE pair giving a fragment of length `0`: pr756 keeps it, main leaves it out), P23 (PETrackII pileup of one sorted record) and P31 (the exception type of a bad FRAG line); these are changes main made after the pull request. The other probes agreed in all three versions.
