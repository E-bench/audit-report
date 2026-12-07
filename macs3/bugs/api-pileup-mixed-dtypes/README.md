# Single-End Pileups Differ for a `uint8` Array Next to an `int32` One

In pr756 (`170556d`) and main (`1479c3c`), `Pileup.se_all_in_one_pileup` and `PileupV2.pileup_from_PN_shifted` compute the tag ends in `int32` whenever the concatenated starts are `int32`, while pre (`ee5def7`) computes them in each input's own dtype. With a `uint8` plus array and an `int32` minus array the pileups differ, and pre raises for a negative shift. pr756 and main behave alike (a ≠ b = c).

## Where the Ends Are Computed

`Pileup.se_all_in_one_pileup` and `PileupV2.pileup_from_PN_shifted` take the plus and minus tags as two arrays. pre computes the ends as `plus + three_shift` and `minus + five_shift`, each in its own dtype. pr756 computes them as the sorted starts plus `five_shift + three_shift` whenever the concatenated starts are int32 (`Pileup.py` line `425`, `PileupV2.py` line `1045` in `170556d`). With a uint8 array and an int32 one, the concatenation is int32, but pre's sums in uint8 wrap, or raise for a negative shift.

## Witness

`run.sh` (`check.py`); the same for both functions:

```text
plus = uint8 [1], minus = int32 [257], five_shift = 5, rlength 1000:
  three_shift = 5:    pre [[6, 252, 262], [0.0, 0.0, 1.0]]                  pr756, main [[252, 262], [0.0, 2.0]]
  three_shift = -10:  pre OverflowError: Python integer -10 out of bounds   pr756, main [[247, 252, 262], [0.0, 0.0, 0.0]]
```

## Impact

pr756's values are the arithmetically correct ones. Every caller inside MACS3 passes two int32 arrays, so this concerns callers of the library only.

## Temporary Patch

Patches [`../../patches/pr756-0006-pileup-fast-paths-other-arrays.diff`](../../patches/pr756-0006-pileup-fast-paths-other-arrays.diff) and [`../../patches/main-0004-pileup-fast-paths-other-arrays.diff`](../../patches/main-0004-pileup-fast-paths-other-arrays.diff) take the shortcut only when both inputs are int32.

| File | Description |
|---|---|
| `run.sh` | Runs `check.py` on each version |
| `check.py` | Calls both pileup functions with a `uint8` plus array and an `int32` minus array |
