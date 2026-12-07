# `Pileup.naive_call_peaks` Ignores the Mask of a Masked Array

In pr756 (`170556d`) and main (`1479c3c`), `Pileup.naive_call_peaks` hands a masked array to its C fast path, which reads the data under the mask and calls a peak on a masked value. pre (`ee5def7`) treats a masked value as NaN and calls no peak. pr756 and main behave alike (a ≠ b = c).

## C Fast Path Accepts Masked Arrays

pr756 calls peaks in C when both arrays are int32/float32 and C-contiguous, tested with `isinstance(.., np.ndarray)` (`Pileup.py` line `1283` in `170556d`), which a masked array passes. The C code reads the data under the mask. pre iterates over the arrays, so a masked value is NaN (with numpy's warning) and below any cutoff.

## Witness

`run.sh` (`check.py`):

```text
positions int32 [100], values masked [8.0] (masked), min_v 1.0:
  pre                   Pileup.naive_call_peaks: []          PileupV2.naive_call_peaks: []
  pr756, main           Pileup.naive_call_peaks: [(50, 8.0)] PileupV2.naive_call_peaks: []
```

`PileupV2.naive_call_peaks` is unchanged.

## Temporary Patch

Patches [`../../patches/pr756-0006-pileup-fast-paths-other-arrays.diff`](../../patches/pr756-0006-pileup-fast-paths-other-arrays.diff) and [`../../patches/main-0004-pileup-fast-paths-other-arrays.diff`](../../patches/main-0004-pileup-fast-paths-other-arrays.diff) take the C path for plain `np.ndarray` only.

| File | Description |
|---|---|
| `run.sh` | Runs `check.py` on each version |
| `check.py` | Calls `Pileup.naive_call_peaks` and `PileupV2.naive_call_peaks` on a masked value array |
