# `refinepeak` Reads an Uninitialised Index on a Chromosome With an Empty Strand

pre (`ee5def7`) and pr756 (`170556d`) share code in `FWTrack.compute_region_tags_from_peaks` that, on a chromosome with no minus-strand tags, sets the rewind index from an uninitialised C local. main (`1479c3c`) fixed it (#812, "Fix refinepeak on strand-empty chromosomes"). On this machine pre dies with an `IndexError`, while pr756 and main succeed. The difference between pre and pr756 is not caused by the pull request's changes: the same uninitialised variable has a different accidental value in pr756's compiled module.

## Divergent Exit on an All-Plus-Strand Sample

`refinepeak` on a sample whose reads are all on the plus strand:

```text
PRE=.../pre_ref PR756=.../pr756_ref ./run.sh
pre exit=1      IndexError: index -365765441 is out of bounds for axis 0 with size 0
                (MACS3/Signal/FixWidthTrack.py, FWTrack.compute_region_tags_from_peaks)
pr756 exit=0    r_refine.bed written
```

main writes the same `r_refine.bed` as pr756 (its log has more lines).

## Trigger

In this directory (`case.bin` of the `reads` surface): refinepeak, BED, `150` fragments all on the plus strand (`DUP` bit `2`), `120` peaks in `in/peaks.bed`.

## Unassigned Loop Variable

`FWTrack.compute_region_tags_from_peaks` (`FixWidthTrack.py`, pre `684-707`, pr756 `882-905`) scans the plus and the minus tags of a chromosome per peak and then "rewinds":

```python
for j in range(prev_j, minus.shape[0]):   # never runs when minus is empty
    ...
for j in range(prev_j, 0, -1):            # never runs when prev_j == 0
    if minus[prev_j] - minus[j] >= window_size:
        break
prev_j = j                                # j was never assigned
```

`j` is a Cython C `int` (`j: cython.int`), so with both loops empty `prev_j` takes whatever the C local holds; the next peak indexes `minus[prev_j]` with it. In pre's build that is garbage and numpy raises `IndexError`; in pr756's build the value happens to be harmless. Undefined in both; AddressSanitizer does not see reads of uninitialised locals.

## Patch

Patches [`../../patches/pre-0001-refinepeak-uninitialised-rewind.diff`](../../patches/pre-0001-refinepeak-uninitialised-rewind.diff) and [`../../patches/pr756-0001-refinepeak-uninitialised-rewind.diff`](../../patches/pr756-0001-refinepeak-uninitialised-rewind.diff), the same in both, as main did, set `i = 0` and `j = 0` before the loop over the peaks.

| File | Description |
|---|---|
| `run.sh` | Runs `refinepeak` with pre and pr756 and writes `out/pre/`, `out/pr756/` |
| `in/` | `t.bed` (`150` plus-strand fragments) and `peaks.bed` (`120` peaks) |
| `observed/` | Logs and `r_refine.bed` of pre and pr756 on the reference builds |
| `case.bin` | The input, surface `reads` |
| `finding.txt` | The recorded outcome of both versions |
