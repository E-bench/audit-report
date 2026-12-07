# In-Place `filter_dup` on Arrays Still Visible Through a Weak Reference

In pr756 (`170556d`) and main (`1479c3c`), `filter_dup` on `PETrackI` and `FWTrack` filters a chromosome's array in place when only the track and the method hold it, without counting weak references. A weak reference to the array then either makes the in-place `resize` raise or keeps seeing the track's filtered array; pre (`ee5def7`) builds a new array instead. pr756 and main behave alike, so this is a difference of pre from both (a ≠ b = c).

## In-Place Path and Its Reference Test

pr756 filters a track's array in place (`PETrackI._filter_dup_chrom`, `PairedEndTrack.py` line `1229`, and `FWTrack._filter_dup_strand`, `FixWidthTrack.py` line `503`, in `170556d`) when `Py_REFCNT(locs) == 2`: nothing but the track and the method hold it. A weak reference does not count there. Then:

- duplicates removed: the in-place `resize` raises, because numpy refuses to resize an array with weak references;
- no duplicates removed: the array stays the track's array, and the weak reference still sees it.

pre always builds a new array (`locs[selected_idx]`, `PETrackI`) and leaves the old one. pre's `FWTrack` raises under a weak reference whether or not duplicates were removed.

## Behaviour Under a Weak Reference

`run.sh` (`check.py`) calls `filter_dup(1)` with a weak reference to chr1's array:

```text
                          pre                                  pr756, main
PETrackI, duplicates:     total 3, weak reference dead         raises ValueError: cannot resize an array that references ...
PETrackI, no duplicates:  total 3, weak reference dead         total 3, weak reference alive (3 records)
FWTrack, duplicates:      raises ValueError: cannot resize …   raises ValueError: cannot resize …
FWTrack, no duplicates:   raises ValueError: cannot resize …   total 3, weak reference alive (3 tags)
```

## Held Strand List From `get_locations_by_chr`

The same happens when a caller holds the list of both strands that `FWTrack.get_locations_by_chr` returns: the arrays have no extra holder, so pr756 filters them in place and the caller's list shows the filtered tags, where pre emptied the old arrays and put new ones into a new list.

```text
FWTrack, plus [5, 5, 5, 9, 9, 12], minus [30, 30, 31], filter_dup(1), the list held from get_locations_by_chr:
  pre          held list: [], []
  pr756, main  held list: [5, 9, 12], [30, 31]
```

## Impact

MACS3 itself holds no weak references to these arrays, nor the lists; a caller of the library can.

## Temporary Patches

Patches [`../../patches/pr756-0005-filter-dup-in-place-under-weakref.diff`](../../patches/pr756-0005-filter-dup-in-place-under-weakref.diff) and [`../../patches/main-0003-filter-dup-in-place-under-weakref.diff`](../../patches/main-0003-filter-dup-in-place-under-weakref.diff), with [`../../patches/pr756-0007-filter-dup-in-place-under-shared-strand-list.diff`](../../patches/pr756-0007-filter-dup-in-place-under-shared-strand-list.diff) and [`../../patches/main-0005-filter-dup-in-place-under-shared-strand-list.diff`](../../patches/main-0005-filter-dup-in-place-under-shared-strand-list.diff), make the in-place path also require `weakref.getweakrefcount(locs) == 0` and, for `FWTrack`, that nothing but the track holds the list of the two strands, so that these cases take the copy path, as in pre.

| File | Description |
|---|---|
| `run.sh` | Runs `check.py` on each version |
| `check.py` | Calls `filter_dup(1)` under a weak reference and with a held strand list, for `PETrackI` and `FWTrack` |
