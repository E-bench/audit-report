# `callpeak -f FRAG` Fails When a Chromosome Has Exactly One Fragment

pre (`ee5def7`) and pr756 (`170556d`) alike stop `callpeak -f FRAG` with a `ValueError` on any FRAG file in which one chromosome (a contig, chrM, ...) has a single fragment; main (`1479c3c`) fixes it.

## Failure

`callpeak -f FRAG` on any FRAG file in which one chromosome has a single fragment stops with

```text
ValueError: cannot resize this array: it does not own its data
  PETrackII.pileup_a_chromosome (PairedEndTrack.py)
  -> PileupV2.pileup_from_LRC_as_list (PileupV2.py 865, 898 in ee5def7)
  -> PileupV2.clean_up_ndarray (PileupV2.py 72): resize of an array that is a view
```

## Reproduction

`run.sh` runs three fragments on chr1, then one or two on chr2:

```text
pre    chr2_one: exit=1 ValueError: cannot resize this array: it does not own its data
pre    chr2_two: exit=0
pr756  chr2_one: exit=1 ValueError: cannot resize this array: it does not own its data
pr756  chr2_two: exit=0
main   chr2_one: exit=0
main   chr2_two: exit=0
```

A file of a single fragment fails the same way. The same fragments as BEDPE (a `PETrackI`, not a `PETrackII`) run in all three. main's change: `pileup_from_LRC_as_list(left_sorted=True)` with a single record no longer raises.

## Impact

Real FRAG files in which a contig or chrM has a single fragment hit it.

## Patch

None.

| File | Description |
|---|---|
| `run.sh` | Runs `callpeak --nomodel` on both inputs for each given version |
| `in/` | `chr2_one.tsv` (one fragment on chr2) and `chr2_two.tsv` (the control, two fragments on chr2) |
