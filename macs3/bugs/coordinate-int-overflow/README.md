# Coordinates and Lengths Summed in a C `int`

pre (`ee5def7`), pr756 (`170556d`) and main (`1479c3c`) all keep genomic coordinates and read lengths in C `int` and add two of them in places, which is undefined behaviour (signed integer overflow, UndefinedBehaviorSanitizer) once the sum passes `2^31 - 1`. This is not a difference the pull request made: both overflows below are in all three versions, with the same visible result, a negative tag size or a failed fragment-length model.

## Overflowing Sums

MACS3 keeps genomic coordinates and read lengths in C `int` (`cython.int`) and adds two of them in places. When the sum passes `2^31 - 1` the result is undefined; in practice it wraps to a negative number.

| Where | pre | pr756 | main | Reached by |
|---|---|---|---|---|
| tag size: the summed length of the first reads, `s += this_taglength` in `GenericParser.tsize` | `Parser.py` `287` | `Parser.py` `1163` | `Parser.py` `561` | reads whose lengths add up past `2^31 - 1` (`in/tsize.bed`: ten reads of `300` Mb) |
| midpoint of a peak in the fragment-length model, `(start + end) / 2` | `PileupV2.py` `1069` (`__close_peak`) | `PeakModel.py` `102` (`_scan_add`) | `PeakModel.py` `105` | peaks beyond `1,073,741,824` bp (`in/midpoint.bed`: `150` sites near `1.1` Gb) |

## Reproduction

`run.sh` shows both (`in/` is written by `gen.py`):

```text
reference builds (all three print the same):
  tsize:             exit=0  tag size is determined as -129496729 bps
  midpoint:          exit=1  AssertionError: No proper d can be found! Tweak --mfold?
  midpoint_control:  exit=0  predicted fragment length is 199 bps, 150 peaks
                     (the same reads 1 Gb further left, near 100 Mb)
builds with sanitizers:
  tsize:     runtime error: signed integer overflow: 2100000000 + 300000000 cannot be represented in type 'int'
  midpoint:  runtime error: signed integer overflow: 1099999607 + 1099999606 cannot be represented in type 'int'
```

## Impact

A chromosome longer than about `1.07` Gb is therefore beyond the fragment-length model of all three versions. Such chromosomes exist (several amphibian and plant assemblies), though BAM itself stops at `2^31 - 1`.

## Sums Undefined Only in pre

pr756 computes these two sums in unsigned arithmetic and casts back to `int` (`Parser.py` lines `860` and `1026-1029` in `170556d`): no undefined behaviour, but the same wrapped value as pre, so the outputs agree. The witnesses are `bam-read-end/` and `bampe-fragment-end/`. Both are alignments that end past `2^31 - 1`, which no reference can reach.

- A BAM read's end on the minus strand, `thisstart += cigar_code >> 4` (pre `Parser.py` line `148`). POS `2,147,425,055` with a reference span of `230,247`. pr756 and main run without a report, and the outputs of all three are the same.
- A BAMPE fragment's end, `fpos + tlen` (pre `Parser.py` line `1239`). TLEN `2,147,483,647`. pr756 runs without a report and writes what pre writes. main leaves that fragment out (`149` fragments, d = `195` bp, where pre and pr756 have `150`, d = `14,316,752` bp). That is a change after the pull request, not a difference it made.

## Generator Limit

The generator keeps coordinates and lengths below `2^30` (`[adapter] coordinates_from_2_30 = 0`, [`../../README.md`](../../README.md), "Fuzzing Surfaces and Generator Coverage"), so these overflows do not recur in generated inputs. Replayed with that limit lifted, every input of the corpus behind these reports behaved alike in pre and pr756, and in main and pr756, except the BAMPE input above (main differs from pre = pr756).

| File | Description |
|---|---|
| `run.sh` | Runs `callpeak` on the tag-size, midpoint and midpoint-control inputs for each given version |
| `gen.py` | Writes the inputs in `in/` |
| `in/` | `tsize.bed`; `midpoint.bed` and its control once `gen.py` has run |
| `bam-read-end/` | BAM read ending past `2^31 - 1`: `in/t.bam`, `run.sh` (pre against pr756), `observed/`, `case.bin` (surface `bam`), `finding.txt` |
| `bampe-fragment-end/` | BAMPE fragment with TLEN `2,147,483,647`: `in/t.bam`, `run.sh` (pre against pr756), `observed/`, `case.bin`, `finding.txt` |
