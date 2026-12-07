# Total Fragment Length of a FRAG Track Overflows C `int`

pre (`ee5def7`), pr756 (`170556d`) and main (`1479c3c`) all compute a FRAG line's length times count in C `int` in `PETrackII.add_loc`, which is undefined behaviour once the product passes `2^31 - 1` and leaves the track's total fragment length and average template length wrong. pr756's new reader adds the lengths of a block of lines in `_lrc_append`, which reproduces the same wrapped value on purpose without undefined behaviour; lines that leave its fast path (a small `--buffer-size`, a line the C scan does not take) still go through `add_loc`. The three agree, so this is not an `a ≠ b = c` case.

## Wrong Length and Average Template Length

A FRAG line whose length times count passes `2^31 - 1` (here `1,000,000` bp seen `2,200` times; also a `40` kb fragment seen `60,000` times) makes the track's total fragment length wrong (`fragmin.py`, run with `<side>_ref --dfz-script fragmin.py`):

```text
fragments.tsv:  chr1  200000  1200000  AAACGAAAGAAACGAG-1  2200
                chr1  100     300      AAACGAAAGAAACGAT-1  1

expected        length 2,200,000,200                average_template_length 999,545.4
pre, pr756, main: length 18,446,744,071,614,584,520  average_template_length 8.38e15
```

The length is `2,200,000,200 - 2^32` stored as a 64-bit unsigned number. `callpeak -f FRAG` uses both values in paired-end mode (`PeakDetect.py`, pr756 lines `155-162`): `average_template_length` as the fragment size `d`, and `length` and `average_template_length` for the ratio of treatment to control. The "mean fragment size" in the log is the parser's own average over lines (`FragParser.d`), which does not overflow.

## Sanitizer Reports

On the builds with sanitizers pre stops at the multiplication (`in/t.tsv`, `run.sh`); pr756 and main stop the same way in `add_loc` when a line takes that path (on pr756's sanitizer build: `952373 * 65535 cannot be represented in type 'int'`, `PairedEndTrack.c`):

```text
pre_san   runtime error: signed integer overflow: 1000000 * 2200 cannot be represented in type 'int'
          (PETrackII.add_loc, PairedEndTrack.py:1116)
pr756_san no report
```

## Cause

`PETrackII.add_loc` adds `(end - start) * count` to `self.length` with `start`, `end` C `int` and `count` an unsigned short: the product is an `int`. pr756 sums the lengths in `_lrc_append` "each wrapped as C int arithmetic wraps it" (byte-identical results were its aim).

## Patch

Patches [`../../patches/pre-0002-frag-length-int-overflow.diff`](../../patches/pre-0002-frag-length-int-overflow.diff), [`../../patches/pr756-0003-frag-length-int-overflow.diff`](../../patches/pr756-0003-frag-length-int-overflow.diff) and [`../../patches/main-0001-frag-length-int-overflow.diff`](../../patches/main-0001-frag-length-int-overflow.diff), the same in all three, compute the product in `unsigned int` and cast it back to `int`, as `_lrc_append` computes it. The value stays what all three compute; the patch only lets the sanitizer builds go on past such input.

| File | Description |
|---|---|
| `run.sh` | Runs `callpeak --nomodel` on `in/t.tsv` with the sanitizer builds of pre and pr756 |
| `in/` | `t.tsv`, a FRAG file with one fragment of `1,000,000` bp seen `2,200` times (line `22`) |
| `fragmin.py` | Script for `--dfz-script`: builds a track from the two-line `fragments.tsv` above and prints `total`, `length` and `average_template_length` |
