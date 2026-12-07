#!/usr/bin/env python3
"""Writes the two witnesses of the overflows all three versions share, as plain BED6 files in in/.

tsize.bed     ten reads of 300,000,000 bp: the tag size MACS3 estimates from the first reads is their summed length in
              a C int (2,400,000,000 after eight reads)
midpoint.bed  150 sites near 1.1 Gb on chr1, each with 30 plus-strand reads 100 bp left of it and 30 minus-strand
              reads 100 bp right of it, and 2,000 reads spread over the 8 Mb around them: the fragment-length model finds
              the sites and takes their midpoints, (start + end) / 2, in a C int
midpoint_control.bed  the same reads 1 Gb further left (near 100 Mb), where the sums fit
"""
import os, random
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, "in"), exist_ok=True)
rnd = random.Random(1)

with open(os.path.join(here, "in", "tsize.bed"), "w") as f:
    for i in range(10):
        s = 1000 * i
        f.write(f"chr1\t{s}\t{s + 300_000_000}\tr{i}\t60\t+\n")

base, rl, rows = 1_100_000_000, 50, []
for k in range(150):
    c = base + 50_000 * k
    for j in range(30):
        s = c - 100 + rnd.randint(-20, 20)
        rows.append((s, s + rl, "+"))
        e = c + 100 + rnd.randint(-20, 20)
        rows.append((e - rl, e, "-"))
for j in range(2000):
    s = base - 100_000 + rnd.randint(0, 8_000_000)
    rows.append((s, s + rl, rnd.choice("+-")))
rows.sort()
for name, shift in (("midpoint.bed", 0), ("midpoint_control.bed", -1_000_000_000)):
    with open(os.path.join(here, "in", name), "w") as f:
        for i, (s, e, st) in enumerate(rows):
            f.write(f"chr1\t{s + shift}\t{e + shift}\tm{i}\t60\t{st}\n")
