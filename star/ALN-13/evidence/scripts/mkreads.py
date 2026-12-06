#!/usr/bin/env python3
# mkreads.py <genome.fa> <outdir> : constructed pairs for the RC-C7 / RC-D8 comparison.
# Fragment of 140 genome bases whose middle `ov` bases are all changed; mate 1 = first 100 bases,
# mate 2 = reverse complement of the last 100 bases, so the mates overlap in the changed stretch.
import sys
g = ''.join(l.strip() for l in open(sys.argv[1]) if not l.startswith('>')).upper()
sub = {'A': 'C', 'C': 'A', 'G': 'T', 'T': 'G'}
rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
out = sys.argv[2]
f1 = open(out + '/x_1.fq', 'w'); f2 = open(out + '/x_2.fq', 'w')
n = 0
for s in (3000, 7000, 12000):
    for mmov in (60, 50, 40, 36, 32, 28, 20):   # changed bases inside the 60-base overlap
        frag = g[s:s + 140]
        mid = ''.join(sub[b] for b in frag[40:40 + mmov]) + frag[40 + mmov:100]
        F = frag[:40] + mid + frag[100:]
        m1, m2 = F[:100], rc(F[40:])
        name = f'p{s}_{mmov}'
        f1.write(f'@{name}\n{m1}\n+\n{"I" * len(m1)}\n'); f2.write(f'@{name}\n{m2}\n+\n{"I" * len(m2)}\n'); n += 1
print(n, 'pairs')
