#!/usr/bin/env python3
"""Seed corpora.  python3 -I tools/make_seeds.py <worlds dir> <out dir>
  align/  structured inputs (see harness/srf_core.h): every world, single- and paired-end, each operation type
  fastq/ fasta/ gtf/   small valid files for the raw-file surfaces
"""
import os, random, struct, sys
worlds, out = sys.argv[1:3]
r = random.Random(7)
nw = len([d for d in os.listdir(worlds) if d.startswith('w')])
for s in ('align', 'solo', 'fastq', 'fasta', 'gtf'): os.makedirs(os.path.join(out, s), exist_ok=True)

def rec(flags, pos, l1, l2=21, inner=19, seed=0, ops=()):
    b = bytearray(32); b[0] = flags; b[1:4] = struct.pack('<I', pos)[:3]; b[4] = l1; b[5] = l2; b[6] = inner; b[7] = seed
    for k, (t, off, arg) in enumerate(ops[:8]): b[8 + 3 * k: 11 + 3 * k] = bytes([t, off, arg])
    return bytes(b)

n = 0
def emit(world, pe, recs, gc=0):
    global n
    hdr = bytes([world, pe | gc << 1] + [0xFF] * 14)
    open(os.path.join(out, 'align', 's%03d.bin' % n), 'wb').write(hdr + b''.join(recs)); n += 1

OPS = {1: 'sub', 2: 'ins', 3: 'del', 4: 'splice', 5: 'jump', 6: 'N', 7: 'headjunk', 8: 'tailjunk', 9: 'polyA', 10: 'trunc', 11: 'lowq'}
for w in range(nw):
    for pe in (0, 1):
        # plain reads from the genome and from transcripts, both strands, several lengths
        emit(w, pe, [rec(f, r.randrange(1 << 24), L, seed=r.randrange(256)) for f in (0, 1, 2, 3) for L in (14, 21, 25)], gc=pe)
        # one operation type per seed
        for t in OPS:
            recs = []
            for k in range(4):
                arg = r.randrange(256) if t != 4 else (0x80 | r.randrange(16) | (0x40 if k % 2 else 0))
                recs.append(rec(r.randrange(4), r.randrange(1 << 24), r.choice([14, 21, 25, 27]), seed=r.randrange(256),
                                ops=[(t, r.randrange(40, 216), arg)] + ([(1, r.randrange(256), r.randrange(4))] if k >= 2 else [])))
            emit(w, pe, recs)

# solo: transcript-derived reads (flag bit1), several cells / UMIs / barcode and UMI mutations
ns = 0
for w in range(3):
    for k in range(8):
        recs = []
        for i in range(10):
            recs.append(rec(2 | (i & 1 if k % 2 else 0), r.randrange(1 << 24), r.choice([14, 21, 25]), l2=r.randrange(3 if k < 4 else 256),
                            inner=r.choice([0, 0, 0, 0x40 | r.randrange(64), 0x80 | r.randrange(16), 0xC0]) if k >= 2 else 0,
                            seed=r.randrange(4) | (r.choice([0, 0, 0, 0x10, 0x20, 0x30]) if k >= 3 else 0) | r.randrange(4) << 6))
        hdr = bytes([w, 0] + [0xFF] * 14)
        open(os.path.join(out, 'solo', 's%03d.bin' % ns), 'wb').write(hdr + b''.join(recs)); ns += 1

# raw surfaces, from world 1
w1 = os.path.join(worlds, 'w1')
chrom = {}; name = None
for l in open(os.path.join(w1, 'genome.fa')):
    l = l.rstrip('\n')
    if l.startswith('>'): name = l[1:].split()[0]; chrom[name] = []
    else: chrom[name].append(l)
chrom = {k: ''.join(v) for k, v in chrom.items()}
g = chrom['chr1']
comp = str.maketrans('ACGT', 'TGCA')
for k in range(4):
    reads = []
    for i in range(3):
        p = r.randrange(len(g) - 120); s = g[p:p + 60 + 20 * k]
        if i == 1: s = s.translate(comp)[::-1]
        reads.append('@r%d\n%s\n+\n%s\n' % (i, s, 'I' * len(s)))
    open(os.path.join(out, 'fastq', 'f%d.fq' % k), 'w').write(''.join(reads))
open(os.path.join(out, 'fastq', 'fasta_reads.fq'), 'w').write('>r0\n%s\n>r1\n%s\n' % (g[500:560], g[900:980]))
open(os.path.join(out, 'fasta', 'two.fa'), 'w').write('>chrA\n%s\n%s\n>chrB desc\n%s\n' % (g[:70], g[70:130], g[2000:2090]))
open(os.path.join(out, 'fasta', 'one.fa'), 'w').write('>c\n%s\n' % g[3000:3200])
open(os.path.join(out, 'fasta', 'n.fa'), 'w').write('>c1\n%sNNNNN%s\n>c2\n%s\n' % (g[100:150], g[150:200].lower(), g[400:460]))
gtf = open(os.path.join(w1, 'annotation.gtf')).read().split('\n')
open(os.path.join(out, 'gtf', 'a.gtf'), 'w').write('\n'.join(gtf[:6]) + '\n')
open(os.path.join(out, 'gtf', 'b.gtf'), 'w').write('\n'.join(gtf[6:20]) + '\n')
open(os.path.join(out, 'gtf', 'c.gtf'), 'w').write('#comment\n' + '\n'.join(gtf[20:26]) + '\n')
print('seeds:', n, 'align;', len(os.listdir(os.path.join(out, 'fastq'))), 'fastq')
