#!/usr/bin/env python3
"""Synthetic "worlds" for the align surface: a small genome, optionally an annotation, built once and indexed by
both programs.  Deterministic (fixed seeds).   python3 -I tools/make_worlds.py <outdir>

  w0  one 20 kb random chromosome, no annotation
  w1  three chromosomes, multi-exon genes on both strands with canonical introns
  w2  repeats (2, 5 and 12 copies with a few variants), homopolymer / dinucleotide runs, N runs, annotation
  w3  twenty short contigs (60-900 bp), genes close to contig ends
  w4  lower-case blocks and IUPAC codes in the genome, FASTA headers with descriptions, GC-AG / AT-AC /
      non-canonical introns, overlapping genes on opposite strands, single-exon genes
Each world directory gets genome.fa, [annotation.gtf, transcripts.tsv], genomeGenerate.args.
"""
import os, random, sys, math
out = sys.argv[1]

def rnd(r, n): return [r.choice('ACGT') for _ in range(n)]

def plant(seq, s, e, strand, kind='GTAG'):
    """Intron occupies 1-based [s, e]; write its donor/acceptor dinucleotides."""
    d, a = {'GTAG': ('GT', 'AG'), 'GCAG': ('GC', 'AG'), 'ATAC': ('AT', 'AC')}.get(kind, (None, None))
    if d is None: return
    if strand == '-':
        comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
        d, a = ''.join(comp[c] for c in reversed(a)), ''.join(comp[c] for c in reversed(d))
    seq[s - 1:s + 1] = d; seq[e - 2:e] = a

def gene(r, seq, chrom, start, strand, nex, gid, kinds=('GTAG',), exlen=(60, 220), inlen=(60, 700)):
    """Lay exons from `start`; returns exon list [(s, e)] or None if it does not fit."""
    exons = []; p = start
    for i in range(nex):
        L = r.randint(*exlen)
        if p + L > len(seq) - 5: break
        exons.append((p, p + L - 1)); p += L
        if i < nex - 1:
            I = r.randint(*inlen)
            if p + I + 30 > len(seq): break
            plant(seq, p, p + I - 1, strand, r.choice(kinds)); p += I
    return exons if exons else None

def write_world(i, chroms, genes, headers=None):
    d = os.path.join(out, 'w%d' % i); os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'genome.fa'), 'w') as f:
        for name, seq in chroms:
            f.write('>' + (headers or {}).get(name, name) + '\n')
            s = ''.join(seq)
            for k in range(0, len(s), 70): f.write(s[k:k + 70] + '\n')
    total = sum(len(s) for _, s in chroms)
    nb = max(3, min(14, int(math.log2(total) / 2 - 1)))
    args = '--genomeSAindexNbases %d' % nb
    # many short contigs: STAR's manual recommends smaller bins; SMALL_BINS=0 keeps the default (a second set of worlds
    # used to tell differences caused by the bin size from the rest)
    if len(chroms) > 8 and os.environ.get('SMALL_BINS', '1') == '1': args += ' --genomeChrBinNbits 10'
    if genes:
        with open(os.path.join(d, 'annotation.gtf'), 'w') as g, open(os.path.join(d, 'transcripts.tsv'), 'w') as t:
            for gid, chrom, strand, trs in genes:
                for ti, exons in enumerate(trs):
                    tid = '%s.t%d' % (gid, ti + 1)
                    for (s, e) in exons:
                        g.write('%s\tsrf\texon\t%d\t%d\t.\t%s\t.\tgene_id "%s"; transcript_id "%s"; gene_name "%s";\n' % (chrom, s, e, strand, gid, tid, gid))
                    t.write('%s\t%s\t%s\t%s\n' % (tid, chrom, strand, ','.join('%d-%d' % x for x in exons)))
        args += ' --sjdbGTFfile annotation.gtf --sjdbOverhang 49'
    open(os.path.join(d, 'genomeGenerate.args'), 'w').write(args + '\n')

def annotate(r, chroms, kinds=('GTAG',), every=1500, extra=False):
    genes = []; n = 0
    for name, seq in chroms:
        p = r.randint(30, 200)
        while p < len(seq) - 400:
            strand = r.choice('+-'); n += 1; gid = 'G%d' % n
            ex = gene(r, seq, name, p, strand, r.randint(1, 5), gid, kinds)
            if not ex: break
            trs = [ex]
            if len(ex) >= 3 and r.random() < 0.6: trs.append([ex[0]] + ex[2:])            # exon skipping
            if len(ex) >= 2 and r.random() < 0.3: trs.append([(ex[0][0], ex[0][1] - 7)] + ex[1:])  # alternative donor (non-canonical)
            genes.append((gid, name, strand, trs))
            if extra and r.random() < 0.4:   # overlapping single-exon gene on the opposite strand
                n += 1
                genes.append(('G%d' % n, name, '-' if strand == '+' else '+', [[(ex[0][0] + 10, min(ex[-1][1], ex[0][0] + 300))]]))
            p = ex[-1][1] + r.randint(40, every)
    return genes

# w0
r = random.Random(100); write_world(0, [('chr1', rnd(r, 20000))], None)
# w1
r = random.Random(101); ch = [('chr1', rnd(r, 12000)), ('chr2', rnd(r, 8000)), ('chrM', rnd(r, 5000))]
write_world(1, ch, annotate(r, ch))
# w2: repeats and Ns
r = random.Random(102); seq = rnd(r, 26000)
unit = rnd(r, 400)
for k, p in enumerate([1000, 9000]): seq[p:p + 400] = unit
unit5 = rnd(r, 250)
for k, p in enumerate([2500, 5200, 11000, 15000, 19000]):
    u = list(unit5)
    if k: u[r.randrange(250)] = r.choice('ACGT')
    seq[p:p + 250] = u
unit12 = rnd(r, 120)
for k in range(12):
    u = list(unit12)
    if k % 3 == 1: u[r.randrange(120)] = r.choice('ACGT')
    p = 20000 + k * 300; seq[p:p + 120] = u
seq[3500:3560] = 'A' * 60; seq[3600:3660] = list('AC' * 30); seq[3700:3760] = list('TTG' * 20)
for p, n in [(4000, 1), (4100, 2), (4300, 10), (7000, 100), (12000, 37)]: seq[p:p + n] = 'N' * n
ch = [('chr1', seq), ('chr2', rnd(r, 6000))]
write_world(2, ch, annotate(r, ch, every=2500))
# w3: many short contigs
r = random.Random(103); ch = [('ctg%d' % k, rnd(r, [60, 90, 150, 300, 450, 600, 900][k % 7])) for k in range(20)]
genes = []
for k, (name, seq) in enumerate(ch):
    if len(seq) >= 450:
        s = 1 if k % 2 else 12; e1 = s + 99; i_end = e1 + 120; e2 = min(len(seq), i_end + 150)
        strand = '+' if k % 4 < 2 else '-'
        plant(seq, e1 + 1, i_end, strand); genes.append(('G%d' % k, name, strand, [[(s, e1), (i_end + 1, e2)]]))
write_world(3, ch, genes)
# w4: soft-masked / IUPAC genome, odd headers, mixed intron motifs
r = random.Random(104); ch = [('chr1', rnd(r, 14000)), ('KI270728.1', rnd(r, 6000)), ('chrUn_gl000220', rnd(r, 3000))]
genes = annotate(r, ch, kinds=('GTAG', 'GTAG', 'GCAG', 'ATAC', 'none'), extra=True)
for name, seq in ch:
    for _ in range(6):
        p = r.randrange(len(seq) - 300); L = r.randint(20, 200)
        seq[p:p + L] = [c.lower() for c in seq[p:p + L]]
    for _ in range(8): seq[r.randrange(len(seq))] = r.choice('RYKMSWN')
write_world(4, ch, genes, headers={'chr1': 'chr1 synthetic chromosome one', 'KI270728.1': 'KI270728.1 unplaced scaffold'})
# whitelist for the STARsolo surface: 12 barcodes of 16 nt; #1/#2 differ at one base, #3/#4 at two
r = random.Random(105); wl = [''.join(rnd(r, 16)) for _ in range(12)]
b = list(wl[0]); b[5] = 'A' if b[5] != 'A' else 'C'; wl[1] = ''.join(b)
b = list(wl[2]); b[3] = 'G' if b[3] != 'G' else 'T'; b[11] = 'A' if b[11] != 'A' else 'C'; wl[3] = ''.join(b)
open(os.path.join(out, 'whitelist.txt'), 'w').write('\n'.join(wl) + '\n')
print('worlds written to', out)
