#!/usr/bin/env python3
"""Reduce the classes of each group to those with a minimal set of read operations.
  python3 -I tools/condense.py <results dir with classes.tsv> > minimal_classes.tsv

A class is group | input features (world, read source, length class, inner-distance class, operation kinds). Within
one group and one world, a class whose operation set strictly contains the operation set of another class is
dropped: the smaller one already shows the difference. What is left is the list to look at by hand."""
import csv, collections, os, re, sys
d = sys.argv[1]
rows = list(csv.DictReader(open(os.path.join(d, 'classes.tsv')), delimiter='\t'))
eng = [k for k in rows[0] if k.startswith('first_s_')]
G = collections.defaultdict(list)
for r in rows:
    parts = r['key'].split(' | ')
    if len(parts) < 3: G[r['key']].append((r, None)); continue
    f = dict(w.split('=', 1) if '=' in w else ('world', w) for w in parts[2].split())
    ops = frozenset(x for x in f.get('ops', '-').split(',') if x != '-')
    G[' | '.join(parts[:2])].append((r, (f.get('world', ''), ops, f)))
w = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
w.writerow(['group', 'world', 'ops', 'src', 'len', 'inner', 'n_classes_covered', 'engines', 'example_cell', 'example_bytes'])
for g in sorted(G):
    items = G[g]
    for r, f in items:
        if f is None: w.writerow([g, '', '', '', '', '', 1, ' '.join(e[8:] for e in eng if r[e] != ''), r['example_cell'], r['example_bytes']]); continue
        world, ops, ff = f
        if any(o is not None and o[0] == world and o[1] < ops for _, o in items): continue
        covered = sum(1 for _, o in items if o is not None and o[0] == world and o[1] >= ops)
        w.writerow([g, world, ','.join(sorted(ops)) or '-', ff.get('src', ''), ff.get('len', ''), ff.get('inner', ''), covered,
                    ' '.join(e[8:] for e in eng if r[e] != ''), r['example_cell'], r['example_bytes']])
