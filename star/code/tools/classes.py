#!/usr/bin/env python3
"""Join cells with their groups and classes.   python3 -I tools/classes.py <runs/TAG>
Writes
  groups.tsv   one row per group (surface/layout [minimal parameters] | kind of difference): engines that found it
               and the first discovery time in seconds per engine (minimum over all cells of the group, including
               cells that inherited the group), number of cells and raw signatures
  classes.tsv  one row per class (group | input features of a minimised case): only cells that were actually
               minimised contribute; the smallest minimised case is the example (<cell>.bin in min_cases.tgz)."""
import collections, csv, os, sys
run = sys.argv[1]
cells = {r['cell']: r for r in csv.DictReader(open(os.path.join(run, 'cells.tsv')), delimiter='\t')}
engines = [k[8:] for k in next(iter(cells.values())) if k.startswith('first_s_')]
def new(): return dict(cells=0, sigs=0, first={}, ex=None, surface='')
G = collections.defaultdict(new); C = collections.defaultdict(new)
status = collections.Counter()
for m in csv.DictReader(open(os.path.join(run, 'minimized.tsv')), delimiter='\t'):
    status[m['status']] += 1
    r = cells[m['cell']]
    for key, T in ((m['group_key'], G), (m['class_key'], C)):
        if not key: continue
        c = T[key]; c['cells'] += 1; c['sigs'] += int(r['n_signatures']); c['surface'] = m['surface']
        for e in engines:
            if r['first_s_' + e] != '' and (e not in c['first'] or int(r['first_s_' + e]) < c['first'][e]): c['first'][e] = int(r['first_s_' + e])
        if m['min_bytes']:
            b = int(m['min_bytes'])
            if c['ex'] is None or b < c['ex'][0]: c['ex'] = (b, m['cell'], m['minimal_signature'], m['features'])
for name, T in (('groups.tsv', G), ('classes.tsv', C)):
    with open(os.path.join(run, name), 'w') as f:
        f.write('key\tsurface\tn_cells\tn_signatures\t' + '\t'.join('first_s_' + e for e in engines) + '\tn_engines\texample_cell\texample_bytes\texample_signature\texample_features\n')
        for k, c in sorted(T.items()):
            ex = c['ex'] or ('', '', '', '')
            f.write('\t'.join([k, c['surface'], str(c['cells']), str(c['sigs'])] + [str(c['first'].get(e, '')) for e in engines] +
                              [str(len(c['first'])), ex[1], str(ex[0]), ex[2], ex[3]]) + '\n')
print('cells:', dict(status))
for name, T in (('groups', G), ('classes', C)):
    print('%s: %d' % (name, len(T)))
    for s in sorted({c['surface'] for c in T.values()}):
        cs = [c for c in T.values() if c['surface'] == s]
        print('  %-6s %5d;  per engine: %s' % (s, len(cs), ', '.join('%s %d' % (e, sum(1 for c in cs if e in c['first'])) for e in engines)))
