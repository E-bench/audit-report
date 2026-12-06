#!/usr/bin/env python3
"""Summarise a patch matrix (tools/patch_matrix.py):  python3 tools/matrix_summary.py results/main1/patch_matrix3.tsv

Per surface and per patched build: classes and groups in which the difference of the class's kind is gone
("resolved"), and classes / groups whose outputs are completely identical ("identical": no kind left at all).
Then what is left with the last build, by kind and by changed parameter.
"""
import collections, csv, re, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
names = [c[len('resolved_by_'):] for c in rows[0] if c.startswith('resolved_by_')]
last = names[-1]
surf = list(dict.fromkeys(r['surface'] for r in rows))
print('classes %d, groups %d, shown by the reference build %d' % (len(rows), len({r['group'] for r in rows}),
      sum(r['shown_by_reference'] == 'yes' for r in rows)))
for s in surf + ['ALL']:
    rs = [r for r in rows if s == 'ALL' or r['surface'] == s]
    g = collections.defaultdict(list)
    for r in rs: g[r['group']].append(r)
    print('%-5s classes %5d groups %5d' % (s, len(rs), len(g)))
    for n in names:
        res = sum(r['resolved_by_' + n] == '1' for r in rs)
        ident = sum(r['shown_by_reference'] == 'yes' and r['left_with_' + n] == '' for r in rs)
        gres = sum(all(r['resolved_by_' + n] == '1' for r in v) for v in g.values())
        gid = sum(all(r['shown_by_reference'] == 'yes' and r['left_with_' + n] == '' for r in v) for v in g.values())
        print('      %-10s resolved: classes %5d groups %5d | identical: classes %5d groups %5d' % (n, res, gres, ident, gid))
print('\nleft with %s (classes whose outputs are not identical), by remaining kinds:' % last)
for s in surf:
    rs = [r for r in rows if r['surface'] == s and not (r['shown_by_reference'] == 'yes' and r['left_with_' + last] == '')]
    c = collections.Counter(r['left_with_' + last] if r['shown_by_reference'] == 'yes' else '(not shown by the reference build)' for r in rs)
    print('  %s: %d classes' % (s, len(rs)))
    for k, v in c.most_common(14): print('     %5d  %s' % (v, k[:150]))
    p = collections.Counter()
    for r in rs:
        m = re.search(r'\[(.*?)\]', r['group']); ps = m.group(1).split() if m and m.group(1) else ['<default>']
        for x in ps: p[x.split('=')[0]] += 1
    print('     by changed parameter: ' + ', '.join('%s %d' % kv for kv in p.most_common(16)))
