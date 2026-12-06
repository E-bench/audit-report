#!/usr/bin/env python3
"""Compare engines on one campaign.   python3 -I tools/engines.py <results dir> [labelled_groups.tsv]

Unit: a group (surface/layout [minimal changed parameters] | kind of difference). An engine "found" a group when
any of its nodes stored an input whose cell belongs to the group; the time is seconds of fuzzing until the first
such input. With a labelled file (tools/label.py) the counts are split into groups that match a known item and
groups that match none."""
import collections, csv, os, sys
d = sys.argv[1]
G = list(csv.DictReader(open(os.path.join(d, 'groups.tsv')), delimiter='\t'))
lab = {}
if len(sys.argv) > 2:
    lab = {r['group']: r['label'] for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}
eng = [k[8:] for k in G[0] if k.startswith('first_s_')]
for s in sorted({g['surface'] for g in G}):
    gs = [g for g in G if g['surface'] == s]
    act = [e for e in eng if any(g['first_s_' + e] != '' for g in gs)]
    if not act: continue
    print('== %s: %d groups in the union' % (s, len(gs)))
    print('   %-10s %7s %7s %9s %9s %9s %9s  %s' % ('engine', 'groups', 'only', '<=60s', '<=600s', '<=3600s', 'median_s', 'known/new' if lab else ''))
    for e in act:
        f = [g for g in gs if g['first_s_' + e] != '']
        t = sorted(int(g['first_s_' + e]) for g in f)
        only = sum(1 for g in f if all(g['first_s_' + o] == '' for o in act if o != e))
        kn = ''
        if lab:
            c = collections.Counter('new' if lab.get(g['key'], '').startswith('no rule') else 'known' for g in f)
            kn = '%d/%d' % (c['known'], c['new'])
        print('   %-10s %7d %7d %9d %9d %9d %9s  %s' % (e, len(f), only, sum(1 for x in t if x <= 60), sum(1 for x in t if x <= 600),
              sum(1 for x in t if x <= 3600), t[len(t) // 2] if t else '-', kn))
    n = collections.Counter(sum(1 for e in act if g['first_s_' + e] != '') for g in gs)
    print('   found by k engines: ' + ', '.join('%d:%d' % (k, n[k]) for k in sorted(n)))
