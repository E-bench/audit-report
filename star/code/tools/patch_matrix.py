#!/usr/bin/env python3
"""Attribute classes to root causes by replaying them with patched rustar builds.

  python3 -I tools/patch_matrix.py <runs/TAG> <workdir> "<patch build names>" [jobs=16]
  a build name "X@Y" replays rustar_X against STAR_Y (a STAR build with the STAR-side defect patches)

For every class of classes.tsv its minimised example (<cell>.bin in min_cases.tgz) is replayed against the
reference STAR and each binary $SRF_BINDIR/rustar_<name> (rustar-aligner with one or several root-cause patches,
see scripts/patch_build.sh). A class is "resolved" by a build when the replay no longer shows a difference of
the class's kind. Writes <runs/TAG>/patch_matrix.tsv (one row per class) and prints per-build totals.
"""
import collections, csv, os, subprocess, sys, tarfile
from concurrent.futures import ThreadPoolExecutor
run, work, names = sys.argv[1], sys.argv[2], sys.argv[3].split()
jobs = int(sys.argv[4]) if len(sys.argv) > 4 else 16
tool = os.environ.get('SRF_TOOL') or os.path.join(os.environ['SRF'], 'bin', 'srf_tool')
bindir = os.environ.get('SRF_BINDIR') or os.path.join(os.environ['SRF'], 'bin')
classes = [r for r in csv.DictReader(open(os.path.join(run, 'classes.tsv')), delimiter='\t') if r['example_cell']]
os.makedirs(work, exist_ok=True)
want = {r['example_cell'] + '.bin' for r in classes}
with tarfile.open(os.path.join(run, 'min_cases.tgz')) as tf:
    for ti in tf:
        if ti.name in want: open(os.path.join(work, ti.name), 'wb').write(tf.extractfile(ti).read())

def kind_of(key):      # class key = surface/layout [params] | kind [| features]
    return key.split(' | ')[1]

def one(r):
    cell = r['example_cell']; f = os.path.join(work, cell + '.bin'); res = {}
    for n in ['ref'] + names:
        rs, _, st = n.partition('@')      # "X@Y": rustar_X against the patched STAR build STAR_Y (STAR-side defects)
        env = dict(os.environ, SRF_SURFACE=r['surface'], SRF_WORK=os.path.join(work, 'w_%s_%s' % (cell, n.replace('@', '_'))), SRF_FIND='',
                   SRF_RUSTAR=os.path.join(bindir, 'rustar_' + rs))
        if st: env['SRF_STAR'] = os.path.join(bindir, 'STAR_' + st)
        try:
            p = subprocess.run([tool, 'sig', f], env=env, capture_output=True, text=True, timeout=900)
            res[n] = sorted({l.split('\t')[2] for l in p.stdout.strip().split('\n') if l.count('\t') >= 3})
        except Exception as e:
            res[n] = ['ERROR ' + str(e)[:60]]
        subprocess.run(['rm', '-rf', env['SRF_WORK']])
    return r, res

with ThreadPoolExecutor(jobs) as ex: out = list(ex.map(one, classes))
tot = collections.Counter(); gres = collections.defaultdict(lambda: collections.defaultdict(list))
with open(os.path.join(run, 'patch_matrix.tsv'), 'w') as f:
    f.write('class_key\tgroup\tsurface\texample_cell\tshown_by_reference\t' + '\t'.join('resolved_by_' + n for n in names) + '\t' +
            '\t'.join('left_with_' + n for n in names) + '\n')
    for r, res in out:
        k = kind_of(r['key']); group = ' | '.join(r['key'].split(' | ')[:2])
        base = k in res['ref']
        row = [r['key'], group, r['surface'], r['example_cell'], 'yes' if base else 'no']
        for n in names:
            ok = base and k not in res[n]
            row.append('1' if ok else '0'); tot[n] += ok; gres[group][n].append(ok)
        for n in names: row.append(' ; '.join(res[n]))     # every kind still shown with that build ('' = identical outputs)
        tot['classes'] += 1; tot['shown'] += base
        f.write('\t'.join(row) + '\n')
print('classes: %d, shown by the reference build: %d' % (tot['classes'], tot['shown']))
for n in names:
    print('  rustar_%-6s resolves %5d classes; %4d groups completely' % (n, tot[n], sum(1 for g in gres.values() if g[n] and all(g[n]))))
print('groups: %d' % len(gres))
