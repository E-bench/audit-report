#!/usr/bin/env python3
"""Confirm on the reference binaries and minimise stored inputs, cell by cell, then name groups and classes.

  python3 -I tools/minimize.py <runs/TAG> <workdir> [jobs=16]

Needs cells.tsv (tools/triage.py) and the environment of srf_tool for the reference binaries (SRF_WORLDS,
SRF_STAR, SRF_RUSTAR; SRF_SURFACE is set per cell). A cell is (surface, layout, kind of difference, changed
parameters) with its smallest stored input.

Most changed parameters of a fuzz input are irrelevant to the difference it shows, so cells are processed by
increasing number of changed parameters, and a cell is NOT run when its parameter set contains a parameter set
already found minimal for the same (surface, layout, kind) as a proper subset: it inherits that group. Otherwise:
  1. replay on the reference binaries: does a difference of the same kind appear?          (confirmed)
  2. srf_tool min: drop reads, parameters, operations and non-default read features while it remains
  3. group = surface/layout [minimal parameters] | kind ;  class = group | input features of the minimised case
Limitation: a second cause that needs a superset of an already minimal parameter set and shows the same kind is
not separated.

Writes <runs/TAG>/minimized.tsv and min_cases.tgz (the minimised inputs, <cell>.bin).
"""
import collections, csv, os, random, re, subprocess, sys, tarfile
from concurrent.futures import ThreadPoolExecutor
run, work = sys.argv[1:3]
jobs = int(sys.argv[3]) if len(sys.argv) > 3 else 16
PER_GROUP_KIND = int(os.environ.get('PER_KIND', '1500'))   # at most this many cells are run per (surface, layout, kind)
tool = os.environ.get('SRF_TOOL') or os.path.join(os.environ['SRF'], 'bin', 'srf_tool')
rows = [r for r in csv.DictReader(open(os.path.join(run, 'cells.tsv')), delimiter='\t') if r['example_archive']]
os.makedirs(work, exist_ok=True)

def extract(batch):
    by_arch = collections.defaultdict(dict)
    for r in batch: by_arch[r['example_archive']][r['example_member']] = r
    for arch, want in by_arch.items():
        with tarfile.open(arch) as tf:
            for ti in tf:
                if ti.name in want: open(os.path.join(work, want[ti.name]['cell'] + '.in'), 'wb').write(tf.extractfile(ti).read())

def feat_key(feat):
    return ' '.join(w for w in feat.split() if not w.startswith('reads='))

def one(r):
    h = r['cell']; inp = os.path.join(work, h + '.in'); out = os.path.join(work, h + '.bin')
    env = dict(os.environ, SRF_SURFACE=r['surface'], SRF_WORK=os.path.join(work, 'w_' + h), SRF_FIND='')
    def sigs(path):   # [(signature, kind, unqualified kind)]
        p = subprocess.run([tool, 'sig', path], env=env, capture_output=True, text=True, timeout=1800)
        return [tuple(l.split('\t')[1:4]) for l in p.stdout.strip().split('\n') if l.count('\t') >= 3]
    try:
        s0 = sigs(inp)
        # the cell is keyed by the unqualified kind; the replay gives the qualified one, which is what is minimised
        kind = next((k for sg, k, k0 in s0 if k0 == r['kind']), '')
        confirmed = bool(kind)
        msig = feat = ''
        if confirmed:
            subprocess.run([tool, 'min', inp, out, kind], env=env, capture_output=True, text=True, timeout=3600)
            if os.path.exists(out):
                msig = next((sg for sg, k, k0 in sigs(out) if k == kind), '')
        if msig and r['surface'] in ('align', 'solo'):
            p = subprocess.run([tool, 'feat', out], env=env, capture_output=True, text=True, timeout=600)
            feat = p.stdout.strip().split('\t')[-1] if '\t' in p.stdout else ''
        return dict(cell=h, status='yes' if confirmed else 'no', msig=msig, feat=feat, kind=kind, bytes=str(os.path.getsize(out)) if os.path.exists(out) else '',
                    other=' || '.join(k for sg, k, k0 in s0)[:300] if not confirmed else '')
    except Exception as e:
        return dict(cell=h, status='error', msig='', feat='', kind='', bytes='', other=str(e)[:200])
    finally:
        subprocess.run(['rm', '-rf', os.path.join(work, 'w_' + h), inp])

def pset(s): return frozenset(s.split())
known = collections.defaultdict(list)     # (surface, layout, kind) -> minimal parameter sets found
ran = collections.Counter()
res = {}
by_size = collections.defaultdict(list)
for r in rows: by_size[len(pset(r['params']))].append(r)
rnd = random.Random(1)
for size in sorted(by_size):
    level = by_size[size]; rnd.shuffle(level)
    while level:
        batch = []; rest = []
        for r in level:
            gk = (r['surface'], r['layout'], r['kind']); P = pset(r['params'])
            hit = next((mk for mk in sorted(known[gk], key=lambda mk: len(mk[0])) if mk[0] < P), None)   # strict: equal sets are other feature variants
            if hit is not None: res[r['cell']] = dict(cell=r['cell'], status='inherited', msig='', feat='', bytes='', other='', inherit=hit)
            elif ran[gk] >= PER_GROUP_KIND: res[r['cell']] = dict(cell=r['cell'], status='skipped', msig='', feat='', bytes='', other='limit per kind reached')
            elif sum(1 for b in batch if (b['surface'], b['layout'], b['kind']) == gk) >= 24: rest.append(r)   # let a few finish first
            else: batch.append(r); ran[gk] += 1
        if not batch: break
        extract(batch)
        with ThreadPoolExecutor(jobs) as ex: out = list(ex.map(one, batch))
        byc = {r['cell']: r for r in batch}
        for o in out:
            res[o['cell']] = o
            if o['msig']:
                r = byc[o['cell']]; m = pset(re.match(r'\S+ \[(.*?)\] ', o['msig']).group(1))
                gk = (r['surface'], r['layout'], r['kind'])
                if (m, o['kind']) not in known[gk]: known[gk].append((m, o['kind']))
        level = rest
        sys.stderr.write('size %d: ran %d, %d left at this size\n' % (size, len(out), len(level)))

def group_of(r, params, kind): return '%s/%s [%s] | %s' % (r['surface'], r['layout'], ' '.join(sorted(params)), kind)
with open(os.path.join(run, 'minimized.tsv'), 'w') as f:
    f.write('cell\tsurface\tlayout\tparams_fuzz\tkind\tstatus\tminimal_signature\tmin_bytes\treference_shows_instead\tfeatures\tgroup_key\tclass_key\n')
    for r in rows:
        o = res[r['cell']]; group = cls = ''
        if o['status'] == 'inherited': group = group_of(r, o['inherit'][0], o['inherit'][1])
        elif o['msig']:
            group = group_of(r, pset(re.match(r'\S+ \[(.*?)\] ', o['msig']).group(1)), o['kind'])
            cls = group + (' | ' + feat_key(o['feat']) if o['feat'] else '')
        f.write('\t'.join([r['cell'], r['surface'], r['layout'], r['params'], r['kind'], o['status'], o['msig'], o['bytes'], o['other'], o['feat'], group, cls]) + '\n')
with tarfile.open(os.path.join(run, 'min_cases.tgz'), 'w:gz') as tf:
    for c in res:
        p = os.path.join(work, c + '.bin')
        if os.path.exists(p): tf.add(p, arcname=c + '.bin')
n = collections.Counter(o['status'] for o in res.values())
print('cells: %d  %s' % (len(rows), dict(n)))
