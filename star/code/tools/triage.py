#!/usr/bin/env python3
"""Aggregate the findings archives of a campaign.   python3 -I tools/triage.py <runs/TAG> [more run dirs]

Reads find_<engine>_<surface>_<job>.tgz (written by scripts/campaign.sh) without unpacking them.
Writes next to the first run directory:
  buckets.tsv   one row per raw signature (surface, layout, changed parameters, atoms): its kind of difference,
                seconds from campaign start to first discovery per engine and per job, one stored input
  cells.tsv     stored inputs grouped by (surface, layout, kind, changed parameters, input features of the diverging
                read when the harness recorded them): what the minimiser works on
Needs $SRF/bin/srf_tool for the kind of difference (srf_tool kind).
"""
import collections, os, re, subprocess, sys, tarfile
runs = sys.argv[1:]
B = {}      # sighash -> signature, first time per engine / job
E = {}      # (sighash, features) -> first time per engine, smallest stored input
def fkey(feat): return ' '.join(w for w in feat.split() if not w.startswith('reads='))
for run in runs:
    for fn in sorted(os.listdir(run)):
        m = re.match(r'find_([a-z-]+)_([a-z]+)_(\d+)\.tgz$', fn)
        if not m: continue
        engine, surface, job = m.groups()
        try: tf = tarfile.open(os.path.join(run, fn))
        except Exception as e: sys.stderr.write('skip %s: %s\n' % (fn, e)); continue
        start = None; sigs = {}; bins = collections.defaultdict(list); feats = collections.defaultdict(dict)
        try:
            for ti in tf:
                parts = ti.name.split('/')
                if ti.name == 'find/START': start = int(tf.extractfile(ti).read().split()[0])
                elif len(parts) != 3: continue
                elif parts[2] == 'sig.txt':
                    sigs[parts[1]] = (tf.extractfile(ti).read().decode('utf-8', 'replace').split('\n', 1)[0], ti.mtime)
                elif parts[2] == 'feats.txt':   # written by newer harness builds: stored file -> input features of the diverging read
                    for l in tf.extractfile(ti).read().decode('utf-8', 'replace').split('\n'):
                        if '\t' in l: feats[parts[1]][l.split('\t')[0]] = fkey(l.split('\t')[1])
                elif parts[2].endswith('.bin'): bins[parts[1]].append((ti.size, ti.mtime, ti.name, parts[2]))
        except Exception as e: sys.stderr.write('truncated %s: %s\n' % (fn, e))
        for h, (sig, mt) in sigs.items():
            b = B.setdefault(h, dict(sig=sig, first={}, jobs={}))
            t = mt - start if start else -1
            if engine not in b['first'] or t < b['first'][engine]: b['first'][engine] = t
            b['jobs'][engine + ':' + job] = t
            for size, bmt, name, base in bins[h]:
                feat = feats[h].get(base, '')
                e = E.setdefault((h, feat), dict(first={}, ex=None))
                bt = (bmt - start if start else -1) if feat else t   # old archives: the signature's time
                if engine not in e['first'] or bt < e['first'][engine]: e['first'][engine] = bt
                if e['ex'] is None or size < e['ex'][0]: e['ex'] = (size, os.path.join(run, fn), name)
engines = sorted({e for b in B.values() for e in b['first']})
OKMSG = re.compile(r'^(EXITING|Fatal |FATAL|BUG:|Error:|error:|ERROR|panic@(src/|/)[\w./:-]+$)')
def parse(sig):
    m = re.match(r'(\S+)/(PE|SE) \[(.*?)\] (.*)$', sig)
    if not m: return (sig, '', '', '')
    su, lay, par, at = m.groups()
    # error text that does not start like an error report of the program is input text echoed back (campaigns run
    # with older harness builds took any line containing "error"): keep the exit classes only
    mm = re.match(r'(exit:[^,]*(?:,rustar=[^,]*)?),([rs])msg:(.*)$', at)
    if mm and not OKMSG.match(mm.group(3)): at = mm.group(1) + (',rmsg:panic' if mm.group(3).startswith('panic@') else '')
    return (su, lay, par, at)
atoms = sorted({parse(b['sig'])[3] for b in B.values()})
tool = os.environ.get('SRF_TOOL') or os.path.join(os.environ['SRF'], 'bin', 'srf_tool')
kinds = subprocess.run([tool, 'kind'], input='\n'.join(atoms) + '\n', capture_output=True, text=True).stdout.split('\n')
kind = dict(zip(atoms, kinds))
out = runs[0]
cells = collections.defaultdict(lambda: dict(n=0, first={}, ex=None))
with open(os.path.join(out, 'buckets.tsv'), 'w') as f:
    f.write('sighash\tsurface\tlayout\tparams\tatoms\tkind\t' + '\t'.join('first_s_' + e for e in engines) + '\tjobs\n')
    for h, b in sorted(B.items(), key=lambda kv: kv[1]['sig']):
        su, lay, par, at = parse(b['sig'])
        f.write('\t'.join([h, su, lay, par, at, kind.get(at, at)] + [str(b['first'].get(e, '')) for e in engines] +
                          [' '.join('%s=%d' % x for x in sorted(b['jobs'].items()))]) + '\n')
for (h, feat), e in E.items():
    su, lay, par, at = parse(B[h]['sig'])
    c = cells[(su, lay, kind.get(at, at), par, feat)]; c['n'] += 1
    for en, t in e['first'].items():
        if en not in c['first'] or t < c['first'][en]: c['first'][en] = t
    if e['ex'] and (c['ex'] is None or e['ex'][0] < c['ex'][0]): c['ex'] = e['ex'] + (h,)
with open(os.path.join(out, 'cells.tsv'), 'w') as f:
    f.write('cell\tsurface\tlayout\tkind\tparams\tfeatures_fuzz\tn_signatures\t' + '\t'.join('first_s_' + e for e in engines) + '\texample_sighash\texample_archive\texample_member\n')
    for i, (k, c) in enumerate(sorted(cells.items())):
        ex = c['ex'] or (0, '', '', '')
        f.write('\t'.join(['c%06d' % i, k[0], k[1], k[2], k[3], k[4], str(c['n'])] + [str(c['first'].get(e, '')) for e in engines] + [ex[3], ex[1], ex[2]]) + '\n')
print('engines:', engines)
print('raw signatures: %d   cells (surface, layout, kind, parameters, input features): %d   kinds: %d' % (len(B), len(cells), len({(k[0], k[2]) for k in cells})))
for e in engines:
    print('  %-10s signatures %7d   cells %6d' % (e, sum(1 for b in B.values() if e in b['first']), sum(1 for c in cells.values() if e in c['first'])))
