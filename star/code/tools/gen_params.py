#!/usr/bin/env python3
"""Build the alignment-parameter table of the fuzz harness from the two source trees (no hand-typed list of names).

  python3 -I tools/gen_params.py <STAR>/source/parametersDefault <rustar>/src/params > harness/params_table.inc

A parameter enters the table when (1) STAR documents it in parametersDefault, (2) rustar declares the same long
option, and (3) it is not in EXCLUDE (files, run control, memory limits, index-time options, other surfaces).
Candidate values: the options STAR documents ("name ... text" lines) for string parameters; for numeric parameters
the default, small values and neighbours of the default, applied to one component at a time for multi-valued ones.
"""
import re, sys, os
star_defaults, rustar_params = sys.argv[1:3]
rnames = set()
for f in os.listdir(rustar_params):
    if f.endswith('.rs'):
        rnames |= set(re.findall(r'long\s*=\s*"([A-Za-z0-9]+)"', open(os.path.join(rustar_params, f)).read()))

EXCLUDE_RE = re.compile(r'^(versionGenome|parametersFiles|sysShell|run.*|genome.*|sjdb.*|readFiles.*|readMapNumber|readNameSeparator'
                        r'|outFileNamePrefix|outTmp.*|outStd|limit.*|inputBAMfile|bam.*|solo.*|var.*|wasp.*|outSAMtype|outBAM.*'
                        r'|outWig.*|outSAMattrRGline|outSAMheader.*|outMultimapperOrder|outSAMorder|twopass1readsN|quantTranscriptome.*'
                        r'|chimOutType|chimOutJunctionFormat|chimMultimapNmax|clipAdapterType|readStrand'
                        r'|outSAMfilter|quantMode|soloX)$')
# quantMode / chimeric output are switched by dedicated header bits of the fuzz input, not by this table.
EXTRA = {  # value lists the documentation does not give in "name ... text" form
    'outSAMattributes': ['Standard', 'All', 'None', 'NH HI AS nM NM MD jM jI MC ch', 'NH HI AS nM XS', 'NH HI', 'AS nM', 'NH HI AS nM NM MD jM jI XS MC',
                         'NH HI AS nM GX GN', 'Standard XS', 'NH NH HI', 'All MC'],
    'outSAMunmapped': ['None', 'Within', 'Within KeepPairs'],
    'outSAMstrandField': ['None', 'intronMotif'],
    'outFilterIntronMotifs': ['None', 'RemoveNoncanonical', 'RemoveNoncanonicalUnannotated'],
    'outFilterIntronStrands': ['RemoveInconsistentStrands', 'None'],
    'outSJfilterReads': ['All', 'Unique'],
    'outFilterType': ['Normal', 'BySJout'],
    'alignEndsType': ['Local', 'EndToEnd', 'Extend5pOfRead1', 'Extend5pOfReads12'],
    'outSAMprimaryFlag': ['OneBestScore', 'AllBestScore'],
    'outSAMtlen': ['1', '2'],
    'outReadsUnmapped': ['None', 'Fastx'],
    'twopassMode': ['None', 'Basic'],
    'outSAMmode': ['Full', 'NoQS'],
    'peOverlapNbasesMin': ['0', '1', '5', '10', '20'],
    'peOverlapMMp': ['0.01', '0', '0.1', '0.5'],
    'clip3pAdapterSeq': ['-', 'AGATCGGAAGAGC', 'AAAAAAAAAA', 'CTGTCTCTTATA', 'polyA'],
    'readQualityScoreBase': ['33', '64'],
    'outSAMreadID': ['Standard', 'Number'],
    'outSJtype': ['Standard', 'None'],
    'outSAMattrIHstart': ['1', '0', '2', '100', '2147483647', '2147483648'],
    'chimSegmentMin': ['0', '12', '20'],
}
params = []; cur = None
for line in open(star_defaults):
    m = re.match(r'^([a-zA-Z][A-Za-z0-9]+)\s+(.*\S)\s*$', line)
    if m and not line.startswith(' '):
        cur = dict(name=m.group(1), default=m.group(2).strip(), type='', opts=[]); params.append(cur); continue
    if cur is None: continue
    t = re.match(r'^\s+((?:u?int|real|double|string)(?:\(s\))?)[\s:>=0-9]*:', line)
    if t and not cur['type']: cur['type'] = t.group(1); continue
    o = re.match(r'^\s+(\S+)\s+\.\.\.\s', line)
    if o: cur['opts'].append(o.group(1))

def num_candidates(default, real):
    try: d = float(default)
    except ValueError: return []
    if real:
        c = [d, 0, 0.01, 0.1, 0.3, 0.5, 0.66, 0.9, 1.0, d / 2, min(1.0, d * 2) if d <= 1 else d * 2]
        out = []
        for v in c:
            s = ('%g' % v)
            if s not in out: out.append(s)
        return out
    d = int(d)
    c = [d, 0, 1, 2, 3, 5, 10, d - 1, d + 1, d // 2, d * 2, 20, 50, 100, 1000]
    if d < 0: c += [-1, -2, -10]
    out = []
    for v in c:
        if v < 0 and d >= 0: continue
        if str(v) not in out: out.append(str(v))
    return out

table = []; skipped = []
for p in params:
    n = p['name']
    if n not in rnames and n not in ('outSAMattributes', 'outSAMunmapped'): skipped.append((n, 'not in rustar')); continue
    if EXCLUDE_RE.match(n): skipped.append((n, 'excluded')); continue
    if n in EXTRA: vals = EXTRA[n]
    else:
        ty = p['type']; comps = p['default'].split()
        if ty.startswith('string'):
            vals = [o for o in p['opts'] if not o.startswith('<') and o not in ('-',)] or []
            if p['default'] not in vals: vals = [p['default']] + vals
            if len(vals) < 2: skipped.append((n, 'string without documented options')); continue
        else:
            real = ty.startswith(('real', 'double'))
            vals = [p['default']]
            for i, comp in enumerate(comps):
                for v in num_candidates(comp, real)[1:]:
                    s = ' '.join(comps[:i] + [v] + comps[i + 1:])
                    if s not in vals: vals.append(s)
            if len(comps) > 1:   # all components together
                for v in num_candidates(comps[0], real)[1:6]:
                    s = ' '.join([v] * len(comps))
                    if s not in vals: vals.append(s)
            if len(vals) < 2: skipped.append((n, 'no numeric candidates')); continue
    if re.search(r'(Nbits|Nbins)$', n): vals = [v for v in vals if all(int(x) <= 20 for x in v.split())]
    table.append((n, vals[:24]))
print('// generated by tools/gen_params.py - do not edit')
print('static const ParamDef PARAMS[] = {')
for n, vals in table:
    print('  {"%s", {%s}},' % (n, ', '.join('"%s"' % v for v in vals)))
print('};')
sys.stderr.write('table: %d params\n' % len(table))
for n, why in skipped: sys.stderr.write('  skip %-36s %s\n' % (n, why))
