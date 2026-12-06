#!/usr/bin/env python3
"""Match fuzz groups against the 119 known divergences (and back).
  python3 -I tools/label.py <known_reach.tsv> <results dir> [more results dirs] > labelled_groups.tsv
  (also writes known_rediscovery.tsv next to the first results dir)

A group is surface/layout [minimal changed parameters] | kind of difference. The matching is by RULE, not by
root-cause analysis: a known item matches a group when the group's minimal parameters contain the item's trigger
parameters and the kind of difference is one the item describes. It says "same trigger and compatible symptom",
which is necessary for being the same bug and not sufficient. Groups without any match are candidates for new
differences. Items whose detection would need the content of the input (raw-file surfaces) are matched on the
error-message template or left to manual inspection (rule 'manual').
"""
import collections, csv, os, re, sys
known_tsv, dirs = sys.argv[1], sys.argv[2:]
K = {r['id']: r for r in csv.DictReader(open(known_tsv), delimiter='\t')}
# id -> (surface, layout or '', required parameters (all must be in the minimal set; '' = default parameters), regex on kind)
R = {
 'H1':   ('align', 'PE', 'alignEndsType', r'mapped only|one mate unmapped'),
 'R1':   ('align', 'PE', '', r'one mate unmapped'),
 'R2':   ('align', '', 'alignEndsType', r'different alignment|mapped only|number of records|unmapped categories'),
 'R3':   ('align', 'PE', 'alignEndsType', r'different alignment'),
 'F1':   ('align', 'PE', 'alignMatesGapMax', r'SAM|SJ'),
 'F2':   ('align', '', 'alignIntronMax|alignIntronMin', r'SAM|SJ'),
 'F3':   ('align', '', 'scoreGap', r'SAM|SJ'),
 'F4':   ('align', '', 'seedSearchLmax', r'SAM|SJ|LOG'),
 'F5':   ('align', '', 'outSAMmultNmax', r'tagNH'),
 'F6':   ('align', '', 'outSAMtlen', r'TLEN'),
 'F7':   ('align', 'PE', 'peOverlapNbasesMin', r'FLAG|tagAS'),
 'F8':   ('align', '', 'outFilterMatchNmin', r'mapped only|unmapped'),
 'F9':   ('align', '', 'outSAMmode outSAMunmapped', r'QUAL'),
 'Y1-1': ('align', '', 'outSAMmultNmax', r'mapped only|unmapped categories|number of records'),
 'Y4-1': ('align', '', 'winBinNbits', r'SAM|SJ|LOG'),
 'Y5-3': ('align', '', 'outSAMprimaryFlag outSAMflagOR', r'FLAG'),
 'Y5-6': ('align', 'PE', '', r'one mate unmapped\): record order'),
 'Y5-7': ('align', '', 'outReadsUnmapped', r'unmapped[12]'),
 'Y7-2': ('align', 'PE', 'quantMode', r'genecounts'),
 'Y7-5': ('align', '', 'chimSegmentMin', r'chimjunc'),
 'Y7-6': ('align', '', 'chimSegmentMin', r'chimjunc'),
 'Y8-1': ('align', '', 'clip3pAdapterSeq', r'SAM|LOG'),
 'Y9-2': ('align', 'PE', 'seedPerReadNmax', r'exit|SAM|LOG'),
 'Y9-3': ('align', '', 'seedMapMin', r'SAM|SJ|LOG'),
 'Y9-4': ('align', '', '', r'LOG: .*unmapped categories'),
 'Y10-2':('align', '', '', r'^LOG: mismatch rate$'),
 'Y10-5':('align', 'PE', '', r'^SAM: record order'),
 'Y14-2':('align', 'PE', 'peOverlapNbasesMin', r'LOG: .*lengths and rates'),
 'Y14-3':('align', 'PE', 'peOverlapNbasesMin', r'SAM'),
 'Y15-1':('align', '', 'outSAMattributes', r'tag'),
 'Y15-2':('align', '', 'readQualityScoreBase', r'QUAL'),
 'Y15-4':('align', '', 'outSAMattributes', r'tag-G[XN]'),
 'Y15-9':('align', '', 'outSAMattrIHstart', r'tagHI'),
 'Y12-11':('fastq', '', '', r'rustar=err,rmsg:Error: I\* error: invalid name prefix'),
 'Y5-4': ('fastq', '', '', r'same alignment, .*SEQ'),
 'Y5-1': ('fastq', '', '', r'FLAG'),
 'Y3-5': ('gtf', '', '', r'Exon missing transcript_id'),
 'X1-2': ('gtf', '', '', r'donor underflows'),
 'X1-3': ('fasta', '', '', r'^idx:SAindex$'),
 'Y6-2': ('solo', '', 'soloUMIlen', r'solo:'),
 'Y6-4': ('solo', '', 'soloCBmatchWLtype', r'solo:'),
 'Y13-1':('solo', '', 'soloMultiMappers', r'solo:'),
 'Y13-2':('solo', '', 'soloMultiMappers', r'solo:'),
 'Y13-3':('solo', '', 'soloMultiMappers', r'solo:'),
 'Y13-6':('solo', '', 'soloMultiMappers soloUMIfiltering', r'solo:'),
 'Y13-4':('solo', '', 'soloUMIfiltering soloUMIdedup', r'solo:'),
 'Y13-7':('solo', '', 'soloCellFilter', r'solo:'),
 'Y6-3': ('solo', '', '', r'solo:.*filtered'),
}
MANUAL = 'Y2-1 X1-6 Y9-1 Y14-1 Y12-1 Y12-2 Y12-3 Y12-4 Y12-12 Y12-13 Y12-14 Y3-1 Y3-2 Y3-3 Y3-4 Y3-7 Y12-6 Y12-7 Y12-8 Y12-9'.split()

def parse(k):
    m = re.match(r'(\S+)/(PE|SE) \[(.*?)\] \| (.*)$', k)
    return m.groups() if m else (k, '', '', '')

groups = {}
for d in dirs:
    for r in csv.DictReader(open(os.path.join(d, 'groups.tsv')), delimiter='\t'):
        g = groups.setdefault(r['key'], dict(r, runs=[]))
        g['runs'].append(os.path.basename(d.rstrip('/')))
        for k in r:
            if k.startswith('first_s_') and r[k] != '' and (g.get(k, '') == '' or int(r[k]) < int(g[k])): g[k] = r[k]
found = collections.defaultdict(list)
out = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
engines = sorted({k for g in groups.values() for k in g if k.startswith('first_s_')})
out.writerow(['group', 'surface', 'layout', 'params', 'kind', 'label', 'known_ids', 'runs'] + engines)
for key, g in sorted(groups.items()):
    su, lay, par, kind = parse(key)
    P = set(par.split())
    ids = []
    for i, (s, l, req, rx) in R.items():
        if s != su or (l and l != lay): continue
        alts = [set(a.split('+')) for a in req.split('|')] if '|' in req else [set(req.split())]
        if not any(a <= P for a in alts): continue
        if not req and P: continue                      # a default-parameter item only matches default-parameter groups
        if req and not (P <= set().union(*[set(R[j][2].replace('|', ' ').split()) for j in R])): pass
        if re.search(rx, kind): ids.append(i)
    # parameters of the group that no matched item explains
    explained = set()
    for i in ids: explained |= set(R[i][2].replace('|', ' ').split())
    extra = P - explained
    label = 'matches known' if ids and not extra else ('matches known + other parameters' if ids else 'no rule matches (candidate new)')
    for i in ids:
        if not extra: found[i].append(key)
    out.writerow([key, su, lay, par, kind, label, ' '.join(ids), ' '.join(g['runs'])] + [g.get(e, '') for e in engines])
with open(os.path.join(dirs[0], 'known_rediscovery.tsv'), 'w') as f:
    f.write('id\tfound_by\tdefault_params\tfuzz_surface\trule\tn_matching_groups\tengines\texample_group\n')
    for i, r in K.items():
        rule = 'rule' if i in R else ('manual' if i in MANUAL else ('out of reach' if r['fuzz_surface'] == 'none' else 'no rule'))
        es = sorted({e[8:] for k in found[i] for e in engines if groups[k].get(e, '') != ''})
        f.write('\t'.join([i, r['found_by'], r['default_params'], r['fuzz_surface'], rule, str(len(found[i])), ' '.join(es), found[i][0] if found[i] else '']) + '\n')
