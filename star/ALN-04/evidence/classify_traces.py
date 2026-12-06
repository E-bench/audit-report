import re,sys,os,glob
T=sys.argv[1]
idx={}
for l in open(sys.argv[2]):
    f=l.rstrip('\n').split('\t'); idx[f[0]]=(f[2].split('|')[0].strip().replace('align/','').replace(' []',''), f[2].split('|')[1].strip()[:40], f[3], f[4])
def wins(fn, star):
    W=[]; cur=None; tma=[]
    for l in open(fn, errors='replace'):
        if not l.startswith('DBG'): continue
        if l.startswith('DBG TOO_MANY_ANCHORS'):
            tma.append(l.strip())
        m=re.match(r'DBG WIN (\d+ )?chr=(\d+) str=(\d+).*nWA=(\d+)', l)
        if m:
            cur=[]; W.append(((m.group(2),m.group(3)),cur)); continue
        m=re.match(r'DBG   WA \d+ r=(\d+) len=(\d+) g=(\d+) nrep=(\d+) anchor=(\d+) frag=(\d+) sjA=(\S+)', l)
        if m and cur is not None:
            sj=m.group(7); sj = -1 if sj in('-1','None') else int(re.sub(r'\D','',sj))
            cur.append((int(m.group(1)),int(m.group(2)),int(m.group(3)),sj))
    return W,tma
for c in sorted(idx):
    fs=f'{T}/dbg_{c}_star.txt'; fr=f'{T}/dbg_{c}_rustar.txt'
    if not os.path.exists(fs): continue
    Ws,tma=wins(fs,True); Wr,tmar=wins(fr,False)
    Ws=[w for w in Ws if w[1]]
    note=[]
    if tma: note.append('STAR_TMA:'+';'.join(sorted(set(re.sub(r'.*(anchor=\d+ nrep=\d+).*',r'\1',t) for t in tma))))
    if tmar: note.append('RUSTAR_TMA')
    ds={}; 
    for k,w in Ws: ds.setdefault(k,[]).append(w)
    dr={}
    for k,w in Wr: dr.setdefault(k,[]).append(w)
    nd=0; sjtie=0; othertie=0
    for k in ds:
        for i,w in enumerate(ds[k]):
            if k in dr and i<len(dr[k]):
                w2=dr[k][i]
                if w!=w2:
                    nd+=1
                    if sorted(w)!=sorted(w2): note.append('WA_SET_DIFF')
                    # classify ties in STAR list: adjacent same r with len ascending
                    for a,b in zip(w,w[1:]):
                        if a[0]==b[0] and a[1]<b[1]:
                            if a[3]!=-1 or b[3]!=-1: sjtie+=1
                            else: othertie+=1
            else: note.append('WIN_MISSING_IN_RUSTAR')
    if nd: note.append(f'WA_ORDER_DIFF windows={nd} sjdb_ties={sjtie} other_ties={othertie}')
    print(c, idx[c][0], idx[c][1], idx[c][2], '|', ' '.join(sorted(set(note))))
