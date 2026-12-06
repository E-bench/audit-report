#!/usr/bin/env python3
# Builds experiment variants of the reproducers. usage: mkexp.py <main1_solo dir> <out dir>
import sys, os, shutil, re, itertools
src, out = sys.argv[1], sys.argv[2]
def fa(p):
    d={};n=None
    for l in open(p):
        l=l.strip()
        if l.startswith('>'): n=l[1:].split()[0]; d[n]=[]
        else: d[n].append(l)
    return {k:''.join(v) for k,v in d.items()}
def fq(p):
    L=open(p).read().split('\n'); return [[L[i][1:],L[i+1],L[i+3]] for i in range(0,len(L)-3,4) if L[i].startswith('@')]
def wfq(p,recs):
    open(p,'w').write(''.join('@%s\n%s\n+\n%s\n'%(n,s,q) for n,s,q in recs))
def mk(name, cell, cdna=None, bc=None, runsed=None, wl=None, note=''):
    d=os.path.join(out,name); shutil.rmtree(d,ignore_errors=True); os.makedirs(d)
    for f in ['genome.fa','annotation.gtf','whitelist.txt']: shutil.copy(os.path.join(src,cell,f),d)
    c=fq(os.path.join(src,cell,'cdna.fq')); b=fq(os.path.join(src,cell,'barcode.fq'))
    if cdna: c=cdna(c)
    if bc: b=bc(b)
    assert len(c)==len(b)
    wfq(os.path.join(d,'cdna.fq'),c); wfq(os.path.join(d,'barcode.fq'),b)
    if wl:
        t=wl(open(os.path.join(d,'whitelist.txt')).read()); open(os.path.join(d,'whitelist.txt'),'w').write(t)
    r=open(os.path.join(src,cell,'run.sh')).read()
    # neutralise the alignment-level cause Y4-1 (winBinNbits) in every experiment
    r=r.replace('--runMode alignReads','--runMode alignReads --winBinNbits 10')
    if runsed:
        for a,bb in runsed: 
            assert re.search(a,r), (name,a)
            r=re.sub(a,bb,r)
    open(os.path.join(d,'run.sh'),'w').write(r); os.chmod(os.path.join(d,'run.sh'),0o755)
    open(os.path.join(d,'NOTE.txt'),'w').write('from %s: %s\n'%(cell,note))
I=lambda q:'I'*len(q)
# ---- A: RC-O6 (binarySearch2 -2) on c446569
g=fa(os.path.join(src,'c446569/genome.fa'))['ctg19']
mk('A0_orig','c446569',note='original (r1 junction 101..270, same donor as the only SJ.out.tab junction 101..220)')
def a1(c): c[1][1]=g[47:90]+g[270:337]; c[1][2]=I(c[1][1]); return c
mk('A1_donor91','c446569',cdna=a1,note='r1 junction moved to donor 91 (below the first SJ start): binarySearch2 returns -1')
def a2(c): c[1][1]=g[67:110]+g[270:337]; c[1][2]=I(c[1][1]); return c
mk('A2_donor111','c446569',cdna=a2,note='r1 junction moved to donor 111 (above the last SJ start): binarySearch2 returns -1')
mk('A3_no_r0','c446569',cdna=lambda c:c[1:],bc=lambda b:b[1:],note='r0 removed: SJ.out.tab empty, N==0 -> -1')
mk('A4_GeneSJ','c446569',runsed=[(r'--soloFeatures SJ',r'--soloFeatures Gene SJ')],note='original with --soloFeatures Gene SJ')
# ---- B: RC-O5 (SJ + MultiGeneUMI) on c463737
mk('B0_orig','c463737',note='original: one read crossing 2 SJ.out.tab junctions, MultiGeneUMI')
mk('B1_nofilter','c463737',runsed=[(r' --soloUMIfiltering MultiGeneUMI','')],note='without --soloUMIfiltering')
def b2(c): c.append(['r1',c[0][1][:230],c[0][2][:230]]); return c
def b2b(b): b.append(['r1',b[0][1],b[0][2]]); return b
mk('B2_second_read','c463737',cdna=b2,bc=b2b,note='+ a second read, same CB+UMI, crossing only the first junction: STAR keeps junction 1 (2 reads) and kills junction 2 (1 read)')
def b3(c): c[0][1]=c[0][1][:230]; c[0][2]=c[0][2][:230]; return c
mk('B3_one_junction','c463737',cdna=b3,note='the read crosses only one junction: no multi-junction UMI')
mk('B4_SJonly','c463737',runsed=[(r'--soloFeatures Gene SJ',r'--soloFeatures SJ')],note='--soloFeatures SJ alone (RC-O7: Gene/ tree)')
mk('B5_SJonly_nofilter','c463737',runsed=[(r'--soloFeatures Gene SJ',r'--soloFeatures SJ'),(r' --soloUMIfiltering MultiGeneUMI','')],note='--soloFeatures SJ alone, no UMI filtering (RC-O7 alone)')
mk('B6_Velocyto_only','c463737',runsed=[(r'--soloFeatures Gene SJ',r'--soloFeatures Velocyto'),(r' --soloUMIfiltering MultiGeneUMI','')],note='--soloFeatures Velocyto alone')
mk('B7_MultiGeneUMI_All','c463737',runsed=[(r'MultiGeneUMI',r'MultiGeneUMI_All')],note='MultiGeneUMI_All (DIVERGENCE 1.2) on SJ')
# ---- D: RC-O9 (whitelist length) on c387960
mk('D0_orig','c387960',note='original: 16-nt whitelist, --soloCBlen 15 --soloBarcodeReadLength 0')
mk('D1_cblen17','c387960',runsed=[(r'--soloCBlen 15',r'--soloCBlen 17')],note='--soloCBlen 17 with a 16-nt whitelist')
mk('D2_wl15','c387960',wl=lambda t:''.join(l[:15]+'\n' for l in t.split('\n') if l),note='whitelist cut to 15 nt: lengths agree')
def d3(b): b[0][1]=b[0][1][:25]; b[0][2]=b[0][2][:25]; return b
mk('D3_no_brl','c387960',bc=d3,runsed=[(r' --soloBarcodeReadLength 0','')],note='25-nt barcode read (= CB 15 + UMI 10), default --soloBarcodeReadLength')
mk('D4_cblen16','c387960',runsed=[(r'--soloCBlen 15',r'--soloCBlen 16')],note='--soloCBlen 16: lengths agree')
# ---- E: RC-O8 on c388668
mk('E0_orig','c388668',note='original: --soloFeatures GeneFull_Ex50pAS')
mk('E1_ExonOverIntron','c388668',runsed=[(r'GeneFull_Ex50pAS',r'GeneFull_ExonOverIntron')],note='--soloFeatures GeneFull_ExonOverIntron')
mk('E2_GeneFull','c388668',runsed=[(r'GeneFull_Ex50pAS',r'GeneFull')],note='--soloFeatures GeneFull')
# ---- F: Y6-2 on c407768 (UMI len 11; r0 TGCAGTACTTA, r1 TGCAGAACTTA)
def setumi(i,u):
    def f(b):
        assert len(u)==11; b[i][1]=b[i][1][:16]+u; return b
    return f
mk('F0_orig','c407768',note='original: UMIs differ at base 5 (0-based) T/A, both bits')
mk('F1_lastbase','c407768',bc=setumi(1,'TGCAGTACTTT'),note='UMIs differ at the last base (lower half) A/T')
mk('F2_onebit','c407768',bc=setumi(1,'TGCAGGACTTA'),note='UMIs differ at base 5 T/G (one bit)')
mk('F3_base0_AT','c407768',bc=setumi(1,'AGCAGTACTTA'),note='UMIs differ at base 0 T/A (both bits)')
mk('F4_base0_CG','c407768',bc=lambda b: setumi(0,'CGCAGTACTTA')(setumi(1,'GGCAGTACTTA')(b)),note='UMIs differ at base 0 C/G (both bits)')
# STAR emulation to find a 2-mismatch pair that STAR's graph test accepts for L=11
enc={'A':0,'C':1,'G':2,'T':3}
def pack(u):
    v=0
    for ch in u: v=(v<<2)|enc[ch]
    return v
def swap(v,L):
    lo=(1<<L)-1; return ((v&lo)<<L)|(v>>L)
def ctz(x): return (x&-x).bit_length()-1
def one(x,L): return x!=0 and x<=(1<<L)-1 and (x>>((ctz(x)//2)*2))<=3
def star1mm(a,b,L=11): return one(a^b,L) or one(swap(a,L)^swap(b,L),L)
base='TGCAGTACTTA'; found=None
for i in range(10):
    for x in 'ACGT':
        for y in 'ACGT':
            u=base[:i]+x+y+base[i+2:]
            nd=sum(1 for p,q in zip(u,base) if p!=q)
            if nd==2 and star1mm(pack(u),pack(base)): found=(i,u); break
        if found: break
    if found: break
print('2MM pair accepted by STAR graph test:',base,found)
mk('F5_two_mismatches','c407768',bc=setumi(1,found[1]),note='UMIs %s / %s differ at two adjacent bases (%d,%d); STAR emulation says the graph test accepts the pair'%(base,found[1],found[0],found[0]+1))
mk('F6_len10','c407768',bc=lambda b:[[n,s[:26],q[:26]] for n,s,q in b],runsed=[(r' --soloUMIlen 11','')],note='--soloUMIlen 10 (UMIs cut to 10 nt; they still differ at base 5 T/A)')
# ---- G: Y13-6 / Y13-3 on c459072 (r0 multi-gene {G4,G11}, r1 unique G11, same CB+UMI)
mk('G0_orig','c459072',note='original: EM + MultiGeneUMI, both reads share CB and UMI')
mk('G1_nofilter','c459072',runsed=[(r' --soloUMIfiltering MultiGeneUMI','')],note='without --soloUMIfiltering: STAR does not skip the multi-gene UMI (expect Y13-3 values)')
def g2(b): b[1][1]=b[1][1][:16]+'CCATCGTCGA'; return b
mk('G2_other_umi','c459072',bc=g2,note='r1 gets another UMI (2 mismatches away): the multi-gene UMI is no longer among the unique-gene UMIs')
mk('G3_uniform','c459072',runsed=[(r'--soloMultiMappers EM',r'--soloMultiMappers Uniform')],note='Uniform instead of EM')
def d5(b): b[0][1]='AATTTGGTGATCGCT'+b[0][1][15:]; return b
mk('D5_suffix_match','c387960',bc=d5,note='the 15-nt CB equals the last 15 bases of whitelist entry AAATTTGGTGATCGCT (a leading A packs to 0)')
mk('B8_MultiGeneUMI_CR','c463737',runsed=[(r'--soloUMIfiltering MultiGeneUMI',r'--soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR')],note='CellRanger-style filtering (MultiGeneUMI_CR + 1MM_CR) on SJ')
