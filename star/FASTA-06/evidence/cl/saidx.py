#!/usr/bin/env python3
# decode a STAR SAindex file: prints entries (level, prefix, value, flags)
import sys, struct
def load(p):
    b=open(p,'rb').read()
    nb=struct.unpack('<Q',b[:8])[0]
    starts=struct.unpack('<%dQ'%(nb+1),b[8:8+8*(nb+1)])
    data=b[8+8*(nb+1):]
    return nb,starts,data
def entries(p, gbit=32):
    nb,starts,data=load(p)
    w=gbit+3
    n=starts[nb]
    out=[]
    v=int.from_bytes(data,'little')
    mask=(1<<w)-1
    for i in range(n):
        out.append((v>>(i*w))&mask)
    return nb,starts,out
def name(i,starts):
    for L in range(1,len(starts)):
        if i<starts[L]:
            k=i-starts[L-1]; s=''
            for j in range(L): s='ACGT'[k&3]+s; k>>=2
            return s
def fmt(x,gbit=32):
    return "%d%s%s"%(x&((1<<(gbit+1))-1), ' N' if x>>(gbit+1)&1 else '', ' absent' if x>>(gbit+2)&1 else '')
a=entries(sys.argv[1]); b=entries(sys.argv[2])
print("nbases",a[0],b[0],"n",len(a[2]),len(b[2]))
for i,(x,y) in enumerate(zip(a[2],b[2])):
    if x!=y: print(i,name(i,a[1]),"| A:",fmt(x),"| B:",fmt(y))
