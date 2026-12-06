#!/usr/bin/env python3
"""Model chain for attribution: STAR's table builder fed with four views of every line.
M0 STAR | M1 STAR rules on rustar's TAB columns | M2 M1 + strict numbers | M3 M2 + rustar's attribute parser.
A step is 'observable' when the five text tables change."""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from star_gtf import CHR, M64, star_tables
from classify_gtf import star_line
from attrib_gtf import views, full

def build(vs):
    exons = []; trid = {}; trID = []; trStr = []; gid = {}; gID = []; gAttr = []; n = 0
    for v in vs:
        if v is None: continue
        n += 1
        if not v.get("kept", True): continue
        chr1 = v.get("chr", b"chr1"); cs = [c[2] for c in CHR if c[0] == chr1][-1]
        t = v["tid"] if v["tid"] is not None else b"tr_" + chr1 + b"_%d_%d_%d" % (v["ex1"], v["ex2"], len(exons))
        g = v["gid"] if v["gid"] is not None else b"MissingGeneID"
        if t not in trid: trid[t] = len(trID); trID.append(t); trStr.append(v["strand"])
        if g not in gid: gid[g] = len(gID); gID.append(g); gAttr.append((g, b"MissingGeneType"))
        exons.append([trid[t], (v["ex1"] + cs - 1) & M64, (v["ex2"] + cs - 1) & M64, gid[g]])
    return {k: v for k, v in star_tables(dict(exons=exons, trID=trID, trStr=trStr, gID=gID, gAttr=gAttr, n_exon_lines=n)).items()}

def chain(data):
    state = {}; V = [[], [], [], []]
    for line in data.split(b"\n"):
        S, H1, H2, H3, f = views(line)
        sv = star_line(line, state)
        chrn = f[0].encode("latin-1") if f else b""
        for h in (H1, H2, H3):
            if h is not None: h["chr"] = chrn
        # a line that is an exon line on an unknown chromosome counts as an exon line (dropped)
        V[0].append(sv); V[1].append(H1); V[2].append(H2); V[3].append(H3)
    T = [build(v) for v in V]
    def same(a, b):
        ka = {k: v for k, v in a.items() if not k.startswith("_") or k == "_exit"}
        kb = {k: v for k, v in b.items() if not k.startswith("_") or k == "_exit"}
        return ka == kb
    out = set()
    if not same(T[0], T[1]): out.add("COLS")
    if not same(T[1], T[2]): out.add("NUM")
    if not same(T[2], T[3]): out.add("ATTR")
    return out

if __name__ == "__main__":
    for d in sys.argv[1:]:
        data = open(os.path.join(d, "raw.gtf"), "rb").read()
        print(os.path.basename(d.rstrip("/")), " ".join(sorted(chain(data))), "|", " ".join(sorted(full(data))))
