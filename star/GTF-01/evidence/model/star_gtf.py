#!/usr/bin/env python3
"""Model of STAR 2.7.11b GTF.cpp + GTF_transcriptGeneSJ.cpp (text tables only), byte-level.
usage: star_gtf.py <cell-dir>   -> compares the model with observed/star/*.tab"""
import sys, os
M64 = (1 << 64) - 1
WS = b" \t\n\v\f\r"
CHR = [(b"chr1", 12000, 0), (b"chr2", 8000, 262144), (b"chrM", 5000, 524288)]
NGEN = 786432

class IS:
    """istringstream emulation"""
    def __init__(self, b): self.b = b; self.p = 0; self.fail = False
    def skipws(self):
        while self.p < len(self.b) and self.b[self.p:self.p+1] in [bytes([c]) for c in WS]: self.p += 1
    def word(self):
        if self.fail: return None
        self.skipws()
        if self.p >= len(self.b): self.fail = True; return b""   # string cleared, failbit
        s = self.p
        while self.p < len(self.b) and self.b[self.p] not in WS: self.p += 1
        return self.b[s:self.p]
    def u64(self):
        """returns value or None (untouched, stream already failed)"""
        if self.fail: return None
        self.skipws()
        if self.p >= len(self.b): self.fail = True; return None   # sentry fails: target untouched
        p = self.p; neg = False
        if p < len(self.b) and self.b[p:p+1] in (b"+", b"-"):
            neg = self.b[p:p+1] == b"-"; p += 1
        s = p
        while p < len(self.b) and 48 <= self.b[p] <= 57: p += 1
        if p == s:
            self.fail = True; return 0       # C++11: value 0 on failure
        v = int(self.b[s:p]); self.p = p
        if v > M64: self.fail = True; return M64
        return (-v) & M64 if neg else v
    def ch(self):
        if self.fail: return None
        self.skipws()
        if self.p >= len(self.b): self.fail = True; return None
        c = self.b[self.p:self.p+1]; self.p += 1; return c
    def rest(self):
        if self.fail: return b""
        r = self.b[self.p:]; self.p = len(self.b)
        return r

def star_parse(data, notes=None):
    lines = data.split(b"\n")           # getline loop: a trailing '\n' gives one extra empty line
    exons = []; trid = {}; trID = []; trStr = []; gid = {}; gID = []; gAttr = []
    n_exon_lines = 0
    pex1 = pex2 = 0; pstr = None      # uninitialised locals: in practice the previous line's values
    for ln, line in enumerate(lines):
        st = IS(line)
        chr1 = st.word(); ddd = st.word(); feat = st.word()
        if chr1[:1] == b"#" or feat != b"exon": continue
        n_exon_lines += 1
        ci = [i for i, c in enumerate(CHR) if c[0] == chr1]
        if not ci:
            if notes is not None: notes.append((ln, "unknown_chr"))
            continue
        ci = ci[-1]
        ex1 = st.u64(); ex2 = st.u64(); d = st.word(); str1 = st.ch(); d2 = st.word()
        ub = []
        if ex1 is None: ex1 = pex1; ub.append("ex1_uninit")
        if ex2 is None: ex2 = pex2; ub.append("ex2_uninit")
        if str1 is None: str1 = pstr; ub.append("strand_uninit")
        pex1, pex2, pstr = ex1, ex2, str1
        if ub and notes is not None: notes.append((ln, "UB:" + ",".join(ub)))
        if ex2 > CHR[ci][1]:
            if notes is not None: notes.append((ln, "end>chrLength"))
            continue
        a = st.rest()
        for c in b';=\t"': a = a.replace(bytes([c]), b" ")
        vals = []
        for names in ([b"transcript_id"], [b"gene_id"], [b"gene_name"], [b"gene_type", b"gene_biotype"]):
            v = b""
            for nm in names:
                p = a.find(b" " + nm + b" ")
                if p >= 0:
                    q = p + len(nm) + 1
                    while q < len(a) and a[q:q+1] == b" ": q += 1
                    if q < len(a):
                        e = a.find(b" ", q)
                        v = a[q:] if e < 0 else a[q:e]
            vals.append(v)
        if vals[0] == b"":
            vals[0] = b"tr_" + chr1 + b"_%d_%d_%d" % (ex1, ex2, len(exons))
            if notes is not None: notes.append((ln, "no_transcript_id"))
        if vals[1] == b"":
            vals[1] = b"MissingGeneID"
            if notes is not None: notes.append((ln, "no_gene_id"))
        if vals[2] == b"": vals[2] = vals[1]
        if vals[3] == b"": vals[3] = b"MissingGeneType"
        if vals[0] not in trid:
            trid[vals[0]] = len(trID); trID.append(vals[0])
            trStr.append(1 if str1 == b"+" else 2 if str1 == b"-" else 0)
        if vals[1] not in gid:
            gid[vals[1]] = len(gID); gID.append(vals[1]); gAttr.append((vals[2], vals[3]))
        cs = CHR[ci][2]
        exons.append([trid[vals[0]], (ex1 + cs - 1) & M64, (ex2 + cs - 1) & M64, gid[vals[1]]])
    return dict(exons=exons, trID=trID, trStr=trStr, gID=gID, gAttr=gAttr, n_exon_lines=n_exon_lines)

def chr_of(pos):
    b = pos >> 18
    if b >= 3: return None     # chrBin out of bounds -> undefined behaviour in STAR
    return b

def star_tables(m):
    ex = m["exons"]; out = {}
    if m["n_exon_lines"] == 0: return {"_exit": "no exon lines"}
    if not ex: return {"_exit": "no valid exon lines"}
    ex = sorted(ex, key=lambda r: (r[0], r[1]))          # funCompareUint2 (stable assumed)
    n = len(ex)
    exge = sorted([(r[1], r[2], m["trStr"][r[0]], r[3], r[0]) for r in ex])
    out["exonGeTrInfo.tab"] = b"%d\n" % n + b"".join(b"%d\t%d\t%d\t%d\t%d\n" % t for t in exge)
    out["geneInfo.tab"] = b"%d\n" % len(m["gID"]) + b"".join(g + b"\t" + a[0] + b"\t" + a[1] + b"\n" for g, a in zip(m["gID"], m["gAttr"]))
    extr = [None] * n; trex1 = 0
    for i in range(n + 1):
        if i == n or ex[i][0] != ex[trex1][0]:
            for j in range(trex1, i): extr[j][1] = ex[i-1][2]
            if i == n: break
            trex1 = i
        extr[i] = [ex[trex1][1], None, ex[i][0], ex[i][1], ex[i][2], ex[i][3]]
    extr.sort(key=lambda r: tuple(r[:5]))
    tr = [b"%d\n" % len(m["trID"])]; exo = [b"%d\n" % n]
    trid = extr[0][2]; trex = 0; trstart = extr[0][0]; trend = extr[0][1]; exlen = 0
    for i in range(n + 1):
        if i == n or extr[i][2] != trid:
            tr.append(m["trID"][trid] + b"\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n" % (extr[i-1][0], extr[i-1][1], trend, m["trStr"][trid], i - trex, trex, extr[i-1][5]))
            if i == n: break
            trid = extr[i][2]; trstart = extr[i][0]; trex = i; trend = max(trend, extr[i-1][1]); exlen = 0
        exo.append(b"%d\t%d\t%d\n" % ((extr[i][3] - trstart) & M64, (extr[i][4] - trstart) & M64, exlen))
        exlen = (exlen + extr[i][4] - extr[i][3] + 1) & M64
    out["transcriptInfo.tab"] = b"".join(tr); out["exonInfo.tab"] = b"".join(exo)
    sj = []; t0 = ex[0][0]
    for i in range(1, n):
        if t0 == ex[i][0]:
            if ex[i][1] <= (ex[i-1][2] + 1) & M64: pass
            else: sj.append(((ex[i-1][2] + 1) & M64, (ex[i][1] - 1) & M64, m["trStr"][t0], ex[i][3] + 1))
        else: t0 = ex[i][0]
    sj.sort(key=lambda r: (r[0], r[1]))
    loci = []
    for i, s in enumerate(sj):
        if i == 0 or s[:3] != sj[i-1][:3]: loci.append([s[0], s[1], s[2], {s[3]}])
        else: loci[-1][3].add(s[3])
    lines = []; ub = False
    for s in loci:
        c = chr_of(s[0])
        if c is None: ub = True; lines.append(b"<UB chrBin out of range for %d>\n" % s[0]); continue
        lines.append(CHR[c][0] + b"\t%d\t%d\t" % ((s[0] + 1 - CHR[c][2]) & M64, (s[1] + 1 - CHR[c][2]) & M64) + b".+-"[s[2]:s[2]+1] + b"\t" + b",".join(b"%d" % g for g in sorted(s[3])) + b"\n")
    out["sjdbList.fromGTF.out.tab"] = b"".join(lines)
    out["_sj"] = loci; out["_ub"] = ub
    return out

if __name__ == "__main__":
    tot = bad = 0
    for d in sys.argv[1:]:
        data = open(os.path.join(d, "raw.gtf"), "rb").read()
        notes = []
        m = star_parse(data, notes); t = star_tables(m)
        res = []
        for f in ("exonGeTrInfo.tab", "geneInfo.tab", "transcriptInfo.tab", "exonInfo.tab", "sjdbList.fromGTF.out.tab"):
            p = os.path.join(d, "observed/star", f)
            if "_exit" in t:
                res.append("%s:%s" % (f, "absent-ok" if not os.path.exists(p) else "MODEL-EXIT-BUT-FILE")); continue
            if not os.path.exists(p): res.append(f + ":absent-in-observed"); continue
            res.append("%s:%s" % (f.split(".")[0], "ok" if open(p, "rb").read() == t[f] else "DIFF"))
        tot += 1; b = any("DIFF" in r or "MODEL" in r for r in res); bad += b
        print(os.path.basename(d.rstrip("/")), "BAD" if b else "ok ", " ".join(res), "|", notes)
    print("cells", tot, "mismatching", bad)
