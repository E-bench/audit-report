# Probes for differences between MACS3 before PR 756 (ee5def7) and after it
# (170556d), run on each build as
#     <macs3 launcher> --dfz-script probes.py
# Each probe prints exactly one line "Pnn name: result" (or "raises Type: msg").
# Line references are to the 170556d sources (MACS3/...).
import gc
import hashlib
import io
import math
import os
import random
import struct
import sys
import tempfile
import zlib

import numpy as np

TMP = tempfile.mkdtemp()
# the callers' pileup files (mkstemp) go here too
tempfile.tempdir = TMP
_NFILE = [0]


def tmpfile(data: bytes, suffix=".txt") -> str:
    _NFILE[0] += 1
    path = os.path.join(TMP, "f%03d%s" % (_NFILE[0], suffix))
    with open(path, "wb") as f:
        f.write(data)
    return path


def canon(x):
    """Plain Python values only: no reprs with addresses."""
    if isinstance(x, np.ndarray):
        if x.dtype.names:
            return [tuple(canon(v) for v in r) for r in x.tolist()]
        return x.tolist()
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, (list, tuple)):
        return type(x)(canon(v) for v in x)
    if isinstance(x, dict):
        return sorted((canon(k), canon(v)) for k, v in x.items())
    if isinstance(x, (set, frozenset)):
        return sorted(canon(v) for v in x)
    return x


def digest(x) -> str:
    return hashlib.md5(repr(canon(x)).encode()).hexdigest()[:16]


def run(pid, name, fn):
    try:
        r = fn()
    except BaseException as e:  # noqa: BLE001
        r = "raises %s: %s" % (type(e).__name__, str(e)[:300])
    s = r if isinstance(r, str) else repr(canon(r))
    s = s.replace("\n", "\\n")
    if len(s) > 1500:
        s = s[:600] + " ... md5=" + hashlib.md5(s.encode()).hexdigest()[:16]
    print(("P%02d %s: %s" % (pid, name, s)).encode("ascii", "backslashreplace").decode(), flush=True)
    gc.collect()


def exc(f):
    """Run f; return its result or the exception as text."""
    try:
        return f()
    except BaseException as e:  # noqa: BLE001
        return "raises %s: %s" % (type(e).__name__, str(e)[:200])


# ---------------------------------------------------------------- BAM writer
def bgzf(data: bytes) -> bytes:
    out = []
    for i in range(0, max(len(data), 1), 60000):
        chunk = data[i:i + 60000]
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        cdata = c.compress(chunk) + c.flush()
        bsize = len(cdata) + 25
        out.append(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff" +
                   struct.pack("<H", 6) + b"BC" + struct.pack("<HH", 2, bsize) +
                   cdata + struct.pack("<II", zlib.crc32(chunk) & 0xffffffff, len(chunk)))
        if not data:
            break
    # EOF block
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = c.compress(b"") + c.flush()
    out.append(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff" + struct.pack("<H", 6) +
               b"BC" + struct.pack("<HH", 2, len(cdata) + 25) + cdata + struct.pack("<II", 0, 0))
    return b"".join(out)


def bam_header(refs):
    text = b"@HD\tVN:1.6\n"
    h = b"BAM\x01" + struct.pack("<i", len(text)) + text + struct.pack("<i", len(refs))
    for name, ln in refs:
        h += struct.pack("<i", len(name) + 1) + name + b"\x00" + struct.pack("<i", ln)
    return h


def bam_rec(refid, pos, flag, cigar=((50, 0),), name=b"r", nref=-1, npos=-1, tlen=0):
    l_seq = sum(l for l, op in cigar if op in (0, 1, 4, 7, 8))
    rn = name + b"\x00"
    cig = b"".join(struct.pack("<I", (l << 4) | op) for l, op in cigar)
    core = struct.pack("<iiBBHHHiiii", refid, pos, len(rn), 60, 4680, len(cigar), flag,
                       l_seq, nref, npos, tlen)
    rec = core + rn + cig + b"\x00" * ((l_seq + 1) // 2) + b"\xff" * l_seq
    return struct.pack("<i", len(rec)) + rec


def bam_file(refs, recs, trailer=b""):
    return tmpfile(bgzf(bam_header(refs) + b"".join(recs)) + trailer, ".bam")


def fw_state(t):
    out = []
    for c in sorted(t.get_chr_names()):
        p, m = t.get_locations_by_chr(c)
        out.append((c, canon(p), canon(m)))
    return out


def pe_state(t):
    return [(c, canon(t.locations[c])) for c in sorted(t.get_chr_names())]


def pe2_state(t):
    return [(c, canon(t.locations[c]), canon(t.barcodes[c])) for c in sorted(t.get_chr_names())]


from MACS3.Signal.FixWidthTrack import FWTrack  # noqa: E402
from MACS3.Signal.PairedEndTrack import PETrackI, PETrackII  # noqa: E402
from MACS3.IO.Parser import BAMParser, BAMPEParser, FragParser  # noqa: E402
from MACS3.IO.PeakIO import PeakIO  # noqa: E402
from MACS3.Signal import Pileup, PileupV2  # noqa: E402
from MACS3.Signal.Prob import poisson_cdf  # noqa: E402


# =========================================================== FWTrack
# FixWidthTrack.py:499-509 (_filter_dup_strand): a finalized strand array held
# only by locations[k] (refcount 2) is now filtered IN PLACE and kept, where
# pre built a new array and resized the old one to 0. Holding the per-chrom
# LIST (not the array) leaves the refcount at 2, so the old list now sees the
# filtered array instead of an emptied one. (Same root as known item 4, other
# trigger: a list alias instead of a weakref.)
def p01():
    t = FWTrack(fw=50, buffer_size=10)
    for pos in [5, 5, 5, 9, 9, 12]:
        t.add_loc(b"chr1", pos, 0)
    for pos in [30, 30, 31]:
        t.add_loc(b"chr1", pos, 1)
    t.finalize()
    old = t.get_locations_by_chr(b"chr1")
    total = t.filter_dup(1)
    return [total, canon(old[0]), canon(old[1]), fw_state(t)]


# FixWidthTrack.py:499 (in-place condition size <= pointer+1): an unfinalized
# track whose buffer is exactly pointer+1 long (buffer_size 2, odd count)
# includes the sorted phantom zero; pre copied, pr filters in place.
def p02():
    t = FWTrack(fw=10, buffer_size=2)
    for pos in [7, 3, 7, 3, 7]:
        t.add_loc(b"c", pos, 0)
    for pos in [4, 4, 4, 4]:
        t.add_loc(b"c", pos, 1)
    total = t.filter_dup(1)
    return [total, t.total, t.length, fw_state(t)]


# FixWidthTrack.py:452/499: filter_dup twice and with maxnum 0 (first of a run
# always kept); second pass runs the in-place path on arrays the first pass
# produced (new arrays in pre, the same arrays in pr).
def p03():
    t = FWTrack(fw=20, buffer_size=4)
    for pos in [1, 1, 1, 2, 2, 3, 3, 3, 3, 1000000000]:
        t.add_loc(b"c", pos, 0)
        t.add_loc(b"c", pos + 1, 1)
    t.finalize()
    a = t.filter_dup(2)
    b = t.filter_dup(0)
    return [a, b, t.total, t.length, fw_state(t)]


# FixWidthTrack.py:328-352 / Threads.py: chromosomes with >= 65536 positions
# are finalized and filtered on threads (map_chromosomes, largest first).
def p04():
    rng = random.Random(4)
    t = FWTrack(fw=100, buffer_size=50000)
    for c, n in ((b"chrA", 70000), (b"chrB", 67000), (b"chrS", 50)):
        for _ in range(n):
            t.add_loc(c, rng.randrange(0, 200000), rng.randrange(2))
    t.finalize()
    s1 = [t.total, digest(fw_state(t))]
    tot = t.filter_dup(1)
    return s1 + [tot, t.total, t.length, digest(fw_state(t))]


# Parser.py _bam_load_fwtrack -> FixWidthTrack.add_loc_arrays (pr :263-318):
# appending BAM reads to a FINALIZED FWTrack. pre's add_loc indexes past the
# shrunken array (IndexError); pr slices it (empty slice -> ValueError on
# broadcast).
def p05():
    t = FWTrack(fw=50, buffer_size=100000)
    t.add_loc(b"chr1", 100, 0)
    t.add_loc(b"chr1", 200, 0)
    t.finalize()
    f = bam_file([(b"chr1", 100000)], [bam_rec(0, 300, 0, name=b"a")])
    r = exc(lambda: BAMParser(f).append_fwtrack(t))
    return [r if isinstance(r, str) else "ok", fw_state(t)]


# Same, but the append crosses buf_size: pr's add_loc_arrays grows the
# array (resize) and succeeds, pre's add_loc writes at index 2 of a 2-long
# array first (IndexError).
def p06():
    t = FWTrack(fw=50, buffer_size=3)
    t.add_loc(b"chr1", 100, 0)
    t.add_loc(b"chr1", 200, 0)
    t.finalize()
    f = bam_file([(b"chr1", 100000)], [bam_rec(0, 300, 0, name=b"a"),
                                       bam_rec(0, 400, 0, name=b"b")])
    r = exc(lambda: BAMParser(f).append_fwtrack(t))
    return [r if isinstance(r, str) else "ok", fw_state(t)]


# Parser.py _bam_load_fwtrack (C walk replacing bam_fw_binary_parse): flag
# filter, minus-strand CIGAR walk over all op codes, refID -1, mixed refs;
# unfinalized order of positions must equal add_loc order.
def p07():
    refs = [(b"chr1", 10000), (b"chr2", 20000), (b"chrM", 16569)]
    cig = ((3, 4), (10, 0), (2, 1), (5, 2), (7, 3), (1, 5), (4, 7), (6, 8), (2, 6), (9, 0))
    recs = [bam_rec(0, 10, 0), bam_rec(0, 20, 16, cig), bam_rec(1, 5, 16),
            bam_rec(0, 30, 4), bam_rec(0, 40, 256), bam_rec(0, 50, 2048),
            bam_rec(0, 60, 512), bam_rec(-1, 70, 0), bam_rec(2, 80, 1 | 2 | 64),
            bam_rec(2, 90, 1 | 2 | 128), bam_rec(2, 100, 1), bam_rec(2, 110, 1 | 2 | 8),
            bam_rec(1, 0, 16, ((0, 0),)), bam_rec(0, 15, 0), bam_rec(1, 1, 0),
            bam_rec(0, 99999, 16, ((100, 0),))]
    f = bam_file(refs, recs)
    t = BAMParser(f).build_fwtrack()
    return [fw_state(t), canon(t.get_rlengths())]


# Parser.py _bam_load_fwtrack groups each block's reads by REFERENCE INDEX
# before add_loc_arrays; two header entries with the same name (an invalid
# header) are two groups, so the unfinalized order of that chromosome's
# positions changes (pre: file order).
def p08():
    refs = [(b"chrX", 1000), (b"chrX", 1000)]
    recs = [bam_rec(0, 1, 0), bam_rec(1, 2, 0), bam_rec(0, 3, 0), bam_rec(1, 4, 0)]
    t = BAMParser(bam_file(refs, recs)).build_fwtrack()
    return fw_state(t)


# Parser.py _bam_load_fwtrack raises on a refID >= n_ref while walking a block,
# before any of that block's reads are appended; pre had already add_loc'ed
# the earlier records of the file into the track given to append_fwtrack.
def p09():
    t = FWTrack(fw=50, buffer_size=10)
    t.add_loc(b"chr1", 1, 0)
    recs = [bam_rec(0, 10, 0), bam_rec(0, 20, 0), bam_rec(5, 30, 0)]
    r = exc(lambda: BAMParser(bam_file([(b"chr1", 1000)], recs)).append_fwtrack(t))
    return [r if isinstance(r, str) else "ok", fw_state(t)]


# Parser.py _BAMStream.refill (zlib with gzip framing) replaces gzip.GzipFile:
# one stray byte after the BGZF EOF block. GzipFile: BadGzipFile('Not a gzipped
# file'); zlib: needs more input then EOF -> EOFError?
def p10():
    f = bam_file([(b"chr1", 1000)], [bam_rec(0, 10, 0)], trailer=b"\n")
    r = exc(lambda: BAMParser(f).build_fwtrack())
    return r if isinstance(r, str) else fw_state(r)


# Same with 8 zero bytes then garbage (zero padding skipped by both, then a
# non-gzip member).
def p11():
    f = bam_file([(b"chr1", 1000)], [bam_rec(0, 10, 0)], trailer=b"\x00" * 8 + b"JUNKJUNK")
    r = exc(lambda: BAMParser(f).build_fwtrack())
    return r if isinstance(r, str) else fw_state(r)


# =========================================================== PETrackI / BAMPE
# Parser.py _bam_load_petrack: start = min(pos, mate pos), abs(tlen) via
# unsigned negate, single-end reads in a PE file (mate pos -1).
def p12():
    refs = [(b"chr1", 100000), (b"chr2", 100000)]
    recs = [bam_rec(0, 100, 99, nref=0, npos=250, tlen=200),
            bam_rec(0, 250, 147, nref=0, npos=100, tlen=-200),
            bam_rec(0, 500, 99, nref=0, npos=400, tlen=-180),
            bam_rec(1, 7, 0, nref=-1, npos=-1, tlen=0),
            bam_rec(1, 70, 1 | 2 | 32 | 64, nref=1, npos=60, tlen=-1),
            bam_rec(0, 900, 99, nref=0, npos=900, tlen=0)]
    p = BAMPEParser(bam_file(refs, recs))
    t = p.build_petrack()
    return [pe_state(t), t.length, p.n, repr(p.d)]


# PairedEndTrack.py add_loc_arrays (pr :753-800) via BAMPEParser.append_petrack
# on a FINALIZED PETrackI: pre add_loc -> IndexError, pr field slice
# assignment -> ValueError.
def p13():
    t = PETrackI(buffer_size=100000)
    t.add_loc(b"chr1", 10, 50)
    t.add_loc(b"chr1", 20, 60)
    t.finalize()
    f = bam_file([(b"chr1", 100000)], [bam_rec(0, 100, 99, nref=0, npos=200, tlen=150)])
    r = exc(lambda: BAMPEParser(f).append_petrack(t))
    return [r if isinstance(r, str) else "ok", pe_state(t), t.length]


# Same crossing buf_size (buffer_size 3): pr resizes and succeeds.
def p14():
    t = PETrackI(buffer_size=3)
    t.add_loc(b"chr1", 10, 50)
    t.add_loc(b"chr1", 20, 60)
    t.finalize()
    f = bam_file([(b"chr1", 100000)], [bam_rec(0, 100, 99, nref=0, npos=200, tlen=150),
                                       bam_rec(0, 300, 99, nref=0, npos=400, tlen=150)])
    r = exc(lambda: BAMPEParser(f).append_petrack(t))
    return [r if isinstance(r, str) else "ok", pe_state(t), t.length]


# PairedEndTrack.py sort_lr_array (:153-200, key = (l^2^31)<<32 | r^2^31):
# negative ends near -2^30, equal l with different r.
def p15():
    t = PETrackI(buffer_size=4)
    pts = [(5, 9), (-1, 3), (5, 2), (-1073741823, -5), (1073741823, -1073741823),
           (0, 0), (5, 9), (-1, -2), (1073741822, 1073741823), (-1, 3)]
    for a, b in pts:
        t.add_loc(b"c", a, b)
    t.finalize()
    return [pe_state(t), t.total, t.length, repr(t.average_template_length)]


# PairedEndTrack.py filter_dup_lr / _filter_dup_chrom (:1195-1270): in-place
# filter, length reduced by the summed uint64 lengths (fragments with
# end < start make length wrap), average_template_length.
def p16():
    t = PETrackI(buffer_size=3)
    for a, b in [(10, 5), (10, 5), (10, 5), (1, 100), (1, 100), (7, 8), (7, 8), (7, 9)]:
        t.add_loc(b"c", a, b)
    t.add_loc(b"d", 3, 4)
    t.finalize()
    l0 = t.length
    t.filter_dup(1)
    l1 = t.length
    t.filter_dup(0)
    return [l0, l1, t.length, t.total, repr(t.average_template_length), pe_state(t)]


# PairedEndTrack.py finalize/filter_dup with >= 65536 fragments per chromosome:
# sorts and filters on threads (map_chromosomes); lengths summed per chrom.
def p17():
    rng = random.Random(17)
    t = PETrackI(buffer_size=100000)
    for c, n in ((b"chrA", 70000), (b"chrB", 66000), (b"chrS", 30)):
        for _ in range(n):
            a = rng.randrange(0, 50000)
            t.add_loc(c, a, a + rng.randrange(1, 40))
    t.finalize()
    s = [t.total, t.length, digest(pe_state(t))]
    t.filter_dup(1)
    return s + [t.total, t.length, repr(t.average_template_length), digest(pe_state(t))]


# =========================================================== PETrackII
# PairedEndTrack.py argsort_lrc (:505-560, a translation of numpy's generic
# introsort): equal (l, r, c) records with distinct barcodes; their order
# after finalize must be numpy's argsort order, ties included. Small n
# (insertion sort only).
def p18():
    t = PETrackII(buffer_size=8)
    for i in range(15):
        t.add_loc(b"c", 100, 200, b"B%02d" % i, 1)
    t.add_loc(b"c", 50, 60, b"X", 1)
    t.add_loc(b"c", 100, 200, b"Y", 2)
    t.finalize()
    return [pe2_state(t), t.total]


# Same with 5000 records over 4 keys (quicksort partitions on runs of ties).
def p19():
    rng = random.Random(19)
    t = PETrackII(buffer_size=1000)
    keys = [(100, 200, 1), (100, 200, 2), (100, 201, 1), (99, 300, 1)]
    for i in range(5000):
        l, r, c = keys[rng.randrange(4)]
        t.add_loc(b"c", l, r, b"%05d" % rng.randrange(3000), c)
    t.finalize()
    return [t.total, digest(pe2_state(t)), canon(t.barcodes[b"c"][:20])]


# PairedEndTrack.py sort() now argsort_lrc too; on an unfinalized track the
# array still holds the zeroed buffer tail (count 0 records), sorted with it.
def p20():
    t = PETrackII(buffer_size=7)
    for i, (l, r, c) in enumerate([(5, 9, 1), (0, 0, 0), (5, 9, 1), (0, 0, 0), (3, 4, 2)]):
        t.add_loc(b"c", l, r, b"b%d" % i, c)
    t.sort()
    return pe2_state(t)


# PileupV2.py pileup_LRC_as_list_equal (:725-760) via
# PETrackII.pileup_a_chromosome: all counts equal; n * w exactly 2^24 (float32
# exact limit, F32_EXACT) with every fragment overlapping.
def p21():
    t = PETrackII(buffer_size=4096)
    for i in range(4096):
        t.add_loc(b"c", i, 100000 + i, b"bc", 4096)
    t.finalize()
    r = t.pileup_a_chromosome(b"c", 0.3, 0.5)
    return [len(r[0]), canon(r[0][:3]), canon(r[1][:3]), canon(r[1][4090:4100]), digest(r)]


# Same one past the limit (n * w = 2^24 + 4097): pr falls back to the float32
# weighted sweep; values above 2^24 are no longer exact.
def p22():
    t = PETrackII(buffer_size=4097)
    for i in range(4097):
        t.add_loc(b"c", i, 100000 + i, b"bc", 4097)
    t.finalize()
    r = t.pileup_a_chromosome(b"c", 1.0, 0.0)
    return [len(r[0]), canon(r[1][4090:4100]), digest(r)]


# PileupV2.py pileup_LRC_as_list_equal returns None for a 1-record array with
# left_sorted so that pileup_from_LRC_as_list raises its own resize error.
def p23():
    t = PETrackII(buffer_size=1)
    t.add_loc(b"c", 10, 20, b"a", 3)
    t.finalize()
    r = exc(lambda: t.pileup_a_chromosome(b"c", 1.0, 0.0))
    return r if isinstance(r, str) else canon(r)


# PairedEndTrack.py pileup_a_chromosome_c -> pileup_LRC_centers_as_list_equal
# (PileupV2.py :763-800): equal counts, odd and negative d, d = 0.
def p24():
    t = PETrackII(buffer_size=5)
    for l, r in [(100, 300), (150, 160), (155, 400), (1000, 1001), (0, 5)]:
        t.add_loc(b"c", l, r, b"x", 2)
    t.finalize()
    out = []
    for ds in ([7], [-5], [0], [7, 101, -5], [1, 1]):
        out.append(digest(t.pileup_a_chromosome_c(b"c", ds, [1.0] * len(ds), 0.25)))
    out.append(canon(t.pileup_a_chromosome_c(b"c", [7, -5], [1.0, 2.0], 0.0)))
    return out


# PairedEndTrack.py add_loc_arrays -> reserve (:1950-1990): growth now
# REPLACES locations[c]/barcodes[c] with new arrays (pre: resize in place).
# A reference taken before FragParser.append_petrack goes stale in pr.
def p25():
    t = PETrackII(buffer_size=4)
    t.add_loc(b"chr1", 1, 10, b"A", 1)
    t.add_loc(b"chr1", 2, 10, b"B", 1)
    L = t.locations[b"chr1"]
    B = t.barcodes[b"chr1"]
    lines = b"".join(b"chr1\t%d\t%d\tC%d\t1\n" % (10 + i, 50 + i, i) for i in range(5))
    FragParser(tmpfile(lines)).append_petrack(t)
    return [L is t.locations[b"chr1"], B is t.barcodes[b"chr1"], len(L), len(B),
            canon(L), pe2_state(t), canon(t.buf_size)]


# FragParser.append_petrack -> add_loc_arrays on a FINALIZED PETrackII:
# pre add_loc IndexError; pr _lrc_append declines, numpy slice assignment
# -> ValueError. barcode_dict is updated before the flush in pr.
def p26():
    t = PETrackII(buffer_size=100)
    t.add_loc(b"chr1", 1, 10, b"A", 1)
    t.add_loc(b"chr1", 2, 10, b"B", 1)
    t.finalize()
    f = tmpfile(b"chr1\t5\t50\tZ\t1\n")
    r = exc(lambda: FragParser(f).append_petrack(t))
    return [r if isinstance(r, str) else "ok", pe2_state(t), canon(t.barcode_dict)]


# Same crossing buf_size (buffer_size 3): pr reserve() copies and succeeds.
def p27():
    t = PETrackII(buffer_size=3)
    t.add_loc(b"chr1", 1, 10, b"A", 1)
    t.add_loc(b"chr1", 2, 10, b"B", 1)
    t.finalize()
    f = tmpfile(b"chr1\t5\t50\tZ\t1\nchr1\t6\t50\tA\t2\n")
    r = exc(lambda: FragParser(f).append_petrack(t))
    return [r if isinstance(r, str) else "ok", pe2_state(t), canon(t.buf_size)]


# PairedEndTrack.py set_rlengths -> trim_to_buf_size (:1980-1995) is new: a
# public locations array longer than buf_size is now cut back.
def p28():
    t = PETrackII(buffer_size=10)
    t.add_loc(b"c", 1, 5, b"a", 1)
    t.add_loc(b"c", 2, 6, b"b", 1)
    t.buf_size[b"c"] = 4
    t.set_rlengths({b"c": 1000})
    return [len(t.locations[b"c"]), len(t.barcodes[b"c"]), canon(t.get_rlengths())]


# =========================================================== FragParser
# Parser.py load_petrack fast path vs general walk vs add_line: leading zeros
# past 9 digits, '+' and spaces before numbers, CRLF, counts > 65535 and with
# 10+ digits (atoi wrap), count with trailing junk, extra columns, barcodes of
# 7/8/16/24/25 bytes, a 300-byte chromosome, 7- and 8-byte chromosome names
# alternating (the csame word compare), negative left (skipped), empty chrom
# (skipped), NUL inside a field.
def p29():
    long_chr = b"c" * 300
    lines = [
        b"chrA\t10\t20\tAAAAAAA\t1",
        b"chrA\t0000000000011\t00000000021\tAAAAAAAA\t2",
        b"chrA\t+12\t 22\tAAAAAAAAAAAAAAAA\t3",
        b"chrAB12\t13\t23\tAAAAAAAAAAAAAAAAAAAAAAAA\t4\r",
        b"chrAB123\t14\t24\tAAAAAAAAAAAAAAAAAAAAAAAAA\t65537",
        b"chrAB12\t15\t25\tAAAAAAA\t4294967301",
        b"chrAB123\t16\t26\tAAAAAAAA\t3x",
        b"chrA\t17\t27\tB\t5\textra\tcols",
        b"chrA\t-1\t27\tNEG\t5",
        b"\t18\t28\tEMPTY\t5",
        long_chr + b"\t19\t29\tL\t6",
        b"chrA\t20\t30\tN\x00UL\t7",
        b"chrA\t21\t31\tSP ACE\t 8 ",
        b"chrA\t22\t32\tT\t9\t",
        b"chrA\t1073741822\t1073741823\tBIG\t1",
    ]
    f = tmpfile(b"\n".join(lines) + b"\n")
    p = FragParser(f)
    t = p.build_petrack()
    return [pe2_state(t), canon(t.barcode_dict), p.n, repr(p.d)]


# max_count variants: > 65535, 1, bool True (slow path), float (slow path,
# error at min()->ushort), negative.
def p30():
    body = b"chrA\t1\t10\tX\t70000\nchrA\t2\t10\tX\t3\nchrA\t3\t10\tY\t65535\n"
    out = []
    for mc in (70000, 65536, 1, True, 2.5, -1, None):
        def f(mc=mc):
            t = FragParser(tmpfile(body)).build_petrack(max_count=mc)
            return canon(t.locations[b"chrA"]["c"])
        out.append(exc(f))
    return out


# A bad line (right <= left) in the middle of a file appended to an existing
# track: lines before it must already be in the track (pr flushes the batch
# before add_line).
def p31():
    t = PETrackII(buffer_size=10)
    t.add_loc(b"chrA", 1, 2, b"pre", 1)
    body = b"chrA\t5\t9\tA\t1\nchrB\t6\t9\tB\t1\nchrA\t9\t9\tC\t1\nchrA\t10\t20\tD\t1\n"
    r = exc(lambda: FragParser(tmpfile(body)).append_petrack(t))
    return [r if isinstance(r, str) else "ok", canon(t.size), canon(t.barcode_dict)]


# Comment lines inside the data, blank line inside the data, header lines.
def p32():
    out = []
    for body in (b"# h\ntrack x\nchrA\t1\t5\tA\t1\n#inside\nchrA\t2\t6\tB\t1\n",
                 b"chrA\t1\t5\tA\t1\n\nchrA\t2\t6\tB\t1\n",
                 b"#c\t1\t5\tA\t1\nchrA\t2\t6\tB\t1\n",
                 b"browser\nchrA\t1\t5\tA\t1\n#x\t1\t2\t3\t4\n"):
        out.append(exc(lambda body=body: pe2_state(FragParser(tmpfile(body)).build_petrack())))
    return out


# Many chromosomes (> 64: _FragBatch.size_chroms growth) and barcodes,
# interleaved, more than one batch flush is not needed; unfinalized order.
def p33():
    rng = random.Random(33)
    lines = []
    for i in range(6000):
        c = b"chr%d" % rng.randrange(150)
        a = rng.randrange(0, 1000000)
        lines.append(b"%s\t%d\t%d\tBC%d\t%d" % (c, a, a + rng.randrange(1, 500),
                                                rng.randrange(400), rng.randrange(1, 4)))
    f = tmpfile(b"\n".join(lines) + b"\n")
    p = FragParser(f)
    t = p.build_petrack()
    return [p.n, repr(p.d), len(t.get_chr_names()), digest(pe2_state(t)),
            digest(t.barcode_dict)]


# Gzipped (non-BGZF) fragment file: serial _BAMStream, window mode, header
# lines skipped through GzipFile.tell().
def p34():
    import gzip
    body = b"#h\n" + b"".join(b"chrA\t%d\t%d\tB%d\t1\n" % (i, i + 9, i % 7) for i in range(300))
    f = tmpfile(gzip.compress(body), ".gz")
    t = FragParser(f).build_petrack()
    return digest(pe2_state(t))


# =========================================================== naive_call_peaks
# Pileup.py :1283-1290 (__naive_call_peaks_i4f4 fast path for C-contiguous
# int32/float32): boundaries max_gap/min_length/max_v, summit ties, NaN/inf,
# -0.0, min_v equal to a float32 value; compared with PileupV2 (unchanged) and
# the int64/float64 slow path.
def ncp_cases():
    ps = [100, 200, 300, 351, 400, 600, 650, 700, 1000, 1001]
    vs = [0.0, 5.0, 5.0, 0.0, 5.0, 0.0, 7.0, 7.0, 0.0, 3.0]
    return ps, vs


def p35():
    ps, vs = ncp_cases()
    out = []
    for mg in (50, 51, 100):
        for ml in (199, 200, 201, 300):
            a = Pileup.naive_call_peaks([np.array(ps, "i4"), np.array(vs, "f4")], 1.0,
                                        max_v=1e30, max_gap=mg, min_length=ml)
            out.append(canon(a))
    return out


def p36():
    ps, vs = ncp_cases()
    out = []
    for mod in (Pileup, PileupV2):
        for dt in (("i4", "f4"), ("i8", "f8"), ("i4", "f8")):
            out.append(canon(mod.naive_call_peaks([np.array(ps, dt[0]), np.array(vs, dt[1])],
                                                  1.0, 7.0, 400, 10)))
    return out


def p37():
    ps = np.array([10, 20, 30, 40, 50, 60, 70, 80], "i4")
    out = []
    for vs in ([1, 2, 2, 2, 2, 1, 0, 0], [np.nan, 2, np.inf, 2, -0.0, 1, 0, 0],
               [0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1], [2, 2, 2, 2, 2, 2, 2, 2]):
        v = np.array(vs, "f4")
        for mod in (Pileup, PileupV2):
            out.append(canon(mod.naive_call_peaks([ps, v], 0.1, 1e30, 5, 0)))
    return out


def p38():
    out = []
    for n in (0, 1):
        ps = np.arange(n, dtype="i4") + 5
        vs = np.ones(n, "f4") * 3
        for mod in (Pileup, PileupV2):
            out.append(exc(lambda mod=mod: canon(mod.naive_call_peaks([ps, vs], 1.0, 1e30, 50, 0))))
    # strided (non-contiguous) arrays take the slow path
    ps = np.arange(20, dtype="i4")[::2] * 10
    vs = np.array([0, 2, 2, 0, 3, 3, 3, 0, 1, 1] * 2, "f4")[::2]
    out.append(canon(Pileup.naive_call_peaks([ps, vs], 0.5, 1e30, 15, 0)))
    out.append(canon(Pileup.naive_call_peaks([ps.copy(), vs.copy()], 0.5, 1e30, 15, 0)))
    return out


# Pileup.py :417-433 / PileupV2.py :1037-1053: end_poss = sorted starts + w
# instead of a second sort; w <= 0 (end before start), empty and 1-tag arrays,
# shifts near int32 wrap.
def p39():
    pt = np.array([5, 100, 100, 2000], "i4")
    mt = np.array([50, 60, 1500], "i4")
    out = []
    for fs, ts in ((10, 20), (-20, 20), (30, -50), (0, 0), (2147483000, -2147483000)):
        a = exc(lambda: canon(Pileup.se_all_in_one_pileup(pt, mt, fs, ts, 1800, 1.5, 0.25)))
        b = exc(lambda: canon(PileupV2.pileup_from_PN_shifted(pt, mt, fs, ts, 1800, 1.5, 0.25)))
        out.append([fs, ts, a, b])
    e = np.array([], "i4")
    out.append(exc(lambda: canon(Pileup.se_all_in_one_pileup(e, e, 5, 5, 100, 1.0, 0.0))))
    out.append(exc(lambda: canon(Pileup.se_all_in_one_pileup(np.array([7], "i4"), e, 5, 5, 100, 1.0, 0.0))))
    return out


# =========================================================== PeakIO writers
# PeakIO.py m3_g6_f32 / m3_r2g6_f32 (cpeakfmt.pxd) and m3_put_letters:
# %.6g ties at the 7th significant digit (half-even), round(x, 2) ties,
# values at the C formatter's refusal limits, -0.0, 27 and 703 sub-peaks.
G6_VALUES = [100000.5, 100001.5, 131072.5, 131073.5, 12345.25, 12345.75, 999999.5,
             9999995.0, 0.125, 0.375, 2.675, 1.005, 9999.995, 9999.994, 9999.996,
             1e-7, 1.1920929e-7, 9.999999e-5, 1e-4, 1e18, 1e19, 3.4e38, -0.0, -1.5,
             0.0001220703125, 5e-5, 65504.5, 4294967296.0, 1.5e-45]


def peaks_with(values):
    pk = PeakIO()
    for i, v in enumerate(values):
        pk.add(b"chr1", 10 * i, 10 * i + 5, summit=10 * i + 2, peak_score=v, pileup=abs(v),
               pscore=v, fold_change=v, qscore=v)
    return pk


def p40():
    s = io.StringIO()
    peaks_with(G6_VALUES).write_to_narrowPeak(s, b"p_", b"N", "score", False)
    return s.getvalue().split("\n")


def p41():
    s = io.StringIO()
    peaks_with(G6_VALUES).write_to_xls(s, b"p_", b"N")
    return s.getvalue().split("\n")[1:]


def p42():
    s = io.StringIO()
    peaks_with(G6_VALUES).write_to_summit_bed(s, b"p_", b"N", b"%s", "pileup", False)
    return s.getvalue().split("\n")


def p43():
    pk = PeakIO()
    for i in range(703):
        pk.add(b"chr2", i, 5000, summit=i, peak_score=i * 0.5, pileup=1.0, pscore=2.0,
               fold_change=3.0, qscore=4.0)
    pk.add(b"chr2", 6000, 6001, summit=6000)
    out = []
    for w in ("narrowPeak", "xls", "summit"):
        s = io.StringIO()
        if w == "narrowPeak":
            pk.write_to_narrowPeak(s, b"%s_peak_", b"X", "qscore", True)
        elif w == "xls":
            pk.write_to_xls(s, b"%s_peak_", b"X")
        else:
            pk.write_to_summit_bed(s, b"%s_peak_", b"X", b"%s", "fc", True)
        lines = s.getvalue().split("\n")
        out.append([len(lines), lines[27][:60], lines[-3][:60], hashlib.md5(s.getvalue().encode()).hexdigest()[:16]])
    return out


# score_column values that are not float fields go through the Python
# formatting (_float_field -1): int fields, bytes fields, unknown names;
# NaN/inf in int(10*score).
def p44():
    out = []
    for col in ("start", "summit", "length", "chrom", "name", "nope", "score"):
        for vals in ([1.5], [float("nan")], [float("inf")]):
            def f(col=col, vals=vals):
                s = io.StringIO()
                peaks_with(vals).write_to_narrowPeak(s, b"p_", b"N", col, False)
                t = io.StringIO()
                peaks_with(vals).write_to_summit_bed(t, b"p_", b"N", b"%s", col, False)
                return [s.getvalue(), t.getvalue()]
            out.append(exc(f))
    return out


# Non-ASCII chromosome/prefix bytes and an invalid UTF-8 prefix after a
# first chromosome (pre decoded the prefix per peak, pr once per writer).
def p45():
    out = []
    pk = PeakIO()
    pk.add("chré".encode(), 1, 9, summit=4, peak_score=1.0)
    pk.add(b"chrZ", 1, 9, summit=4, peak_score=1.0)
    for prefix in ("ü_".encode(), b"\xff_"):
        for w in ("np", "xls", "sb"):
            def f(prefix=prefix, w=w):
                s = io.StringIO()
                if w == "np":
                    pk.write_to_narrowPeak(s, prefix, b"N", "score", False)
                elif w == "xls":
                    pk.write_to_xls(s, prefix, b"N")
                else:
                    pk.write_to_summit_bed(s, prefix, b"N", b"%s", "score", False)
                return s.getvalue()
            out.append(exc(f))
    return out


# =========================================================== Prob
# Prob.py round5 (:459-502) replaces round(x, 5): exact half-way cases
# x = odd/64 (x * 1e5 = n + 0.5 exactly), reached through the lower tail at
# k = 0, whose value is round5(-lam / M_LN10) when -lam / M_LN10 == x.
LN10 = 2.30258509299404568402


def lam_for(x):
    lam = x * LN10
    for _ in range(200):
        y = lam / LN10
        if y == x:
            return lam
        lam = math.nextafter(lam, math.inf if y < x else -math.inf)
    return None


def p46():
    out = []
    for j in (1, 3, 5, 7, 9, 11, 13, 127, 1001, 3203, 640001):
        x = j / 64.0
        lam = lam_for(x)
        if lam is None:
            out.append([j, None])
            continue
        out.append([j, repr(poisson_cdf(0, lam, True, True)), repr(round(-x, 5))])
    return out


# round5 at |x| >= 1e10 goes back to Python's round; and |x| just below.
def p47():
    out = []
    for x in (1e10, 9999999999.999998, 2.5e11, 123456789.000005, 0.000005, 0.000015):
        lam = lam_for(x)
        out.append([x, None if lam is None else repr(poisson_cdf(0, lam, True, True))])
    return out


# Prob.py sum_of_logs table (LN_SUM_MAX = 2^22, grown from 1024) and the
# 64-bit m in the upper tail: counts at the table edges, n + 1 wrapping to 0.
def p48():
    out = []
    for n, lam in ((0, 1.0), (1022, 1000.0), (1023, 1000.0), (1024, 1000.0),
                   (2047, 2000.0), (4194302, 4194000.0), (4194303, 4194000.0),
                   (4194304, 4194100.0), (4294967295, 1.0), (4294967295, 3.0)):
        out.append([n, repr(poisson_cdf(n, lam, False, True)),
                    repr(poisson_cdf(min(n, 5000), lam, True, True))])
    return out


# Same counts evaluated small-first then large-first: the table contents do
# not depend on call order.
def p49():
    seq = [(3, 2.5), (5000, 4900.0), (17, 30.0), (100000, 99000.0), (17, 30.0), (3, 2.5)]
    return [repr(poisson_cdf(n, l, False, True)) for n, l in seq]


# =========================================================== CallerFromAlignments
def make_fw(seed, chroms, dup=False):
    rng = random.Random(seed)
    t = FWTrack(fw=100, buffer_size=20000)
    for c, length, n, centers in chroms:
        for _ in range(n):
            if centers and rng.random() < 0.6:
                p = int(rng.choice(centers) + rng.gauss(0, 80))
            else:
                p = rng.randrange(0, length)
            p = min(max(p, 0), length - 1)
            s = rng.randrange(2)
            t.add_loc(c, p, s)
            if dup and rng.random() < 0.3:
                t.add_loc(c, p, s)
    t.finalize()
    t.set_rlengths({c: length for c, length, n, centers in chroms})
    return t


CHROMS_T = [(b"chrA", 60000, 1500, [10000, 30000, 30400]),
            (b"chrB", 90000, 4000, [20000, 50000, 80000])]
CHROMS_C = [(b"chrA", 60000, 1200, []), (b"chrB", 90000, 2500, [])]


def make_caller(treat, ctrl, tag):
    from MACS3.Signal.CallPeakUnit import CallerFromAlignments
    return CallerFromAlignments(treat, ctrl, 200, [200, 2000], 1.0, [1.0, 0.1],
                                False, 1.0, 0, 0.0, False, "PFX",
                                os.path.join(TMP, tag + "_t.bdg"),
                                os.path.join(TMP, tag + "_c.bdg"),
                                os.path.join(TMP, tag + "_cutoff.txt"), False)


def peaks_text(pk):
    s = io.StringIO()
    pk.write_to_narrowPeak(s, b"p_", b"N", "score", False)
    v = s.getvalue()
    return [v.count("\n"), hashlib.md5(v.encode()).hexdigest()[:16], v.split("\n")[0]]


# CallPeakUnit.py: qtable reuse (call_peaks :2679 `qtable.n == 0`), slot
# caches keyed by (qtable, mask, threshold) (:1443-1500), set_pseudocount
# after a call, call_broadpeaks after call_peaks, destroy() then reuse
# (pileup files unlinked, read_pileup_file fails, recomputed).
def p50():
    tr = make_fw(50, CHROMS_T)
    ct = make_fw(51, CHROMS_C)
    c = make_caller(tr, ct, "p50")
    out = [peaks_text(c.call_peaks(["q"], [1.0]))]
    out.append(peaks_text(c.call_peaks(["q"], [3.0], 100, 30)))
    out.append(peaks_text(c.call_peaks(["p"], [2.0], call_summits=True)))
    c.set_pseudocount(5.0)
    out.append(peaks_text(c.call_peaks(["f", "q"], [1.5, 1.0])))
    b = c.call_broadpeaks(["q"], [2.0], [1.0])
    s = io.StringIO()
    b.write_to_broadPeak(s, b"bp_", b"B", b"%s", "score", False)
    out.append([s.getvalue().count("\n"), hashlib.md5(s.getvalue().encode()).hexdigest()[:16]])
    c.destroy()
    out.append(peaks_text(c.call_peaks(["q"], [1.0])))
    c.destroy()
    return out


# Two callers alive at once sharing the module-level p-score cache and slot
# caches; the first is called again after the second built its table.
def p51():
    tr = make_fw(50, CHROMS_T)
    ct = make_fw(51, CHROMS_C)
    a = make_caller(tr, ct, "p51a")
    b = make_caller(tr, None, "p51b")
    out = [peaks_text(a.call_peaks(["q"], [2.0]))]
    out.append(peaks_text(b.call_peaks(["q"], [2.0])))
    out.append(peaks_text(a.call_peaks(["q"], [2.0])))
    out.append(peaks_text(b.call_peaks(["q", "p"], [1.0, 1.0])))
    a.destroy()
    b.destroy()
    return out


# Track changed after the q-table was built (filter_dup), then destroy() so
# the pileups are recomputed: p-scores missing from the table raise KeyError;
# with worker processes (pr, >1 CPU) the chromosome that raises first may be
# the largest batch rather than the first in name order.
def p52():
    tr = make_fw(52, CHROMS_T, dup=True)
    ct = make_fw(53, CHROMS_C)
    c = make_caller(tr, ct, "p52")
    out = [peaks_text(c.call_peaks(["q"], [1.0]))]
    tr.filter_dup(1)
    c.destroy()
    out.append(exc(lambda: peaks_text(c.call_peaks(["q"], [1.0]))))
    c.destroy()
    return out


# cutoff_analysis=True first (__pre_computes fills pqtable and qtable), then a
# plain call reusing it; the cutoff-analysis file itself.
def p53():
    tr = make_fw(54, CHROMS_T)
    ct = make_fw(55, CHROMS_C)
    c = make_caller(tr, ct, "p53")
    out = [peaks_text(c.call_peaks(["p"], [2.0], cutoff_analysis=True))]
    out.append(peaks_text(c.call_peaks(["q"], [1.5])))
    fn = os.path.join(TMP, "p53_cutoff.txt")
    out.append(hashlib.md5(open(fn, "rb").read()).hexdigest()[:16] if os.path.exists(fn) else None)
    c.destroy()
    return out


PROBES = [
    (1, "fw_filter_dup_list_alias", p01),
    (2, "fw_filter_dup_unfinalized_buf2", p02),
    (3, "fw_filter_dup_twice_maxnum0", p03),
    (4, "fw_threaded_finalize_filter", p04),
    (5, "fw_bam_append_after_finalize", p05),
    (6, "fw_bam_append_after_finalize_grow", p06),
    (7, "bam_flags_cigar_order", p07),
    (8, "bam_duplicate_ref_names_order", p08),
    (9, "bam_bad_refid_partial_append", p09),
    (10, "bam_trailing_byte", p10),
    (11, "bam_trailing_zeros_junk", p11),
    (12, "bampe_build_tlen_signs", p12),
    (13, "pe_bampe_append_after_finalize", p13),
    (14, "pe_bampe_append_after_finalize_grow", p14),
    (15, "pe_sort_negative_extremes", p15),
    (16, "pe_filter_dup_length_wrap", p16),
    (17, "pe_threaded_finalize_filter", p17),
    (18, "pe2_finalize_ties_small", p18),
    (19, "pe2_finalize_ties_large", p19),
    (20, "pe2_sort_unfinalized_ties", p20),
    (21, "pe2_pileup_equal_2p24", p21),
    (22, "pe2_pileup_equal_over_2p24", p22),
    (23, "pe2_pileup_single_record_sorted", p23),
    (24, "pe2_pileup_c_equal_odd_negative_d", p24),
    (25, "pe2_frag_append_identity", p25),
    (26, "pe2_frag_append_after_finalize", p26),
    (27, "pe2_frag_append_after_finalize_grow", p27),
    (28, "pe2_set_rlengths_trim", p28),
    (29, "frag_odd_fields", p29),
    (30, "frag_max_count_variants", p30),
    (31, "frag_bad_line_partial_append", p31),
    (32, "frag_comment_blank_lines", p32),
    (33, "frag_many_chroms_barcodes", p33),
    (34, "frag_gzip_header", p34),
    (35, "ncp_gap_length_boundaries", p35),
    (36, "ncp_dtypes_modules_maxv", p36),
    (37, "ncp_ties_nan_minv_equal", p37),
    (38, "ncp_empty_single_strided", p38),
    (39, "se_pileup_end_from_starts", p39),
    (40, "peakio_narrowpeak_g6_ties", p40),
    (41, "peakio_xls_round2_ties", p41),
    (42, "peakio_summit_pileup_col", p42),
    (43, "peakio_703_subpeaks", p43),
    (44, "peakio_score_column_kinds", p44),
    (45, "peakio_prefix_decoding", p45),
    (46, "prob_round5_half_way", p46),
    (47, "prob_round5_large", p47),
    (48, "prob_table_edges_wrap", p48),
    (49, "prob_call_order", p49),
    (50, "caller_call_order_reuse_destroy", p50),
    (51, "caller_two_callers_shared_caches", p51),
    (52, "caller_stale_table_keyerror", p52),
    (53, "caller_cutoff_analysis_then_reuse", p53),
]

FROM = int(os.environ.get("PROBES_FROM", "1"))
for pid, name, fn in PROBES:
    if pid >= FROM:
        run(pid, name, fn)
