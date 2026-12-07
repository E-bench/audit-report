"""Driver of the `api` surface: calls MACS3's Python API with arguments taken from a byte string and prints the results.

  <program> --dfz-script api_driver.py <case.bin> <scratch dir>

The program is a side's launcher (launcher.c), so the API is the version that side builds. The bytes are a list of
operations of OP_BYTES bytes each: a byte that picks one of OPS, then the bytes its arguments are read from (Reader;
past the end of the slice every read is 0, and values needed in bulk come from a generator seeded from it). An
operation reads its own slice only, so what one version does in an operation (an exception that ends it early) does
not shift the next ones. At most MAX_OPS operations run, each in a fresh state except for what MACS3 keeps across
calls itself (caches, pools). Every operation prints its arguments in short and its result, or the exception it
raised, one line per item, so that two versions can be compared line by line (stdout).

The API calls are the public functions and methods whose code pull request 756 changed (README.md, "Surfaces"), with
the calling conventions all three versions share. Values stay in what the CLI surfaces generate (coordinates below
2^30), except the properties of the call itself that the CLI never varies: array types, memory layout and ownership,
masks, special float values, call order, relative paths and the current directory.
"""
import gzip, io, os, struct, sys, types, weakref, zlib
import numpy as np

MAX_OPS = 6
OP_BYTES = 64


class Reader:
    def __init__(self, b):
        self.b, self.i = b, 0

    def u8(self):
        v = self.b[self.i] if self.i < len(self.b) else 0
        self.i += 1
        return v

    def u16(self):
        return self.u8() | self.u8() << 8

    def u32(self):
        return self.u16() | self.u16() << 16

    def i32(self):
        v = self.u32()
        return v - (1 << 32) if v >= 1 << 31 else v

    def pick(self, seq):
        return seq[self.u8() % len(seq)]

    def flag(self):
        return self.u8() & 1 == 1

    def f32(self):
        """A float: special values from a table or the raw bits of a float32 (NaN, infinities, subnormals included)."""
        k = self.u8()
        if k < 0xC0:
            return FLOATS[k % len(FLOATS)]
        return struct.unpack("<f", struct.pack("<I", self.u32()))[0]

    def pos_float(self):
        """A float meant to be positive (a scale factor, a cutoff): mostly ordinary, sometimes 0, -0.0, NaN, inf."""
        k = self.u8()
        return POS_FLOATS[k % len(POS_FLOATS)] if k < 0xF0 else self.f32()

    def seed(self):
        return self.u32() | 1


FLOATS = [0.0, 1.0, 0.5, 2.0, 10.0, -0.0, -1.0, 0.1, 3.0, 100.0, 1e-8, 1e30, float("nan"), float("inf"),
          float("-inf"), 0.25, 5.5, 1e4, 9999.995, 1e-45, 65504.0, 16777217.0, 0.3333333, 7.0]
POS_FLOATS = [1.0, 0.5, 2.0, 0.2, 0.02, 1.0, 10.0, 0.1, 3.0, 0.0, -0.0, float("nan"), float("inf"), 1e-8, 0.75, 1.0]
SCALES = [1.0, 0.5, 0.2, 0.02, 0.1, 0.75, 1.0, 0.33]
COORD_RANGES = [1000, 5000, 20000, 100000, 1000000, 300]
COUNTS = [0, 1, 2, 3, 10, 50, 200, 1000, 5000, 65536, 70000, 17]
DS = [0, 1, 2, 3, 50, 100, 147, 150, 151, 200, 1000, 10000, 199, 20]
CHROMS = [b"chr1", b"chr2", b"chrM", b"chrUn_JTFH01001998v1_decoy"]


class Rand:
    """xorshift32, so that the same bytes give the same values in every version (numpy's generators are not used)."""
    def __init__(self, s):
        self.s = s & 0xFFFFFFFF or 1

    def next(self):
        s = self.s
        s ^= s << 13 & 0xFFFFFFFF
        s ^= s >> 17
        s ^= s << 5 & 0xFFFFFFFF
        self.s = s
        return s

    def below(self, n):
        return self.next() % max(n, 1)

    def f32(self):
        """Like Reader.f32, from this generator: for values drawn in bulk (one per element or per peak)."""
        k = self.below(256)
        if k < 0xC0:
            return FLOATS[k % len(FLOATS)]
        return struct.unpack("<f", struct.pack("<I", self.next()))[0]


# ---------------------------------------------------------------- printing

def canon(v, depth=0):
    if isinstance(v, np.ma.MaskedArray):
        return "masked" + canon(np.ma.getdata(v), depth) + "mask" + canon(np.ma.getmaskarray(v), depth)
    if isinstance(v, np.ndarray):
        if v.dtype.names:
            v = [tuple(canon(x[n]) for n in v.dtype.names) for x in v[:64]] + (["..."] if len(v) > 64 else [])
            return "rec%s" % (v,)
        head = "%s%s" % (v.dtype.str, list(v.shape))
        flat = v.ravel()
        if flat.size <= 64:
            return head + "[" + ",".join(canon(x) for x in flat.tolist()) + "]"
        import hashlib
        return head + "{sha1 %s, first %s, last %s}" % (hashlib.sha1(np.ascontiguousarray(flat).tobytes()).hexdigest()[:16],
                                                       canon(flat[:8].tolist()), canon(flat[-8:].tolist()))
    if isinstance(v, (np.floating, float)):
        return repr(float(v))
    if isinstance(v, (np.integer, np.bool_)):
        return repr(v.item())
    if isinstance(v, (list, tuple)):
        if depth > 3:
            return "..."
        inner = ",".join(canon(x, depth + 1) for x in v[:64]) + (",..." if len(v) > 64 else "")
        return ("[%s]" if isinstance(v, list) else "(%s)") % inner
    if isinstance(v, dict):
        return "{" + ",".join("%s:%s" % (canon(k), canon(v[k], depth + 1)) for k in sorted(v, key=repr)) + "}"
    if isinstance(v, (set, frozenset)):
        return "set" + canon(sorted(v, key=repr))
    import re
    return re.sub(r" at 0x[0-9a-f]+", "", repr(v))   # an object's address differs from run to run


def say(name, v):
    print("  %s: %s" % (name, canon(v) if not isinstance(v, str) else v), flush=True)


class Stop(Exception):
    """A call that changes an object failed: what it left behind is not defined in any version, so the operation
    ends there (like a failed run, whose leftovers are not compared)."""


def attempt(name, f, mutates=False):
    try:
        r = f()
    except BaseException as e:   # every outcome is a result to compare, including exits from inside MACS3
        msg = str(e)
        import re
        msg = re.sub(r" at 0x[0-9a-f]+", "", msg)
        print("  %s: raises %s: %s" % (name, type(e).__name__, msg[:300]), flush=True)
        if mutates:
            raise Stop()
        return None
    say(name, r)
    return r


def make(name, f):
    """Constructs an object: prints `ok` or the exception, returns the object or None."""
    try:
        o = f()
    except BaseException as e:
        print("  %s: raises %s: %s" % (name, type(e).__name__, str(e)[:300]), flush=True)
        return None
    print("  %s: ok" % name, flush=True)
    return o


# ---------------------------------------------------------------- building blocks

def fw_track(r, dup=False):
    """An FWTrack: 1 or 2 chromosomes, a number of 5' ends each (with many duplicates when `dup`)."""
    from MACS3.Signal.FixWidthTrack import FWTrack
    t = FWTrack(buffer_size=r.pick([100000, 1, 16, 1000]))
    rnd, nch, L = Rand(r.seed()), 1 + r.u8() % 2, r.pick(COORD_RANGES)
    n = [r.pick(COUNTS) for _ in range(nch)]
    span = max(L // 50, 2) if dup else L
    for k in range(nch):
        for _ in range(n[k]):
            t.add_loc(CHROMS[k], rnd.below(span), rnd.below(2))
    say("track", "FWTrack chroms=%d n=%s L=%d dup=%s" % (nch, n, L, dup))
    return t, [CHROMS[k] for k in range(nch)], L


def pe_track(r, dup=False):
    from MACS3.Signal.PairedEndTrack import PETrackI
    t = PETrackI(buffer_size=r.pick([100000, 1, 16, 1000]))
    rnd, nch, L = Rand(r.seed()), 1 + r.u8() % 2, r.pick(COORD_RANGES)
    n = [r.pick(COUNTS) for _ in range(nch)]
    flen = r.pick([1, 50, 150, 300, 1000])
    span = max(L // 50, 2) if dup else L
    for k in range(nch):
        for _ in range(n[k]):
            s = rnd.below(span)
            t.add_loc(CHROMS[k], s, s + 1 + rnd.below(flen))
    say("track", "PETrackI chroms=%d n=%s L=%d flen=%d dup=%s" % (nch, n, L, flen, dup))
    return t, [CHROMS[k] for k in range(nch)], L


def pe2_track(r):
    from MACS3.Signal.PairedEndTrack import PETrackII
    t = PETrackII(buffer_size=r.pick([100000, 1, 16, 1000]))
    rnd, nch, L = Rand(r.seed()), 1 + r.u8() % 2, r.pick(COORD_RANGES)
    n = [r.pick(COUNTS[:9] + [20, 40]) for _ in range(nch)]
    distinct = r.pick([1, 2, 5, 1000])          # distinct (l, r) pairs: few give many ties
    counts = r.pick([[1], [2], [1, 2, 3], [65535], [1, 1, 1, 7], [300]])
    nbc = r.pick([1, 3, 20, 1000])
    for k in range(nch):
        for i in range(n[k]):
            j = rnd.below(distinct)
            s = (j * 7919) % L
            t.add_loc(CHROMS[k], s, s + 50 + j % 200, b"BC%d-1" % rnd.below(nbc), counts[rnd.below(len(counts))])
    say("track", "PETrackII chroms=%d n=%s L=%d distinct=%d counts=%s barcodes=%d" % (nch, n, L, distinct, counts, nbc))
    return t, [CHROMS[k] for k in range(nch)], L


def ds_scales(r):
    k = 1 + r.u8() % 4
    ds = [r.pick(DS) for _ in range(k)]
    return ds, [r.pos_float() for _ in range(k)]


def layout(r, a, what):
    """The same values in another layout or ownership: strided view, read-only, a view of a larger array."""
    m = r.u8() % 5
    if m == 1 and a.ndim == 1:
        b = np.empty(a.shape[0] * 2, a.dtype)
        b[::2] = a
        a = b[::2]
    elif m == 2:
        a = a.copy()
        a.setflags(write=False)
    elif m == 3:
        a = np.concatenate([a, a[:1]])[:len(a)]
    say(what, ["plain", "strided", "read-only", "view", "plain"][m])
    return a


# ---------------------------------------------------------------- operations

def op_fw_pileup(r):
    t, chroms, L = fw_track(r)
    attempt("finalize", lambda: t.finalize(), mutates=True)
    t.set_rlengths({c: L for c in chroms})
    ds, sc = ds_scales(r)
    base, directional, shift = r.f32(), r.flag(), r.pick([0, 1, -1, 50, -50, 73, 200])
    say("args", (ds, sc, base, directional, shift))
    for c in chroms:
        attempt("pileup_a_chromosome_c " + c.decode(), lambda: t.pileup_a_chromosome_c(c, ds, sc, base, directional, shift))
    d, s = r.pick(DS), r.pos_float()
    attempt("pileup_a_chromosome", lambda: t.pileup_a_chromosome(chroms[0], d, s, base, directional, shift))


def op_pe_pileup(r):
    t, chroms, L = pe_track(r)
    attempt("finalize", lambda: t.finalize(), mutates=True)
    if r.u8() % 3 == 0 and chroms[0] in t.locations:
        # the same records in another layout, unsorted, sorted again (pr756 sorts plain arrays through a key view)
        c = chroms[0]
        a = t.locations[c][:t.size[c]][::-1].copy()
        t.locations[c] = layout(r, a, "locations")
        t.is_sorted = False
        attempt("sort", lambda: t.sort(), mutates=True)
        attempt("sorted locations", lambda: t.locations[c][:t.size[c]])
    t.set_rlengths({c: L for c in chroms})
    ds, sc = ds_scales(r)
    base = r.f32()
    say("args", (ds, sc, base))
    for c in chroms:
        attempt("pileup_a_chromosome_c " + c.decode(), lambda: t.pileup_a_chromosome_c(c, ds, sc, base))
    s = r.pos_float()
    attempt("pileup_a_chromosome", lambda: t.pileup_a_chromosome(chroms[0], s, base))


def op_fw_filter_dup(r):
    t, chroms, L = fw_track(r, dup=True)
    attempt("finalize", lambda: t.finalize(), mutates=True)
    hold, maxnum = r.u8() % 5, r.pick([-1, 0, 1, 2, 3])
    keep = None
    plus = t.get_locations_by_chr(chroms[0])[0]
    if hold == 1:
        keep = weakref.ref(plus)
    elif hold == 2:
        keep = plus
    elif hold == 3:
        t.get_locations_by_chr(chroms[0])[0] = layout(r, plus, "plus strand")
    elif hold == 4:     # the list of both strands, as get_locations_by_chr returns it
        keep = t.get_locations_by_chr(chroms[0])
    del plus
    say("args", ("hold", ["none", "weakref", "reference", "relayout", "strand list"][hold], "maxnum", maxnum))
    attempt("filter_dup", lambda: t.filter_dup(maxnum), mutates=True)
    for c in chroms:
        attempt("locations " + c.decode(), lambda: list(t.get_locations_by_chr(c)))
    if hold == 1:
        say("weakref", "dead" if keep() is None else canon(keep()))
    elif hold == 2:
        say("held array", keep)
    elif hold == 4:
        say("held strand list", list(keep))


def op_pe_filter_dup(r):
    t, chroms, L = pe_track(r, dup=True)
    attempt("finalize", lambda: t.finalize(), mutates=True)
    hold, maxnum = r.u8() % 4, r.pick([-1, 0, 1, 2, 3])
    keep = None
    a = t.locations[chroms[0]]
    if hold == 1:
        keep = weakref.ref(a)
    elif hold == 2:
        keep = a
    elif hold == 3:
        t.locations[chroms[0]] = layout(r, a, "locations")
    del a
    say("args", ("hold", ["none", "weakref", "reference", "relayout"][hold], "maxnum", maxnum))
    attempt("filter_dup", lambda: t.filter_dup(maxnum), mutates=True)
    for c in chroms:
        attempt("locations " + c.decode(), lambda: t.locations[c][:t.size[c]])
    attempt("totals", lambda: (t.total, t.length, t.average_template_length))
    if hold == 1:
        say("weakref", "dead" if keep() is None else canon(keep()))
    elif hold == 2:
        say("held array", keep)


def op_pe2_finalize(r):
    t, chroms, L = pe2_track(r)
    attempt("finalize", lambda: t.finalize(), mutates=True)
    for c in chroms:
        attempt("locations " + c.decode(), lambda: t.locations[c][:t.size[c]])
        attempt("barcodes " + c.decode(), lambda: t.barcodes[c][:t.size[c]])
    attempt("barcode_dict", lambda: t.barcode_dict)
    attempt("totals", lambda: (t.total, t.length, t.average_template_length))
    k = r.u8() % 4
    if k:
        sel = set(b"BC%d-1" % i for i in range(0, 20, k))
        u = make("subset", lambda: t.subset(sel))
        if u is not None:
            for c in sorted(u.locations):
                attempt("subset locations " + c.decode(), lambda: u.locations[c][:u.size[c]])
                attempt("subset barcodes " + c.decode(), lambda: u.barcodes[c][:u.size[c]])
            attempt("subset totals", lambda: (u.total, u.length))


def op_pe2_pileup(r):
    t, chroms, L = pe2_track(r)
    attempt("finalize", lambda: t.finalize(), mutates=True)
    t.set_rlengths({c: L for c in chroms})
    if r.flag():
        t.is_sorted = r.flag()
        say("is_sorted set", t.is_sorted)
    s, base = r.pos_float(), r.f32()
    say("args", (s, base))
    for c in chroms:
        attempt("pileup_a_chromosome " + c.decode(), lambda: t.pileup_a_chromosome(c, s, base))
    ds, sc = ds_scales(r)
    say("args_c", (ds, sc))
    attempt("pileup_a_chromosome_c", lambda: t.pileup_a_chromosome_c(chroms[0], ds, sc, base))


def tags(r, n, L, dtype):
    rnd = Rand(r.seed())
    a = np.array(sorted(rnd.below(L) for _ in range(n)), dtype="i8")
    info = np.iinfo(dtype)
    return np.clip(a, info.min, info.max).astype(dtype)


def op_se_pileup(r):
    from MACS3.Signal import Pileup, PileupV2
    which = r.u8() & 1
    f = Pileup.se_all_in_one_pileup if which == 0 else PileupV2.pileup_from_PN_shifted
    # pairs whose concatenation is int32 (the same dtype twice reads past a narrower buffer in every version)
    dp, dm = r.pick([("i4", "i4"), ("i4", "i4"), ("u1", "i4"), ("i4", "u1"), ("i2", "i4"), ("u2", "i4"), ("i4", "i1")])
    L = r.pick(COORD_RANGES)
    np_, nm = r.pick(COUNTS[:9]), r.pick(COUNTS[:9])
    plus, minus = tags(r, np_, L, dp), tags(r, nm, L, dm)
    five, three, rl = r.pick([0, 1, 50, 75, 100, 147, -10]), r.pick([0, 1, 50, 75, 100, 147, -10]), r.pick([0, 1, 50, 1000, L])
    sc, base = r.pos_float(), r.f32()
    say("args", ("Pileup.se_all_in_one_pileup" if which == 0 else "PileupV2.pileup_from_PN_shifted", dp, np_, dm, nm, L,
                 five, three, rl, sc, base))
    attempt("result", lambda: f(plus, minus, five, three, rl, sc, base))


def pv(r, n, L, dtype_v="f4"):
    rnd = Rand(r.seed())
    p = np.array(sorted(set(1 + rnd.below(L) for _ in range(n))), dtype="i4")
    v = np.array([rnd.f32() if rnd.below(4) == 0 else float(rnd.below(20)) for _ in range(len(p))], dtype=dtype_v)
    return p, v


def op_naive_call_peaks(r):
    from MACS3.Signal import Pileup, PileupV2
    m = r.u8() & 1
    f = (Pileup if m == 0 else PileupV2).naive_call_peaks
    p, v = pv(r, r.pick([0, 1, 2, 10, 50, 200, 1000]), r.pick(COORD_RANGES))
    kind = r.u8() % 6
    if kind == 1:
        rnd = Rand(r.seed())
        v = np.ma.masked_array(v, mask=[rnd.below(3) == 0 for _ in range(len(v))])
    elif kind == 2:
        p, v = layout(r, p, "positions"), layout(r, v, "values")
    elif kind == 3:
        v = v.astype("f8")
    elif kind == 4:
        p, v = p.tolist(), v.tolist()
    mn, mx = r.f32(), r.pick([1e30, 5.0, 10.0, float("inf"), float("nan")])
    gap, ml = r.pick([50, 0, 1, 200, -1]), r.pick([200, 0, 1, 10, 1000])
    say("args", ("Pileup" if m == 0 else "PileupV2", ["plain", "masked", "layout", "float64", "lists", "plain"][kind],
                 len(p), mn, mx, gap, ml))
    attempt("peaks", lambda: f([p, v], mn, max_v=mx, max_gap=gap, min_length=ml))


def op_over_two_pv(r):
    from MACS3.Signal import Pileup, PileupV2
    m = r.u8() & 1
    f = (Pileup if m == 0 else PileupV2).over_two_pv_array
    L = r.pick(COORD_RANGES)
    a, b = pv(r, r.pick([1, 2, 10, 50, 200]), L), pv(r, r.pick([1, 2, 10, 50, 200]), L)
    if r.flag():
        b = (a[0].copy(), b[1][:len(a[0])] if len(b[1]) >= len(a[0]) else np.resize(b[1], len(a[0])))
    fn = r.pick(["max", "min", "mean", "max"])
    say("args", ("Pileup" if m == 0 else "PileupV2", len(a[0]), len(b[0]), fn))
    attempt("result", lambda: f(list(a), list(b), func=fn))


def op_peakio(r):
    from MACS3.IO.PeakIO import PeakIO
    pk = PeakIO()
    rnd = Rand(r.seed())
    n = r.pick([0, 1, 2, 5, 30, 100])
    same_end = r.pick([1, 1, 2, 3, 30])
    for i in range(n):
        c = CHROMS[rnd.below(2)]
        s = 100 * (i // same_end) + rnd.below(50)
        e = 100 * (i // same_end) + 400
        pk.add(c, s, e, summit=s + rnd.below(max(e - s, 1)), peak_score=rnd.f32(), pileup=rnd.f32(), pscore=rnd.f32(),
               fold_change=rnd.f32(), qscore=rnd.f32())
    col = r.pick(["score", "pileup", "pscore", "fc", "qscore", "length", "start", "end", "summit", "score"])
    prefix = r.pick([b"%s_peak_", b"p_", b"%s_x_"])
    tl = r.flag()
    say("args", (n, same_end, col, prefix, tl))
    for name, w in (("narrowPeak", lambda f: pk.write_to_narrowPeak(f, name_prefix=prefix, name=b"r", score_column=col, trackline=tl)),
                    ("xls", lambda f: pk.write_to_xls(f, name_prefix=prefix, name=b"r")),
                    ("summit_bed", lambda f: pk.write_to_summit_bed(f, name_prefix=prefix, name=b"r", score_column=col, trackline=tl))):
        def run(w=w):
            f = io.StringIO()
            w(f)
            return f.getvalue()
        out = attempt(name + " written", lambda: len(run()))
        if out is not None:
            for line in run().splitlines():
                print("    " + line)


def op_poisson(r):
    from MACS3.Signal.Prob import poisson_cdf
    calls = []
    for _ in range(1 + r.u8() % 6):
        n = r.pick([0, 1, 2, 10, 100, 1000, 100000, 5000000, r.u16(), r.u32() % 5000001])
        lam = r.pick([0.5, 1.0, 10.0, 100.0, 700.0, 701.0, 1000.0, 1e5, 1e7, 1e-3, r.u16() / 7.0 + 1e-3])
        calls.append((n, lam, r.flag(), r.flag()))
    for n, lam, lower, lg in calls:
        attempt("poisson_cdf%s" % ((n, lam, lower, lg),), lambda: poisson_cdf(n, lam, lower, lg))


def write_bgzf(path, data, bgzf=True, block=65280):
    if not bgzf:
        with gzip.open(path, "wb") as f:
            f.write(data)
        return
    out = bytearray()
    for i in range(0, max(len(data), 1), block):
        chunk = data[i:i + block]
        c = zlib.compressobj(6, zlib.DEFLATED, -15)
        z = c.compress(chunk) + c.flush()
        out += b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00" + struct.pack("<H", len(z) + 25)
        out += z + struct.pack("<II", zlib.crc32(chunk) & 0xFFFFFFFF, len(chunk))
    out += bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
    open(path, "wb").write(bytes(out))


def place(r, scratch, name, body, other_body, compressed, block=65280):
    """Writes the file under scratch/A and returns (path to give the parser, directory to construct the parser in,
    directory to change to before building); in the latter, a file of the same name holds `other_body`."""
    a, b = os.path.join(scratch, "A"), os.path.join(scratch, "B")
    os.makedirs(a, exist_ok=True)
    os.makedirs(b, exist_ok=True)
    full = os.path.join(a, name)
    if compressed:
        write_bgzf(full, body, compressed == 2, block)
    else:
        open(full, "wb").write(body)
    mode = r.u8() % 3   # 0: absolute path; 1: relative, built from the same directory; 2: relative, built elsewhere
    if mode == 2:       # the other directory has a file of the same name with other content (also a valid file)
        other = os.path.join(b, name)
        if compressed:
            write_bgzf(other, other_body, compressed == 2, block)
        else:
            open(other, "wb").write(other_body)
    say("file", "%s %d bytes, %s, %s" % (name, len(body), ["plain", "gzip", "BGZF"][compressed],
                                        ["absolute path", "relative path", "relative path, cwd changed before building"][mode]))
    return (full if mode == 0 else name), a, (b if mode == 2 else a)


def op_frag_parser(r, scratch):
    from MACS3.IO.Parser import FragParser
    rnd = Rand(r.seed())
    n = r.pick([1, 2, 10, 100, 1000])
    eol = r.pick([b"\n", b"\n", b"\r\n"])
    counts = r.pick([[b"1"], [b"1", b"2", b"3"], [b"65535"], [b"65536"], [b"007"], [b"+5"], [b"0"], [b"70000"]])
    extra = r.pick([b"", b"", b"\tx"])
    # barcodes: BC<n>-1, or cell barcodes of 16 bases as 10x writes them, of 24 or of 8 (pr756 compares them in words
    # of 8 bytes); few or many distinct ones
    blen, nbc = r.pick([0, 16, 24, 8]), r.pick([8, 100, 5000])
    bc = (lambda k: b"BC%d-1" % k) if not blen else \
        (lambda k: bytes(b"ACGT"[(k >> (2 * (i % 12))) & 3 ^ (i // 12) % 4] for i in range(blen)) + b"-1")
    lines = [b"# comment" + eol] if r.flag() else []
    for i in range(n):
        s = rnd.below(r.pick([1000, 100000])) if i == 0 else rnd.below(100000)
        lines.append(b"%s\t%d\t%d\t%s\t%s%s%s" % (CHROMS[rnd.below(2)], s, s + 20 + rnd.below(500), bc(rnd.below(nbc)),
                                                  counts[rnd.below(len(counts))], extra, eol))
    body = b"".join(lines)
    path, here, there = place(r, scratch, "f.frag" + r.pick(["", ".gz"]), body, b"".join(lines[:len(lines) // 2 + 1]), r.u8() % 3)
    mc = r.pick([0, None, 3, True, 3.0, np.int64(3), 70000, 1, -1])
    say("args", ("max_count", mc, "n", n, "eol", eol, "counts", counts, "extra", extra, "barcode bases", blen, "barcodes", nbc))
    cwd = os.getcwd()
    try:
        os.chdir(here)
        p = make("FragParser", lambda: FragParser(path))
        os.chdir(there)
        t = make("build_petrack", lambda: p.build_petrack(max_count=mc)) if p is not None else None
    finally:
        os.chdir(cwd)
    if t is not None:
        attempt("finalize", lambda: t.finalize(), mutates=True)
        for c in sorted(t.locations):
            attempt("locations " + c.decode(errors="replace"), lambda: t.locations[c][:t.size[c]])
            attempt("barcodes " + c.decode(errors="replace"), lambda: t.barcodes[c][:t.size[c]])
        attempt("totals", lambda: (t.total, t.length, t.average_template_length))


def bam_bytes(r, pe):
    rnd = Rand(r.seed())
    refs = [(CHROMS[0], 1000000), (CHROMS[1], 500000)]
    hdr = b"@HD\tVN:1.6\n"
    out = bytearray(b"BAM\x01" + struct.pack("<i", len(hdr)) + hdr + struct.pack("<i", len(refs)))
    for nm, ln in refs:
        out += struct.pack("<i", len(nm) + 1) + nm + b"\x00" + struct.pack("<i", ln)
    n = r.pick([1, 2, 10, 100, 1000, 5000, 20000, 1000])
    # read length: short reads, or long reads (a record of a 300 kb read is longer than the 256 KB pr756 keeps in front
    # of each inflated batch)
    rl = r.pick([50, 50, 50, 150, 20000, 300000])
    if rl > 1000:
        n = min(n, 20)
    for i in range(n):
        ref, pos = rnd.below(2), rnd.below(400000)
        name = b"r%d\x00" % i
        cig = struct.pack("<I", rl << 4)
        seq = b"\x11" * (rl // 2)
        qual = b"\x1e" * rl
        if pe:
            tlen = 100 + rnd.below(400)
            mpos = pos + tlen - rl
            flags = [(99, tlen), (147, -tlen)][rnd.below(2)]
            if flags[0] == 147:
                pos, mpos = mpos, pos
            flag, tl = flags
        else:
            flag, tl, mpos = rnd.below(2) * 16, 0, -1
        core = struct.pack("<iiBBHHHiiii", ref, pos, len(name), 60, 4680, 1, flag, rl, ref if pe else -1, mpos, tl)
        rec = core + name + cig + seq + qual
        out += struct.pack("<i", len(rec)) + rec
    return bytes(out), (n, rl)


def op_bam_parser(r, scratch):
    from MACS3.IO.Parser import BAMParser, BAMPEParser
    pe = r.flag()
    body, n = bam_bytes(r, pe)
    other, _ = bam_bytes(r, pe)
    block = r.pick([65280, 65280, 4096, 512])
    path, here, there = place(r, scratch, "t.bam", body, other, 1 + (r.u8() & 1), block)
    say("BGZF block", block)
    first = r.pick(["build", "tsize", "sniff"])
    say("args", ("BAMPE" if pe else "BAM", "records", n[0], "read length", n[1], first))
    cwd = os.getcwd()
    try:
        os.chdir(here)
        p = make("parser", lambda: (BAMPEParser if pe else BAMParser)(path))
        if p is None:
            return
        if first == "tsize":
            attempt("tsize", lambda: p.tsize())
        elif first == "sniff":
            attempt("sniff", lambda: p.sniff())
        os.chdir(there)
        t = make("build", lambda: p.build_petrack() if pe else p.build_fwtrack())
    finally:
        os.chdir(cwd)
    if t is not None:
        attempt("finalize", lambda: t.finalize(), mutates=True)
        for c in (CHROMS[0], CHROMS[1]):
            attempt("locations " + c.decode(), lambda: t.locations[c][:t.size[c]] if pe else list(t.get_locations_by_chr(c)))


def op_parser_append(r, scratch):
    """A track built by a parser from one file, then a second file appended by a parser (append_petrack /
    append_fwtrack: pr756 appends a parser's records in bulk), with or without a reference held to the track's arrays
    across the append; then finalize."""
    from MACS3.IO.Parser import FragParser, BAMParser, BAMPEParser
    kind = r.pick(["FRAG", "BAM", "BAMPE"])
    rnd = Rand(r.seed())
    os.makedirs(scratch, exist_ok=True)
    paths = []
    for j in range(2):
        if kind == "FRAG":
            n = r.pick([1, 3, 10, 200, 3000])
            blen = r.pick([0, 16])
            lines = b"".join(b"%s\t%d\t%d\t%s\t%d\n" % (CHROMS[rnd.below(2 + j)], s, s + 30 + rnd.below(300),
                                                          (b"BC%d-1" % rnd.below(20)) if not blen else b"ACGTACGTACGT%04d-1" % rnd.below(20),
                                                          1 + rnd.below(3))
                             for s in (rnd.below(50000) for _ in range(n)))
            path = os.path.join(scratch, "f%d.frag" % j)
            open(path, "wb").write(lines)
            say("file %d" % j, "FRAG %d lines" % n)
        else:
            body, (n, rl) = bam_bytes(r, kind == "BAMPE")
            path = os.path.join(scratch, "t%d.bam" % j)
            write_bgzf(path, body, True, r.pick([65280, 4096]))
            say("file %d" % j, "%s %d records of %d bp" % (kind, n, rl))
        paths.append(path)
    buf = r.pick([100000, 2, 16, 1000])
    if kind == "FRAG":
        t = make("build_petrack", lambda: FragParser(paths[0], buffer_size=buf).build_petrack())
    elif kind == "BAM":
        t = make("build_fwtrack", lambda: BAMParser(paths[0], buffer_size=buf).build_fwtrack())
    else:
        t = make("build_petrack", lambda: BAMPEParser(paths[0], buffer_size=buf).build_petrack())
    if t is None:
        return
    held = None
    if r.flag() and kind != "BAM":
        c0 = sorted(t.locations)[0] if t.locations else None
        held = (c0, t.locations[c0]) if c0 is not None else None
    if kind == "FRAG":
        attempt("append_petrack", lambda: FragParser(paths[1], buffer_size=buf).append_petrack(t) and "done", mutates=True)
    elif kind == "BAM":
        attempt("append_fwtrack", lambda: BAMParser(paths[1], buffer_size=buf).append_fwtrack(t) and "done", mutates=True)
    else:
        attempt("append_petrack", lambda: BAMPEParser(paths[1], buffer_size=buf).append_petrack(t) and "done", mutates=True)
    if held is not None:
        # pr756 grows a track's arrays by copying them into new ones (PETrackII.reserve, documented): whether the
        # array held before the append is still the track's is a difference by design (dfz_compare)
        say("held array after append", "the track's" if held[1] is t.locations[held[0]] else "another")
    attempt("finalize", lambda: t.finalize(), mutates=True)
    for c in sorted(t.get_chr_names()):
        attempt("locations " + c.decode(errors="replace"),
                lambda: list(t.get_locations_by_chr(c)) if kind == "BAM" else t.locations[c][:t.size[c]])
    attempt("totals", lambda: (t.total, t.length) if kind == "BAM" else (t.total, t.length, t.average_template_length))


def model_track(r):
    """An FWTrack with paired plus/minus peaks around sites, and background tags."""
    from MACS3.Signal.FixWidthTrack import FWTrack
    t = FWTrack()
    rnd = Rand(r.seed())
    nch = 1 + r.u8() % 3
    sites, per, d, noise = r.pick([50, 120, 300]), r.pick([5, 15, 30]), r.pick([100, 150, 200, 300]), r.pick([0, 500, 3000])
    L = 2000000
    for k in range(nch):
        for i in range(sites // nch):
            c = 2000 + i * (L // sites)
            for _ in range(per):
                t.add_loc(CHROMS[k], c - d // 2 + rnd.below(40) - 20, 0)
                t.add_loc(CHROMS[k], c + d // 2 + rnd.below(40) - 20, 1)
        for _ in range(noise):
            t.add_loc(CHROMS[k], rnd.below(L), rnd.below(2))
    say("track", "model chroms=%d sites=%d per=%d d=%d noise=%d" % (nch, sites, per, d, noise))
    return t, [CHROMS[k] for k in range(nch)], L


def op_peak_model(r):
    from MACS3.Signal.PeakModel import PeakModel
    t, chroms, L = model_track(r)
    t.finalize()
    t.set_rlengths({c: L for c in chroms})
    if r.u8() % 4 == 0:
        plus = t.get_locations_by_chr(chroms[0])[0]
        t.get_locations_by_chr(chroms[0])[0] = layout(r, plus, "plus strand")
    quiet = lambda *a, **k: None
    opt = types.SimpleNamespace(gsize=r.pick([1e6, 2.7e9, 1e5]), umfold=r.pick([50, 100, 30]), lmfold=r.pick([5, 2, 10]),
                                bw=r.pick([200, 300, 100]), d_min=r.pick([20, 0, 100]), info=quiet, debug=quiet, warn=quiet,
                                tsize=50)
    mp = r.pick([500, 10, 1000])
    say("args", (opt.gsize, opt.umfold, opt.lmfold, opt.bw, opt.d_min, mp))
    m = make("PeakModel", lambda: PeakModel(opt, t, max_pairnum=mp))
    if m is None:
        return
    if attempt("build", lambda: m.build() or "done") is not None:
        for a in ("d", "scan_window", "min_tags", "alternative_d", "plus_line", "minus_line", "shifted_line", "xcorr",
                  "ycorr"):
            attempt(a, lambda: getattr(m, a))


def op_caller(r, scratch):
    from MACS3.Signal.CallPeakUnit import CallerFromAlignments
    treat, chroms, L = model_track(r)
    ctrl = None
    if r.flag():
        from MACS3.Signal.FixWidthTrack import FWTrack
        ctrl = FWTrack()
        rnd = Rand(r.seed())
        for c in (chroms if r.flag() else chroms[:1]):
            for _ in range(r.pick([100, 2000, 10000])):
                ctrl.add_loc(c, rnd.below(L), rnd.below(2))
    for t in (treat, ctrl):
        if t is not None:
            t.finalize()
            t.set_rlengths({c: L for c in chroms})
    d = r.pick([200, 150, 147, 1, 1000])
    cds = r.pick([[200, 1000, 10000], [200], [200, 1000], [200, 1000, 5000, 10000], [d, 1000, 10000]])
    # scaling factors as callpeak derives them (a ratio of depths, at most 1, and the fixed 1, 0.2, 0.02 style ones):
    # tiny ones make the p-score table of every version run for minutes
    csf = [r.pick(SCALES) for _ in cds]
    kw = dict(d=d, ctrl_d_s=cds, treat_scaling_factor=r.pick(SCALES), ctrl_scaling_factor_s=csf,
              pseudocount=r.pick([1.0, 0.0, 0.5]), end_shift=r.pick([0, 10, -10]), lambda_bg=r.pick([0, 0.5, 2.0]),
              save_bedGraph=r.flag(), bedGraph_filename_prefix=os.path.join(scratch, "bdg"),
              bedGraph_treat_filename=os.path.join(scratch, "t.bdg"), bedGraph_control_filename=os.path.join(scratch, "c.bdg"),
              cutoff_analysis_filename=os.path.join(scratch, "cutoff.txt"))
    say("args", (None if ctrl is None else "control", {k: v for k, v in kw.items() if "filename" not in k}))
    c = make("CallerFromAlignments", lambda: CallerFromAlignments(treat, ctrl, **kw))
    if c is None:
        return
    for step in range(1 + r.u8() % 3):
        k = r.u8() % 4
        sym = r.pick([["p"], ["q"], ["f"], ["p", "q"]])
        if k == 0 or k == 1:
            cut = [r.pick([2.0, 5.0, 1.0, 0.5]) for _ in sym]
            args = (sym, cut, r.pick([200, 1, 100]), r.pick([50, 0, 30]), k == 1, r.flag())
            pk = make("call_peaks%s" % (args,), lambda: c.call_peaks(*args))
        elif k == 2:
            l1, l2 = [r.pick([2.0, 5.0, 3.0]) for _ in sym], [r.pick([1.0, 0.5, 2.0]) for _ in sym]
            args = (sym, l1, l2, r.pick([200, 1]), r.pick([50, 0]), r.pick([400, 50]), r.flag())
            pk = make("call_broadpeaks%s" % (args,), lambda: c.call_broadpeaks(*args))
        else:
            pc = r.pick([1.0, 0.0, 2.0])
            attempt("set_pseudocount(%r)" % pc, lambda: c.set_pseudocount(pc), mutates=True)
            continue
        if pk is None:   # the caller keeps tables and caches across calls: after a failed call they are not defined
            raise Stop()
        if pk is not None:
            f = io.StringIO()
            try:
                pk.write_to_narrowPeak(f) if k < 2 else pk.write_to_gappedPeak(f)
            except BaseException as e:
                print("    write raises %s: %s" % (type(e).__name__, e))
            for line in f.getvalue().splitlines():
                print("    " + line)
    attempt("destroy", lambda: c.destroy())


OPS = [("fw_pileup", op_fw_pileup), ("pe_pileup", op_pe_pileup), ("fw_filter_dup", op_fw_filter_dup),
       ("pe_filter_dup", op_pe_filter_dup), ("pe2_finalize", op_pe2_finalize), ("pe2_pileup", op_pe2_pileup),
       ("se_pileup", op_se_pileup), ("naive_call_peaks", op_naive_call_peaks), ("over_two_pv", op_over_two_pv),
       ("peakio", op_peakio), ("poisson", op_poisson), ("frag_parser", op_frag_parser), ("bam_parser", op_bam_parser),
       ("peak_model", op_peak_model), ("caller", op_caller), ("parser_append", op_parser_append)]
NEEDS_SCRATCH = {"frag_parser", "bam_parser", "caller", "parser_append"}


def main():
    # one line at a time: MACS3 logs to stderr, which goes to the same file
    sys.stdout.reconfigure(line_buffering=True)
    data = open(sys.argv[1], "rb").read()
    scratch = os.path.abspath(sys.argv[2])
    os.makedirs(scratch, exist_ok=True)
    for k in range(MAX_OPS):
        at = k * OP_BYTES
        if at >= len(data):
            break
        name, f = OPS[data[at] % len(OPS)]
        r = Reader(data[at + 1:at + OP_BYTES])
        print("op %d %s" % (k, name), flush=True)
        sub = os.path.join(scratch, "op%d" % k)
        try:
            if name in NEEDS_SCRATCH:
                os.makedirs(sub, exist_ok=True)
                f(r, sub)
            else:
                f(r)
        except Stop:
            print("  (operation ended: a call that changes the object failed)", flush=True)
        except BaseException as e:
            print("  op raises %s: %s" % (type(e).__name__, str(e)[:300]), flush=True)


main()
