# <launcher> --dfz-script check.py: a parser made with a relative path, then a change of directory, then the build.
# The directory the parser was made in has one file, the other a different file of the same name.
import gzip, os, struct, tempfile, zlib
from MACS3.IO.Parser import FragParser, BAMParser, BAMPEParser


def bgzf(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    z = c.compress(data) + c.flush()
    return (b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00" + struct.pack("<H", len(z) + 25) + z +
            struct.pack("<II", zlib.crc32(data) & 0xFFFFFFFF, len(data)) +
            bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))


def bam(chrom, pe, first):
    hdr = b"@HD\tVN:1.6\n"
    out = b"BAM\x01" + struct.pack("<i", len(hdr)) + hdr + struct.pack("<i", 1)
    out += struct.pack("<i", len(chrom) + 1) + chrom + b"\x00" + struct.pack("<i", 100000)
    for i in range(12):
        name, rl, pos = b"r%d\x00" % i, 50, first + 100 * i
        flag, mref, mpos, tlen = (99, 0, pos + 150, 200) if pe else (0, -1, -1, 0)
        core = struct.pack("<iiBBHHHiiii", 0, pos, len(name), 60, 4680, 1, flag, rl, mref, mpos, tlen)
        rec = core + name + struct.pack("<I", rl << 4) + b"\x11" * (rl // 2) + b"\x1e" * rl
        out += struct.pack("<i", len(rec)) + rec
    return bgzf(out)


def case(name, cls, content, build):
    d = tempfile.mkdtemp()
    a, b = os.path.join(d, "A"), os.path.join(d, "B")
    os.makedirs(a), os.makedirs(b)
    open(os.path.join(a, name), "wb").write(content(b"chrA", 1000))
    open(os.path.join(b, name), "wb").write(content(b"chrB", 5000))
    cwd = os.getcwd()
    try:
        os.chdir(a)
        p = cls(name)          # made in A
        os.chdir(b)
        t = build(p)           # built in B
    finally:
        os.chdir(cwd)
    t.finalize()
    c = sorted(t.get_chr_names())[0]
    first = t.locations[c][0] if cls is not BAMParser else t.get_locations_by_chr(c)[0][0]
    print("%s: chromosome %s, first record %s" % (cls.__name__, c, tuple(map(int, first)) if hasattr(first, "__len__") or
          getattr(first, "dtype", None) is not None and first.dtype.names else int(first)), flush=True)


# A: chromosome chrA, first record at 1000; B: chrB, first record at 5000
case("f.frag", FragParser, lambda c, f: b"%s\t%d\t%d\tBC1-1\t1\n" % (c, f, f + 100), lambda p: p.build_petrack())
case("t.bam", BAMParser, lambda c, f: bam(c, False, f), lambda p: p.build_fwtrack())
case("t.bam", BAMPEParser, lambda c, f: bam(c, True, f), lambda p: p.build_petrack())
