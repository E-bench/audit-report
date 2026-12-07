#!/usr/bin/env python3
"""Seed corpora of the macs3-pr756 target.

  make_data.py <dfz_tool> <data dir> <seeds dir>     (DFZ_CFG must point at the target's harness.cfg)

  <seeds>/reads/   hand-made inputs of the structured surface: the default case of every subcommand and format, and
                   one seed per option, genome shape, sample shape and unusual record (byte layout: adapter.cpp)
  <seeds>/text/    the text alignment files of the reads seeds, as inputs of the raw `text` surface
  <seeds>/bam/     the BAM streams (uncompressed) of the reads seeds, as inputs of the raw `bam` surface
  <seeds>/api/     inputs of the `api` surface: for every operation of the driver, cases from fixed random bytes that start with it
  <data>/api_driver.py  the driver of the `api` surface
"""
import gzip, os, random, shutil, subprocess, sys

H = {k: i for i, k in enumerate(("CMD FORMAT GENOME DEPTH PEAKS FRAG READ DUP CONTROL OPT1 OPT2 OPT3 OPT4 OPT5 OPT6 OPT7 "
                                 "BAM TEXT R1 R2 SEED0 SEED1 SEED2 SEED3").split())}
CMDS = {"callpeak": 0, "filterdup": 1, "pileup": 2, "predictd": 3, "randsample": 4, "refinepeak": 5}
FMT = {"BED": 0, "BAM": 1, "BAMPE": 2, "BEDPE": 3, "SAM": 4, "FRAG": 5, "BOWTIE": 6, "ELAND": 7, "ELANDMULTI": 8, "ELANDEXPORT": 9}
TEXT_FMT = {"BED": 0, "BEDPE": 3, "SAM": 4, "FRAG": 5, "BOWTIE": 6, "ELAND": 7, "ELANDMULTI": 8, "ELANDEXPORT": 9}


def case(seed=1, extras=(), **kv):
    h = bytearray(len(H))
    h[H["SEED0"]] = seed & 255
    h[H["SEED1"]] = seed >> 8 & 255
    for k, v in kv.items():
        h[H[k]] = v
    out = bytes(h)
    for e in extras:
        out += bytes(list(e) + [0] * (8 - len(e)))
    return out


def reads_seeds():
    s = {}
    for cmd, c in CMDS.items():
        for fmt, f in FMT.items():
            s[f"{cmd}_{fmt}"] = case(CMD=c, FORMAT=f)
    # callpeak options, one at a time (nomodel where a model may not be built on a small sample)
    for b, name in enumerate(["nomodel", "broad", "summits", "bdg", "spmr", "nolambda", "fixbimodal", "cutoffanalysis"]):
        v = 1 << b
        if name == "spmr":
            v |= 8
        s[f"callpeak_{name}"] = case(OPT1=v)
        s[f"callpeak_{name}_BAMPE"] = case(FORMAT=FMT["BAMPE"], OPT1=v)
        s[f"callpeak_{name}_FRAG"] = case(FORMAT=FMT["FRAG"], OPT1=v | 1)
    for k in range(1, 4):
        s[f"keepdup{k}"] = case(OPT2=k)
        s[f"control{k}"] = case(CONTROL=k)
        s[f"control{k}_BAMPE"] = case(FORMAT=FMT["BAMPE"], CONTROL=k | 4)
        s[f"control{k}_FRAG"] = case(FORMAT=FMT["FRAG"], CONTROL=k, OPT1=1)
        s[f"cpus{k}"] = case(CMD=k << 4)
        s[f"cpus{k}_BAMPE_control"] = case(CMD=k << 4, FORMAT=FMT["BAMPE"], CONTROL=1)
        s[f"cpus{k}_FRAG"] = case(CMD=k << 4, FORMAT=FMT["FRAG"], OPT1=1)
        s[f"gsize{k}"] = case(OPT3=k << 6)
        s[f"fecut{k}"] = case(OPT4=k << 6)
        s[f"bw{k}"] = case(OPT5=k)
        s[f"dmin{k}"] = case(OPT5=k << 2)
        s[f"broadcut{k}"] = case(OPT1=2, OPT6=k)
        s[f"buffer{k}"] = case(OPT6=k << 2)
        s[f"maxcount{k}"] = case(FORMAT=FMT["FRAG"], OPT1=1, OPT7=k)
        s[f"pileup_maxcount{k}"] = case(CMD=CMDS["pileup"], FORMAT=FMT["FRAG"], OPT7=k)
        s[f"dup{k}"] = case(DUP=k)
        s[f"blocks{k}"] = case(FORMAT=FMT["BAM"] | k << 6)
        s[f"blocks{k}_BAMPE"] = case(FORMAT=FMT["BAMPE"] | k << 6)
    for k in range(1, 8):
        s[f"cutoff{k}"] = case(OPT2=k << 2)
        s[f"extsize{k}"] = case(OPT1=1, OPT3=k)
        s[f"shift{k}"] = case(OPT1=1, OPT3=k << 3)
        s[f"local{k}"] = case(OPT4=k)
        s[f"gaplen{k}"] = case(OPT4=k << 3)
        s[f"mfold{k}"] = case(OPT5=k << 4)
        s[f"depth{k}"] = case(DEPTH=k)
        s[f"fraglen{k}"] = case(FRAG=k)
        s[f"readlen{k}"] = case(READ=k)
        s[f"fragcount{k}"] = case(FORMAT=FMT["FRAG"], OPT1=1, DUP=k << 4)
        s[f"randsample{k}"] = case(CMD=CMDS["randsample"], OPT7=k << 3)
        s[f"refinepeak{k}"] = case(CMD=CMDS["refinepeak"], OPT7=k << 3)
    for k in range(1, 16):
        s[f"peaks{k}"] = case(PEAKS=k)
    for k in range(1, 4):
        s[f"peakw{k}"] = case(PEAKS=k << 4)
        s[f"place{k}"] = case(PEAKS=k << 6)
        s[f"inpeak{k}"] = case(DEPTH=k << 3)
        s[f"fragsd{k}"] = case(FRAG=k << 3)
        s[f"chroms{k}"] = case(GENOME=k)
        s[f"chromlen{k}"] = case(GENOME=k << 2 | 1)
        s[f"names{k}"] = case(GENOME=k << 4 | 3)
    s["unsorted"] = case(GENOME=0x40 | 1)
    s["unsorted_BAMPE"] = case(GENOME=0x40 | 1, FORMAT=FMT["BAMPE"])
    s["emptychrom"] = case(GENOME=0x80 | 2)
    s["plus_only"] = case(DUP=4)
    s["minus_only"] = case(DUP=8)
    s["varlen"] = case(READ=8)
    s["control_names"] = case(CONTROL=1 | 8)
    s["two_files"] = case(CMD=8)
    s["two_files_BAMPE"] = case(CMD=8, FORMAT=FMT["BAMPE"])
    s["scale_large"] = case(CONTROL=2, OPT2=32)
    s["downsample"] = case(CONTROL=2, OPT2=64)
    s["trackline"] = case(OPT1=8, OPT2=128)
    s["tagsize"] = case(OPT5=0x80)
    s["tolarge"] = case(CONTROL=3, OPT6=16)
    s["ratio"] = case(CONTROL=1, OPT6=32)
    s["barcodes"] = case(FORMAT=FMT["FRAG"], OPT1=1, OPT7=4)
    s["filterdup_dryrun"] = case(CMD=CMDS["filterdup"], OPT1=1)
    s["pileup_both"] = case(CMD=CMDS["pileup"], OPT1=1)
    for v, name in [(1, "mapq0"), (2, "secondary"), (4, "qcfail_dup"), (8, "cigars"), (16, "emptyheader"), (64, "unmapped"), (128, "noeof")]:
        s[f"bam_{name}"] = case(FORMAT=FMT["BAM"], BAM=v)
        s[f"bampe_{name}"] = case(FORMAT=FMT["BAMPE"], BAM=v)
        s[f"sam_{name}"] = case(FORMAT=FMT["SAM"], BAM=v)
    s["sam_nosq"] = case(FORMAT=FMT["SAM"], BAM=32)
    for v, name in [(1, "comments"), (2, "crlf"), (4, "emptylines"), (8, "extracols"), (16, "nofinalnewline")]:
        for fmt in ("BED", "BEDPE", "FRAG"):
            s[f"text_{name}_{fmt}"] = case(FORMAT=FMT[fmt], TEXT=v, OPT1=1 if fmt == "FRAG" else 0)
    for fmt in TEXT_FMT:
        s[f"gzip_{fmt}"] = case(FORMAT=FMT[fmt] | 16)
        s[f"auto_{fmt}"] = case(FORMAT=FMT[fmt] | 32)
    for fmt in ("BAM", "BAMPE"):
        s[f"auto_{fmt}"] = case(FORMAT=FMT[fmt] | 32)
    # combinations no seed had put together (coverage of the seeds: the code of pr756 they leave unreached)
    for k, cpus in ((2, 2), (3, 8)):
        for fmt in ("FRAG", "BED", "BEDPE"):
            for blk in (1, 2):   # BGZF-compressed text (TEXTBLOCK), read on threads by pr756
                s[f"bgzf{blk}_{fmt}_cpus{cpus}"] = case(CMD=k << 4, FORMAT=FMT[fmt] | 16 | blk << 6, OPT1=1 if fmt == "FRAG" else 0)
            s[f"pileup_bgzf_{fmt}_cpus{cpus}"] = case(CMD=CMDS["pileup"] | k << 4, FORMAT=FMT[fmt] | 16 | 1 << 6)
    for fmt in ("BAMPE", "BEDPE", "FRAG"):
        s[f"downsample_{fmt}"] = case(FORMAT=FMT[fmt], CONTROL=2, OPT2=64, OPT1=1)
    for fmt in ("BAM", "BEDPE", "FRAG"):
        s[f"two_files_{fmt}"] = case(CMD=8, FORMAT=FMT[fmt], OPT1=1 if fmt == "FRAG" else 0)
        s[f"two_files_{fmt}_filterdup"] = case(CMD=8 | CMDS["filterdup"], FORMAT=FMT[fmt])
        s[f"two_files_{fmt}_pileup"] = case(CMD=8 | CMDS["pileup"], FORMAT=FMT[fmt])
    # 200,000 fragments (DEPTH 6): pr756's threaded fragment-file parser and its per-chromosome threads
    for k, cpus in ((2, 2), (3, 8)):
        s[f"big_bgzf_FRAG_cpus{cpus}"] = case(CMD=k << 4, FORMAT=FMT["FRAG"] | 16 | 1 << 6, OPT1=1, DEPTH=6)
        s[f"big_pileup_bgzf_FRAG_cpus{cpus}"] = case(CMD=CMDS["pileup"] | k << 4, FORMAT=FMT["FRAG"] | 16 | 1 << 6, DEPTH=6)
    for fmt in ("BED", "BAMPE", "BEDPE"):
        s[f"big_{fmt}_cpus8"] = case(CMD=3 << 4, FORMAT=FMT[fmt], DEPTH=6)
        s[f"big_{fmt}_cpus8_filterdup"] = case(CMD=CMDS["filterdup"] | 3 << 4, FORMAT=FMT[fmt], DEPTH=6)
    # callpeak options with a control (PeakDetect's control branch: each option had a seed only without one)
    for name, kv in (("nolambda", dict(OPT1=32)), ("trackline", dict(OPT1=8, OPT2=128)), ("summits", dict(OPT1=4)),
                     ("pvalue", dict(OPT2=2 << 2)), ("broad_pvalue", dict(OPT1=2, OPT2=2 << 2)), ("broad", dict(OPT1=2)),
                     ("broad_qvalue", dict(OPT1=2, OPT2=1 << 2)), ("summits_pvalue", dict(OPT1=4, OPT2=3 << 2)),
                     ("cutoffanalysis", dict(OPT1=128)), ("broad_cutoffanalysis", dict(OPT1=2 | 128))):
        s[f"control_{name}"] = case(CONTROL=1, **kv)
        k = dict(kv); k["OPT1"] = k.get("OPT1", 0) | 1
        s[f"control_{name}_BAMPE"] = case(FORMAT=FMT["BAMPE"], CONTROL=1, **kv)
        s[f"control_{name}_FRAG"] = case(FORMAT=FMT["FRAG"], CONTROL=1, **k)
    for fmt in ("BED", "FRAG", "BAM", "BAMPE"):   # zero padding after the compressed file
        s[f"zeropad_{fmt}"] = case(FORMAT=FMT[fmt] | (16 if fmt in ("BED", "FRAG") else 0), TEXT=32, OPT1=1 if fmt == "FRAG" else 0)
        s[f"zeropad_bgzf_{fmt}"] = case(CMD=3 << 4, FORMAT=FMT[fmt] | 16 | 1 << 6, TEXT=32, OPT1=1 if fmt == "FRAG" else 0) if fmt in ("BED", "FRAG") else s[f"zeropad_{fmt}"]
    s["summits_flat"] = case(OPT1=4 | 1, DEPTH=5, DUP=3)
    s["summits_flat_BAMPE"] = case(FORMAT=FMT["BAMPE"], OPT1=4 | 1, DEPTH=5, DUP=3)
    s["buffer_FRAG"] = case(FORMAT=FMT["FRAG"], OPT1=1, OPT6=3 << 2)
    s["buffer_BAMPE"] = case(FORMAT=FMT["BAMPE"], OPT6=3 << 2)
    # cell barcodes (H_TEXT bits 6-7: 16, 24, 8 bases): plain, with --barcodes, and in BGZF on 8 CPUs (pr756 parses
    # such a file in chunks on threads, comparing barcodes in words of 8 bytes), at the default and the large depth
    for k, blen in ((1, 16), (2, 24), (3, 8)):
        s[f"cellbc{blen}_FRAG"] = case(FORMAT=FMT["FRAG"], OPT1=1, TEXT=k << 6)
        s[f"cellbc{blen}_FRAG_barcodes"] = case(FORMAT=FMT["FRAG"], OPT1=1, OPT7=4, TEXT=k << 6)
        s[f"cellbc{blen}_bgzf_FRAG_cpus8"] = case(CMD=3 << 4, FORMAT=FMT["FRAG"] | 16 | 1 << 6, OPT1=1, TEXT=k << 6)
        s[f"big_cellbc{blen}_bgzf_FRAG_cpus8"] = case(CMD=3 << 4, FORMAT=FMT["FRAG"] | 16 | 1 << 6, OPT1=1, DEPTH=6, TEXT=k << 6)
    s["names2_FRAG"] = case(FORMAT=FMT["FRAG"], OPT1=1, GENOME=2 << 4 | 3)
    s["names2_FRAG_bgzf"] = case(CMD=3 << 4, FORMAT=FMT["FRAG"] | 16 | 1 << 6, OPT1=1, GENOME=2 << 4 | 3)
    # MACS3 rejects SAM reverse-strand reads in a and b alike (fixed in main, #800): plus-strand twins get past it
    for k, v in list(s.items()):
        if "SAM" in k or k.startswith("sam_"):
            b = bytearray(v)
            b[H["DUP"]] |= 4
            s[k + "_plus"] = bytes(b)
    # the sample shapes change what the model sees, and many leave too few paired peaks: each also with --nomodel,
    # so that the shape reaches peak calling
    for k, v in list(s.items()):
        if k.startswith(("depth", "peaks", "peakw", "place", "inpeak", "fragsd", "fraglen", "readlen", "chroms", "chromlen",
                         "names", "emptychrom", "plus_only", "minus_only", "varlen", "control_names", "gsize", "unsorted")):
            b = bytearray(v)
            b[H["OPT1"]] |= 1
            s[k + "_nomodel"] = bytes(b)
    # unusual single records (extras): kind, which record, parameters
    for kind in range(1, 8):
        s[f"extra{kind}"] = case(extras=[[kind, 3, 2, 1, 0, 9, 4, 1]])
        s[f"extra{kind}_BAMPE"] = case(FORMAT=FMT["BAMPE"], extras=[[kind, 3, 2, 1, 0, 9, 4, 1]])
        s[f"extra{kind}_FRAG"] = case(FORMAT=FMT["FRAG"], OPT1=1, extras=[[kind, 3, 7, 1, 0, 9, 4, 1]])
    return s


def main():
    tool, data, seeds = sys.argv[1:4]
    for d in (data, seeds):
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
    rs = reads_seeds()
    os.makedirs(os.path.join(seeds, "reads"))
    for name, b in rs.items():
        open(os.path.join(seeds, "reads", name), "wb").write(b)
    # raw surfaces: the files of some reads seeds (the default sample of each format, and the unusual shapes)
    env = dict(os.environ, DFZ_SURFACE="reads", DFZ_WORK=os.path.join(data, ".work"))
    tmp = os.path.join(data, ".decode")
    os.makedirs(os.path.join(seeds, "text"))
    os.makedirs(os.path.join(seeds, "bam"))
    for name in sorted(rs):
        if name.startswith(("refinepeak", "control", "two_files", "cpus", "gzip", "bgzf", "pileup_bgzf", "names2_FRAG_bgzf", "downsample_", "big_")) or "_bgzf_FRAG_cpus" in name:
            continue
        shutil.rmtree(tmp, ignore_errors=True)
        # a raw input is at most 64 KB: the default depth (8,000 fragments) becomes 150 fragments
        b = bytearray(rs[name])
        if b[H["DEPTH"]] & 7 == 0:
            b[H["DEPTH"]] |= 7
        small = os.path.join(data, ".small")
        open(small, "wb").write(bytes(b))
        if subprocess.run([tool, "decode", small, tmp], env=env, stdout=subprocess.DEVNULL).returncode:
            continue
        cmd = rs[name][H["CMD"]] & 7
        if cmd == 5:
            cmd = 0
        for f in sorted(os.listdir(tmp)):
            p = os.path.join(tmp, f)
            if not f.startswith("t"):
                continue
            body = open(p, "rb").read()
            if f.endswith(".bam"):
                try:
                    raw = gzip.decompress(body)
                except (OSError, EOFError):
                    continue
                pe = rs[name][H["FORMAT"]] & 15 in (2, 12)
                if len(raw) <= 60000:
                    open(os.path.join(seeds, "bam", name), "wb").write(bytes([cmd | (8 if pe else 0), 1 if pe else 0]) + raw)
            else:
                fmt = rs[name][H["FORMAT"]] & 15
                fmt = {10: 0, 13: 3, 14: 5, 15: 4}.get(fmt, fmt)
                if fmt in (1, 2):
                    continue
                if f.endswith(".gz"):
                    body = gzip.decompress(body)
                if len(body) <= 60000:
                    opt = 0
                    open(os.path.join(seeds, "text", name), "wb").write(bytes([cmd | fmt << 3, opt]) + body)
    # hand-made text seeds for parser paths no simulated file takes
    bed = "".join(f"chr1\t{1000 + 37 * i}\t{1050 + 37 * i}\tr{i}\t0\t{'+-'[i % 2]}\n" for i in range(200))
    for name, cmd, fmt, body in (("bed_strand_dot", 0, 0, bed + "chr1\t5000\t5050\tr\t0\t.\n" + bed),
                                 ("frag_right_le_left", 0, 5, "".join(f"chr1\t{1000 + 37 * i}\t{1200 + 37 * i}\tBC{i % 8}-1\t1\n" for i in range(200))
                                  + "chr1\t9000\t8900\tBC1-1\t1\n")):
        open(os.path.join(seeds, "text", name), "wb").write(bytes([cmd | fmt << 3, 0]) + body.encode())
    shutil.rmtree(tmp, ignore_errors=True)
    shutil.rmtree(os.path.join(data, ".work"), ignore_errors=True)
    os.remove(os.path.join(data, ".small"))
    # the api surface: the driver, and for each of its operations cases from fixed random bytes that start with it
    # on 1, 2 and 8 CPUs (byte 0)
    here = os.path.dirname(os.path.abspath(__file__))
    shutil.copy(os.path.join(here, "api_driver.py"), os.path.join(data, "api_driver.py"))
    os.makedirs(os.path.join(seeds, "api"))
    n_ops = 16
    for op in range(n_ops):
        for k in range(6):
            rnd = random.Random(op * 1000 + k)
            b = bytes([1 + k % 3, op] + [rnd.randrange(256) for _ in range(160)])
            open(os.path.join(seeds, "api", "op%02d_%d" % (op, k)), "wb").write(b)
    # cases of the shapes behind the API regressions reported for the pull request and of its new fast paths, found
    # by running random driver inputs on pre until the operation's arguments had that shape (a relative path built
    # after a change of directory, masked values, a uint8 array with an int32 one, filter_dup under a weak reference,
    # tied fragments, three extension lengths); each on 1 and on 8 CPUs
    for name, hx in (
            ("frag_relative_cwd", "0b6382f63d956d08e9b6571a2674b3657f33511e422e0242e096bfb70239832d7d158026ee639ada0594f2904cd4c49faee4e6a71915399bc996d8a9e8"),
            ("bam_relative_cwd", "0ce34f71c30b33b40d4e416e6ab381558aa546a8d7f30c7fd7797d9570795710c2b13da7429c0ca21c169534d6d092257fd27455977da97e1badb9d018"),
            ("naive_masked_pileup", "07129bf48f32c769558bb8443f2288a8a4fb3e600b44a23404bf7fff3e9f2f9db231e4b9ed042c0f82d214765574df4110837aaabb6f675582ba9c8494"),
            ("naive_masked_pileupv2", "07e9a4ca78660fcf9f8cac258dd6bb0a5b65ae87b3bf8af123ba3716d28610f4137de170b19f235142fbb5ba5f5b51cd430ba1e2bb3d41b6b9008025ae"),
            ("se_mixed_u1", "062a565e640a0acf3e6d0517021bc7f3d7de1d7ccee4e1f3b0c2f6fd0b89e7b2ff3e568f1c8776eade29d07fcfcb8acb2ce81843539bb3aaa8169b3a00"),
            ("pn_mixed_u1", "0627645297e3da80ea252f69900af5bee6a3fd38d20c76f99623e60cd07587fac5910995b6b5c4d31abb163860084db7ef3ce4b193f1a132bfcc98f256"),
            ("pe_filter_dup_weakref", "03ea1a3515b1f6d15284d9a7d5c45fcf5b6435b41cdf01e13e1790ca106d4ba9653da0a50e6985dc221829501dd6f54b4023d81448bfda8c85f620b2e2"),
            ("fw_filter_dup_weakref", "024cff0ad882159834c83d39e5ee429b8da42a0e3d56b319e30d3bdb6607996ae83da37c71b0835061c11bcc169e2377af7602d2a60b7d4811d89cf9cf"),
            ("pe2_ties", "04ce1117e2281f0672ba48644bb4743d61c53755f124ac3992e94fbd36961c867fa0da934a94c51527d605a42e63883432bdb64201278d33c8a8452bb5"),
            ("fw_pileup_max3", "0093b9be20824109db2262c631835d68fa7e6e0276a99b9e6f5d0981e897c654255166232e668e0344058e725527d43d2145cc2377b4c8caad096bd0b0")):
        for cpus in (1, 3):
            open(os.path.join(seeds, "api", "%s_cpus%d" % (name, (1, 1, 2, 8)[cpus])), "wb").write(bytes([cpus]) + bytes.fromhex(hx))
    for d in ("reads", "text", "bam", "api"):
        print(d, len(os.listdir(os.path.join(seeds, d))), "seeds")


main()
