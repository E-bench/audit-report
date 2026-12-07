// Adapter of the macs3-pr756 target: turns fuzz bytes into a MACS3 test case (alignment files, a subcommand and its
// options) and makes the outputs of two MACS3 versions comparable. Everything specific to MACS3 is in this directory.
//
// Surfaces (DFZ_SURFACE):
//   reads   structured: a small genome, a simulated ChIP-seq sample (peaks over a background, fragments, duplicates),
//           optionally a control, written in one of MACS3's input formats; a subcommand and its options
//   text    the bytes are one text alignment file (BED, BEDPE, FRAG, SAM, BOWTIE, ELAND*): byte 0 the format and the
//           subcommand, byte 1 options; the rest is the file
//   bam     the bytes are an uncompressed BAM stream, wrapped into BGZF blocks here: byte 0 BAM or BAMPE and the
//           subcommand, byte 1 options and the block size; the rest is the stream
//
// Layout of a `reads` input (a zero byte always means "the default"):
//   header  24 bytes   H_*   command, format, genome, depth, peaks, fragments, reads, duplicates, control, options
//   extras   8 bytes each, up to 16   X_*   single unusual records or lines (flags, positions, CIGARs, comments)
#include "dfz.h"
#include "bam.h"
#include <cmath>
#include <zlib.h>

using namespace dfz;

namespace {
struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed * 0x9E3779B97F4A7C15ULL + 0x1234567) { next(); next(); }
    uint64_t next() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; }
    uint32_t below(uint32_t n) { return n ? (uint32_t)((next() >> 20) % n) : 0; }
    double unit() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    double normal() { double u = unit() + 1e-12, v = unit(); return sqrt(-2 * log(u)) * cos(6.283185307179586 * v); }
    char base() { return "ACGT"[next() >> 33 & 3]; }
};
string num(long v) { return std::to_string(v); }
string gz(const string &s) {
    z_stream z{};
    deflateInit2(&z, 6, Z_DEFLATED, 31, 8, Z_DEFAULT_STRATEGY);
    string out(deflateBound(&z, s.size()) + 32, '\0');
    z.next_in = (Bytef *)s.data();
    z.avail_in = s.size();
    z.next_out = (Bytef *)&out[0];
    z.avail_out = out.size();
    deflate(&z, Z_FINISH);
    out.resize(z.total_out);
    deflateEnd(&z);
    return out;
}

// ---------------------------------------------------------------- header fields of the `reads` surface
enum {
    H_CMD,      // bits 0-2 subcommand (CMDS); bit 3 a second treatment file (the reads split over two files);
                // bits 4-5 CPUs given to the programs (CPUS, launcher option --dfz-cpus)
    H_FORMAT,   // bits 0-3 format (FORMATS); bit 4 text formats gzip-compressed; bit 5 no -f (AUTO detection);
                // bits 6-7 BGZF block size of BAM files (BLOCK); for compressed text formats 0 plain gzip, else BGZF
                // with block size TEXTBLOCK (pr756 reads BGZF text on threads)
    H_GENOME,   // bits 0-1 chromosomes - 1; bits 2-3 chromosome size (CHROMLEN); bits 4-5 names (NAMES);
                // bit 6 records not sorted; bit 7 the last chromosome has no reads
    H_DEPTH,    // bits 0-2 fragments (DEPTH); bits 3-4 share of fragments in peaks (INPEAK)
    H_PEAKS,    // bits 0-3 peaks (PEAKS); bits 4-5 peak width (PEAKW); bits 6-7 where peaks lie (0 anywhere, 1 at
                // chromosome starts, 2 at chromosome ends, 3 clustered)
    H_FRAG,     // bits 0-2 fragment length (FRAGLEN); bits 3-4 its spread (FRAGSD)
    H_READ,     // bits 0-2 read length (READLEN); bit 3 lengths vary per read
    H_DUP,      // bits 0-1 duplicates (0 none, 1 10%, 2 40%, 3 a pile at one position); bit 2 plus strand only;
                // bit 3 minus strand only; bits 4-6 FRAG count field (0 = 1, else a value from COUNTS)
    H_CONTROL,  // bits 0-1 control (0 none, 1 same depth, 2 three times, 3 a third); bit 2 the control has peaks
                // too; bit 3 control names chromosomes the treatment does not have
    H_OPT1,     // callpeak: bit 0 --nomodel, 1 --broad, 2 --call-summits, 3 -B, 4 --SPMR, 5 --nolambda,
                // 6 --fix-bimodal, 7 --cutoff-analysis.  pileup: bit 0 -B.  filterdup: bit 0 --dry-run
    H_OPT2,     // bits 0-1 --keep-dup (KEEPDUP); bits 2-4 cutoff (CUTOFF); bit 5 --scale-to large; bit 6
                // --down-sample; bit 7 --trackline
    H_OPT3,     // bits 0-2 --extsize (EXTSIZE); bits 3-5 --shift (SHIFT); bits 6-7 -g (0 the genome's size, 1 hs,
                // 2 1000, 3 a tenth of the genome)
    H_OPT4,     // bits 0-2 --slocal/--llocal (LOCAL); bits 3-5 --max-gap/--min-length (GAPLEN); bits 6-7 --fe-cutoff
    H_OPT5,     // bits 0-1 --bw (BW); bits 2-3 --d-min (DMIN); bits 4-6 -m (MFOLD); bit 7 -s (tag size given)
    H_OPT6,     // bits 0-1 --broad-cutoff; bits 2-3 --buffer-size; bit 4 --to-large; bit 5 --ratio 0.5;
                // bits 6-7 --verbose (0 2, 1 0, 2 3, 3 1)
    H_OPT7,     // FRAG: bits 0-1 --max-count; bit 2 --barcodes (a subset); randsample: bits 3-5 -p/-n (SAMPLE);
                // refinepeak: bits 3-5 -c and -w (REFINE); bits 6-7 --seed (SEEDS)
    H_BAM,      // bit 0 mapping quality 0 on a tenth of the reads; bit 1 secondary/supplementary copies; bit 2
                // QC-fail/duplicate flags on some; bit 3 CIGARs with clips, insertions, deletions, skips; bit 4
                // an empty header text; bit 5 no @SQ lines in SAM; bit 6 unmapped reads; bit 7 no EOF block
    H_TEXT,     // bit 0 a comment and a track line first; bit 1 CRLF line ends; bit 2 empty lines; bit 3 extra
                // columns; bit 4 no final newline; bit 5 a compressed file (gzip, BGZF, BAM) padded with zero
                // bytes at its end (gzip readers skip them); bits 6-7 FRAG barcodes (BARCODE: BC<n>-1, or cell
                // barcodes of 16 bases as 10x writes them, of 24, of 8, each with -1)
    H_R1, H_R2, // reserved
    H_SEED0, H_SEED1, H_SEED2, H_SEED3,   // random stream of the simulation
    H_N
};
const char *CMDS[8] = {"callpeak", "filterdup", "pileup", "predictd", "randsample", "refinepeak", "callpeak", "callpeak"};
const int CPUS[4] = {0, 1, 2, 8};
enum Fmt { BED, BAM, BAMPE, BEDPE, SAM, FRAG, BOWTIE, ELAND, ELANDMULTI, ELANDEXPORT };
const Fmt FORMATS[16] = {BED, BAM, BAMPE, BEDPE, SAM, FRAG, BOWTIE, ELAND, ELANDMULTI, ELANDEXPORT, BED, BAM, BAMPE, BEDPE, FRAG, SAM};
const char *FMTNAME[10] = {"BED", "BAM", "BAMPE", "BEDPE", "SAM", "FRAG", "BOWTIE", "ELAND", "ELANDMULTI", "ELANDEXPORT"};
const char *FMTEXT[10] = {".bed", ".bam", ".bam", ".bedpe", ".sam", ".tsv", ".bowtie", ".txt", ".txt", ".txt"};
const size_t BLOCK[4] = {65280, 4096, 333, 60};
const size_t TEXTBLOCK[4] = {0, 65280, 4096, 333}; // 0: plain gzip
string compress(const string &s, int k) { return TEXTBLOCK[k] ? bam::bgzf(s, TEXTBLOCK[k], 6, true) : gz(s); }
// The default sample (all zero) is one that MACS3 builds its fragment-length model on: at least 100 peaks with, per
// strand, between 5 and 50 times the genome-wide density of tags in a window of 600 bases (PeakModel: min_tags,
// max_tags). That needs about 120 peaks with 60% of 8,000 fragments in them over 2 Mb.
const int CHROMLEN[4] = {2000000, 50000, 200000, 5000};
// 200,000: pr756 parses a BGZF fragment file on threads only when it inflates to more than one 4 MB window, and sorts
// and deduplicates a chromosome on threads only from 65,536 records (both seen on the coverage builds); about 2 s
const int DEPTH[8] = {8000, 400, 60, 2000, 0, 1, 200000, 150};
const double INPEAK[4] = {0.6, 0.1, 0.3, 0.0};
const int PEAKS[16] = {120, 1, 2, 3, 4, 8, 12, 16, 24, 32, 0, 6, 100, 250, 60, 40};
const int PEAKW[4] = {300, 100, 1000, 3000};
const int FRAGLEN[8] = {200, 150, 300, 80, 500, 1000, 50, 2000};
const double FRAGSD[4] = {0.2, 0.0, 0.5, 0.05};
const int READLEN[8] = {50, 36, 100, 150, 25, 75, 1, 300};
const int COUNTS[8] = {1, 2, 3, 5, 255, 256, 65535, 65536};
const char *KEEPDUP[4] = {nullptr, "auto", "all", "2"};
const char *CUTOFF[8][2] = {{nullptr, nullptr}, {"-q", "0.01"}, {"-p", "0.01"}, {"-p", "1e-5"}, {"-q", "0.5"}, {"-p", "0.1"}, {"-q", "1e-10"}, {"-p", "0.5"}};
const int EXTSIZE[8] = {0, 150, 1, 50, 500, 2000, 147, 73};
const int SHIFT[8] = {0, -75, 37, -100, 100, -36, 1, -1};
const int LOCAL[8][2] = {{0, 0}, {500, 5000}, {3000, 10000}, {1000, 1000}, {0, 0}, {200, 20000}, {1000, 500}, {10000, 100000}};  // 4: --nolambda-like zeros are not used; see below
const int GAPLEN[8][2] = {{0, 0}, {100, 0}, {0, 100}, {1, 1}, {1000, 500}, {50, 300}, {0, 2000}, {5000, 0}};
const char *FECUT[4] = {nullptr, "2", "0.5", "10"};
const int BW[4] = {0, 100, 50, 1000};
const int DMIN[4] = {0, 1, 100, 5};
const int MFOLD[8][2] = {{0, 0}, {2, 50}, {10, 30}, {1, 100}, {5, 5}, {3, 1000}, {50, 5}, {1, 2}};
const char *BROADCUT[4] = {nullptr, "0.05", "0.5", "1e-5"};
const char *BUFSIZE[4] = {nullptr, "1", "10", "1000"};
const char *VERBOSE[4] = {nullptr, "0", "3", "1"};
const char *SAMPLE[8][2] = {{"-p", "50"}, {"-p", "10"}, {"-p", "100"}, {"-n", "100"}, {"-n", "1"}, {"-p", "0.1"}, {"-n", "100000"}, {"-p", "99.9"}};
const char *REFINE[8][2] = {{nullptr, nullptr}, {"5", nullptr}, {nullptr, "50"}, {"1", "300"}, {"0.1", nullptr}, {nullptr, "1"}, {"20", "1000"}, {"0", nullptr}};
const char *SEEDS[4] = {"12345", "1", "0", "7"};

// The formats a subcommand accepts (its -f choices): FRAG only callpeak and pileup, the paired-end formats not
// refinepeak. Another format falls back to its nearest accepted one, so that no case ends at the option parser.
Fmt accepted(const string &cmd, Fmt f) {
    if (f == FRAG && cmd != "callpeak" && cmd != "pileup") f = BEDPE;
    if (cmd == "refinepeak") f = f == BAMPE ? BAM : (f == BEDPE || f == FRAG) ? BED : f;
    return f;
}
// one read or fragment of the simulation
struct Frag {
    int chrom;
    long beg, end;   // the fragment [beg, end)
    int strand;      // of the single-end read: 0 +, 1 -
    int rlen;        // read length
    int count = 1;   // FRAG count field
    int barcode = 0;
    int flag = 0;    // extra BAM flag bits (secondary, QC fail, duplicate, ...); 4: unmapped
    int mapq = 60;
    string cigar;    // "" = <rlen>M
};
struct Genome { vector<string> names; vector<long> lens; };

// ---------------------------------------------------------------- the simulation
struct Sim {
    const uint8_t *d;
    size_t n;
    uint8_t h[H_N] = {};
    Case &c;
    Genome g;
    Rng rng{1};
    vector<std::pair<int, long>> peaks;   // chromosome, centre
    vector<Frag> treat, ctrl;
    vector<vector<uint8_t>> extras;
    Fmt fmt = BED;
    Sim(const uint8_t *data, size_t size, Case &cs) : d(data), n(size), c(cs) {
        memcpy(h, d, std::min(n, (size_t)H_N));
        for (size_t at = H_N; at + 8 <= n && extras.size() < 16; at += 8) extras.emplace_back(d + at, d + at + 8);
        rng = Rng((uint64_t)h[H_SEED0] | (uint64_t)h[H_SEED1] << 8 | (uint64_t)h[H_SEED2] << 16 | (uint64_t)h[H_SEED3] << 24);
    }
    void genome() {
        int nc = 1 + (h[H_GENOME] & 3);
        long len = CHROMLEN[(h[H_GENOME] >> 2) & 3];
        int style = (h[H_GENOME] >> 4) & 3;
        for (int i = 0; i < nc; i++) {
            string name;
            if (style == 0) name = "chr" + num(i + 1);
            else if (style == 1) name = num(i + 1);
            else if (style == 2) name = i == 0 ? "chrX" : i == 1 ? "chrUn_JTFH01001998v1_decoy" : i == 2 ? "chrM" : "HLA-A*01:01:01:01";
            else name = "scaffold_" + num(1000 - i) + ".v" + num(i);
            g.names.push_back(name);
            g.lens.push_back(i == nc - 1 && nc > 1 ? len / 2 + 777 : len);   // the last one shorter, of odd length
        }
    }
    Frag fragment(Rng &r, bool inPeak, int chromsWithReads) {
        Frag f;
        long L = FRAGLEN[h[H_FRAG] & 7];
        double sd = FRAGSD[(h[H_FRAG] >> 3) & 3];
        L = std::max(1L, (long)std::lround(L * (1 + sd * r.normal())));
        if (inPeak && !peaks.empty()) {
            auto &p = peaks[r.below(peaks.size())];
            f.chrom = p.first;
            long w = PEAKW[(h[H_PEAKS] >> 4) & 3];
            f.beg = p.second + (long)std::lround(r.normal() * w / 3) - L / 2;
        } else {
            f.chrom = r.below(chromsWithReads);
            f.beg = (long)r.below((uint32_t)std::max(1L, g.lens[f.chrom])) - L / 2;
        }
        f.beg = std::max(0L, std::min(f.beg, g.lens[f.chrom] - 1));
        f.end = std::min(g.lens[f.chrom], f.beg + L);
        if (f.end <= f.beg) f.end = f.beg + 1;
        int rl = READLEN[h[H_READ] & 7];
        if (h[H_READ] & 8) rl = std::max(1, rl / 2 + (int)r.below(rl + 1));
        f.rlen = (int)std::min<long>(rl, f.end - f.beg);
        f.strand = (h[H_DUP] & 4) ? 0 : (h[H_DUP] & 8) ? 1 : (int)r.below(2);
        f.barcode = r.below(8);
        int cnt = (h[H_DUP] >> 4) & 7;
        f.count = cnt ? COUNTS[cnt] : 1;
        return f;
    }
    vector<Frag> sample(uint64_t seed, int depth, bool withPeaks) {
        Rng r(seed);
        vector<Frag> v;
        int chromsWithReads = (int)g.names.size() - ((h[H_GENOME] & 0x80) && g.names.size() > 1 ? 1 : 0);
        double share = withPeaks ? INPEAK[(h[H_DEPTH] >> 3) & 3] : 0.0;
        for (int i = 0; i < depth; i++) v.push_back(fragment(r, r.unit() < share, chromsWithReads));
        int dup = h[H_DUP] & 3;
        if (dup == 1 || dup == 2) {
            size_t k = v.size() * (dup == 1 ? 10 : 40) / 100;
            for (size_t i = 0; i < k && !v.empty(); i++) v.push_back(v[r.below(v.size())]);
        } else if (dup == 3 && !v.empty()) {
            for (int i = 0; i < 50; i++) v.push_back(v[0]);
        }
        // single unusual records of the BAM header byte
        for (size_t i = 0; i < v.size(); i++) {
            Frag &f = v[i];
            if ((h[H_BAM] & 1) && i % 10 == 3) f.mapq = 0;
            if ((h[H_BAM] & 4) && i % 13 == 5) f.flag |= (i % 2 ? 0x200 : 0x400);
            if ((h[H_BAM] & 8) && i % 7 == 2 && f.rlen > 8) {
                static const char *K[4] = {"3S%dM", "%dM2I3M", "4M1D%dM", "5M100N%dM"};
                int k = (int)(i / 7) % 4;
                int m = k == 0 ? f.rlen - 3 : k == 1 ? f.rlen - 5 : k == 2 ? f.rlen - 4 : f.rlen - 5;
                char b[40];
                snprintf(b, sizeof b, K[k], m);
                f.cigar = b;
            }
            if ((h[H_BAM] & 64) && i % 17 == 9) f.flag |= 4;
        }
        if (h[H_BAM] & 2)
            for (size_t i = 0, m = v.size(); i < m; i += 11) { Frag f = v[i]; f.flag |= (i % 22 ? 0x100 : 0x800); v.push_back(f); }
        // A sample's FRAG counts add up to at most 10^7 reads (README.md, "Valid inputs the generator does not
        // produce"): beyond that, pileups reach heights of 10^8 and more, on which every version spends minutes on
        // the p-score table, and past 2^31 they overflow the int they are cast to in all three
        const long cap = std::max<long>(1, 10000000L / std::max<long>(1, (long)v.size()));
        for (Frag &f : v) f.count = (int)std::min<long>(f.count, cap);
        return v;
    }
    void sortFrags(vector<Frag> &v) {
        if (h[H_GENOME] & 0x40) {   // not sorted: a fixed shuffle
            Rng r(0x5eed);
            for (size_t i = v.size(); i > 1; i--) std::swap(v[i - 1], v[r.below(i)]);
            return;
        }
        std::stable_sort(v.begin(), v.end(), [](const Frag &a, const Frag &b) { return a.chrom != b.chrom ? a.chrom < b.chrom : a.beg < b.beg; });
    }
    // ---- writers
    long readBeg(const Frag &f) const { return f.strand ? f.end - f.rlen : f.beg; }
    string seqOf(int len, Rng &r) const { string s(len, 'A'); for (char &ch : s) ch = r.base(); return s; }
    // the name of barcode n in the style of H_TEXT bits 6-7: BC<n>-1, or a cell barcode of 16, 24 or 8 bases (the
    // bases spell n; pr756 compares barcodes in words of 8 bytes, so the lengths fall on both sides of 8, 16, 24)
    string barcodeName(int n) const {
        static const int LEN[4] = {0, 16, 24, 8};
        int len = LEN[(h[H_TEXT] >> 6) & 3];
        if (!len) return "BC" + num(n) + "-1";
        string b(len, 'A');
        for (int i = 0; i < len; i++) b[len - 1 - i] = "ACGT"[(n >> (2 * (i % 16))) & 3 ^ (i / 16 % 4)];
        return b + "-1";
    }
    string lineEnd() const { return (h[H_TEXT] & 2) ? "\r\n" : "\n"; }
    string textHead() const {
        string s;
        if (h[H_TEXT] & 1) s += "# simulated" + lineEnd() + "track name=sim description=\"simulated reads\"" + lineEnd();
        return s;
    }
    string finishText(string s) const {
        if ((h[H_TEXT] & 16) && !s.empty()) {
            while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
        }
        return s;
    }
    string writeText(const vector<Frag> &v, Fmt f, const vector<string> &names) {
        Rng r(77);
        string s = textHead(), nl = lineEnd(), extra = (h[H_TEXT] & 8) ? "\textra\t1" : "";
        size_t i = 0;
        for (const Frag &x : v) {
            if (x.flag & 4) continue;
            if ((h[H_TEXT] & 4) && i++ % 50 == 7) s += nl;
            const string &cn = names[x.chrom];
            long rb = readBeg(x);
            string id = "r" + num((long)(&x - &v[0]));
            switch (f) {
            case BED: s += cn + "\t" + num(rb) + "\t" + num(rb + x.rlen) + "\t" + id + "\t" + num(x.mapq) + "\t" + (x.strand ? "-" : "+") + extra + nl; break;
            case BEDPE: s += cn + "\t" + num(x.beg) + "\t" + num(x.end) + extra + nl; break;
            case FRAG: s += cn + "\t" + num(x.beg) + "\t" + num(x.end) + "\t" + barcodeName(x.barcode) + "\t" + num(x.count) + extra + nl; break;
            case BOWTIE: s += id + "\t" + (x.strand ? "-" : "+") + "\t" + cn + "\t" + num(rb) + "\t" + seqOf(x.rlen, r) + "\t" + string(x.rlen, 'I') + "\t0" + nl; break;
            case ELAND: s += ">" + id + "\t" + seqOf(x.rlen, r) + "\tU0\t1\t0\t0\t" + cn + ".fa\t" + num(rb + 1) + "\t" + (x.strand ? "R" : "F") + "\t..\t\t" + nl; break;
            case ELANDMULTI: s += ">" + id + "\t" + seqOf(x.rlen, r) + "\t1:0:0\t" + cn + ".fa:" + num(rb + 1) + (x.strand ? "R" : "F") + "0" + nl; break;
            case ELANDEXPORT: s += "M1\t1\t1\t1\t" + num(x.beg) + "\t" + num(x.end) + "\t0\t1\t" + seqOf(x.rlen, r) + "\t" + string(x.rlen, 'h') + "\t" + cn + "\t\t" + num(rb + 1) + "\t" + (x.strand ? "R" : "F") + "\t" + num(x.rlen) + "\t60\t\t\t\t\t\tY" + nl; break;
            default: break;
            }
        }
        return finishText(s);
    }
    vector<bam::Rec> records(const vector<Frag> &v, bool paired, const vector<string> &) {
        vector<bam::Rec> out;
        Rng r(99);
        long k = 0;
        for (const Frag &x : v) {
            string id = "r" + num(k++);
            if (!paired) {
                bam::Rec b;
                b.name = id;
                b.flag = (x.strand ? 16 : 0) | (x.flag & ~4);
                if (x.flag & 4) { b.flag = 4; out.push_back(b); continue; }
                b.ref = x.chrom; b.pos = (int)readBeg(x); b.mapq = x.mapq;
                b.cigar = x.cigar.empty() ? num(x.rlen) + "M" : x.cigar;
                b.seq = seqOf(x.rlen, r); b.qual = string(x.rlen, 'I');
                out.push_back(b);
                continue;
            }
            bam::Rec m1, m2;
            m1.name = m2.name = id;
            long p1 = x.beg, p2 = x.end - x.rlen;
            int tl = (int)(x.end - x.beg);
            // m1: the left mate, forward; m2: the right mate, reverse. Which of them is read 1 follows the strand.
            m1.flag = 1 | 2 | 32 | (x.strand ? 128 : 64) | (x.flag & ~4);
            m2.flag = 1 | 2 | 16 | (x.strand ? 64 : 128) | (x.flag & ~4);
            m1.ref = m2.ref = m1.mref = m2.mref = x.chrom;
            m1.pos = (int)p1; m2.pos = (int)p2; m1.mpos = (int)p2; m2.mpos = (int)p1;
            m1.tlen = tl; m2.tlen = -tl;
            m1.mapq = m2.mapq = x.mapq;
            m1.cigar = m2.cigar = x.cigar.empty() ? num(x.rlen) + "M" : x.cigar;
            m1.seq = seqOf(x.rlen, r); m2.seq = seqOf(x.rlen, r);
            m1.qual = m2.qual = string(x.rlen, 'I');
            if (x.flag & 4) { m2.flag = 1 | 4 | 128 | 32; m2.cigar = ""; m2.tlen = 0; m1.flag = (m1.flag & ~2 & ~32) | 8; m1.tlen = 0; }
            out.push_back(m1);
            out.push_back(m2);
        }
        return out;
    }
    string writeSam(const vector<Frag> &v, const vector<string> &names, const vector<long> &lens) {
        string s = "@HD\tVN:1.6\tSO:" + string((h[H_GENOME] & 0x40) ? "unsorted" : "coordinate") + "\n";
        if (!(h[H_BAM] & 32))
            for (size_t i = 0; i < names.size(); i++) s += "@SQ\tSN:" + names[i] + "\tLN:" + num(lens[i]) + "\n";
        for (const bam::Rec &b : records(v, false, names)) {
            s += b.name + "\t" + num(b.flag) + "\t" + (b.ref < 0 ? "*" : names[b.ref]) + "\t" + num(b.pos + 1) + "\t" + num(b.mapq) + "\t" +
                 (b.cigar.empty() ? "*" : b.cigar) + "\t*\t0\t0\t" + (b.seq.empty() ? "*" : b.seq) + "\t" + (b.qual.empty() ? "*" : b.qual) + "\n";
        }
        return finishText(s);
    }
    string writeBam(const vector<Frag> &v, bool paired, const vector<string> &names, const vector<long> &lens) {
        vector<bam::Ref> refs;
        for (size_t i = 0; i < names.size(); i++) refs.push_back({names[i], (int)lens[i]});
        string text;
        if (!(h[H_BAM] & 16)) {
            text = "@HD\tVN:1.6\tSO:" + string((h[H_GENOME] & 0x40) ? "unsorted" : "coordinate") + "\n";
            for (auto &r : refs) text += "@SQ\tSN:" + r.name + "\tLN:" + num(r.len) + "\n";
        }
        string raw = bam::header(text, refs);
        for (const bam::Rec &b : records(v, paired, names)) raw += bam::record(b);
        return pad(bam::bgzf(raw, BLOCK[(h[H_FORMAT] >> 6) & 3], 6, !(h[H_BAM] & 128)));
    }
    string write(const vector<Frag> &v, const vector<string> &names, const vector<long> &lens) {
        if (fmt == BAM || fmt == BAMPE) return writeBam(v, fmt == BAMPE, names, lens);
        string s = fmt == SAM ? writeSam(v, names, lens) : writeText(v, fmt, names);
        return (h[H_FORMAT] & 16) ? pad(compress(s, (h[H_FORMAT] >> 6) & 3)) : s;
    }
    string pad(const string &z) {   // zero bytes after the last gzip member, as some tools write them
        return (h[H_TEXT] & 32) ? z + string(512, '\0') : z;
    }
    // ---- extras: single unusual records, appended to the treatment (X_KIND, then parameters)
    void applyExtras() {
        for (auto &x : extras) {
            if (treat.empty() && x[0] % 8 != 7) continue;
            Frag f = treat.empty() ? Frag{0, 0, 1, 0, 1} : treat[x[1] % treat.size()];
            long len = g.lens[f.chrom];
            switch (x[0] % 8) {
            case 0: break;                                                     // none
            case 1: f.beg = 0; f.end = std::min(len, (long)FRAGLEN[x[2] & 7]); f.rlen = (int)std::min<long>(f.rlen, f.end); f.strand = x[3] & 1; break;   // at the chromosome start
            case 2: f.end = len; f.beg = std::max(0L, len - FRAGLEN[x[2] & 7]); f.rlen = (int)std::min<long>(f.rlen, f.end - f.beg); f.strand = x[3] & 1; break;   // at its end
            case 3: f.end = f.beg + 1; f.rlen = 1; break;                       // a fragment of one base
            case 4: f.flag |= 4; break;                                          // unmapped
            case 5: f.mapq = x[2]; break;                                        // a chosen mapping quality
            case 6: f.count = COUNTS[x[2] & 7]; break;                           // a FRAG count
            case 7: f.chrom = (int)(x[2] % g.names.size()); f.beg = (long)((uint32_t)x[3] << 16 | x[4] << 8 | x[5]) % std::max(1L, g.lens[f.chrom]);
                    f.end = std::min(g.lens[f.chrom], f.beg + 1 + (x[6] << 2)); f.rlen = (int)std::max(1L, std::min<long>(f.end - f.beg, 50)); f.strand = x[7] & 1; break;   // anywhere
            }
            if (x[0] % 8) treat.push_back(f);
        }
    }
    void opt(const char *k, const string &v = "") { c.args.push_back(k); if (!v.empty()) c.args.push_back(v); }
    bool run() {
        if (n < H_N) return false;
        string cmd = CMDS[h[H_CMD] & 7];
        fmt = accepted(cmd, FORMATS[h[H_FORMAT] & 15]);
        genome();
        int np = PEAKS[h[H_PEAKS] & 15];
        int place = (h[H_PEAKS] >> 6) & 3;
        int chromsWithReads = (int)g.names.size() - ((h[H_GENOME] & 0x80) && g.names.size() > 1 ? 1 : 0);
        for (int i = 0; i < np; i++) {
            int ch = rng.below(chromsWithReads);
            long len = g.lens[ch], w = PEAKW[(h[H_PEAKS] >> 4) & 3];
            long at = place == 1 ? std::min(len - 1, w / 2 + i * 7) : place == 2 ? std::max(0L, len - 1 - w / 2 - i * 7)
                    : place == 3 ? std::min(len - 1, len / 3 + i * w / 2) : (long)rng.below((uint32_t)len);
            peaks.push_back({ch, at});
        }
        int depth = DEPTH[h[H_DEPTH] & 7];
        treat = sample(rng.next(), depth, true);
        applyExtras();
        sortFrags(treat);
        int cmode = h[H_CONTROL] & 3;
        bool control = cmode && cmd == "callpeak";
        if (control) {
            int cd = cmode == 1 ? depth : cmode == 2 ? depth * 3 : depth / 3;
            ctrl = sample(rng.next(), cd, h[H_CONTROL] & 4);
            sortFrags(ctrl);
        }
        // files
        string ext = FMTEXT[fmt] + string((h[H_FORMAT] & 16) && fmt != BAM && fmt != BAMPE ? ".gz" : "");
        vector<string> tfiles;
        if ((h[H_CMD] & 8) && treat.size() > 1) {
            vector<Frag> a(treat.begin(), treat.begin() + treat.size() / 2), b(treat.begin() + treat.size() / 2, treat.end());
            c.put("t1" + ext, write(a, g.names, g.lens));
            c.put("t2" + ext, write(b, g.names, g.lens));
            tfiles = {c.in + "/t1" + ext, c.in + "/t2" + ext};
            c.tags.insert("two-files");
        } else {
            c.put("t" + ext, write(treat, g.names, g.lens));
            tfiles = {c.in + "/t" + ext};
        }
        int cpus = CPUS[(h[H_CMD] >> 4) & 3];
        if (cpus) { c.args.push_back("--dfz-cpus"); c.args.push_back(num(cpus)); c.tags.insert("cpus" + num(cpus)); }
        c.args.push_back(cmd);
        c.tags.insert(cmd);
        c.tags.insert(FMTNAME[fmt]);
        bool tagsize = h[H_OPT5] & 0x80;
        int readlen = READLEN[h[H_READ] & 7];
        long gsum = 0;
        for (long l : g.lens) gsum += l;
        auto gsize = [&]() {
            int k = (h[H_OPT3] >> 6) & 3;
            opt("-g", k == 0 ? num(gsum) : k == 1 ? "hs" : k == 2 ? "1000" : num(std::max(1L, gsum / 10)));
            if (k) c.tags.insert("gsize" + num(k));
        };
        auto fmtopt = [&]() {
            if (h[H_FORMAT] & 32) c.tags.insert("auto-format");
            else opt("-f", FMTNAME[fmt]);
        };
        auto bufsize = [&]() { if (const char *b = BUFSIZE[(h[H_OPT6] >> 2) & 3]) { opt("--buffer-size", b); c.tags.insert("buffer"); } };
        auto verbose = [&]() { if (const char *v = VERBOSE[(h[H_OPT6] >> 6) & 3]) opt("--verbose", v); };
        auto model = [&]() {
            if (BW[h[H_OPT5] & 3]) opt("--bw", num(BW[h[H_OPT5] & 3]));
            if (DMIN[(h[H_OPT5] >> 2) & 3]) opt("--d-min", num(DMIN[(h[H_OPT5] >> 2) & 3]));
            int m = (h[H_OPT5] >> 4) & 7;
            if (m) { opt("-m", num(MFOLD[m][0])); c.args.push_back(num(MFOLD[m][1])); c.tags.insert("mfold"); }
        };
        auto fragopts = [&]() {
            if (fmt != FRAG) return;
            int mc = h[H_OPT7] & 3;
            if (mc) { opt("--max-count", num(mc)); c.tags.insert("max-count"); }
            if (h[H_OPT7] & 4) {
                string sel;
                for (int b : {0, 2, 3, 7}) sel += barcodeName(b) + "\n";
                c.put("barcodes.txt", sel); opt("--barcodes", c.in + "/barcodes.txt"); c.tags.insert("barcodes");
            }
            if ((h[H_TEXT] >> 6) & 3) c.tags.insert("cell-barcodes");
        };
        if (cmd == "callpeak") {
            opt("-t"); for (auto &f : tfiles) c.args.push_back(f);
            if (control) {
                vector<string> cnames = g.names;
                if (h[H_CONTROL] & 8) { cnames.back() = cnames.back() + "_other"; c.tags.insert("control-names"); }
                c.put("c" + ext, write(ctrl, cnames, g.lens));
                opt("-c", c.in + "/c" + ext);
                c.tags.insert("control");
            }
            fmtopt();
            gsize();
            if (tagsize) opt("-s", num(readlen));
            opt("-n", "r");
            opt("--outdir", "{out}");
            uint8_t o1 = h[H_OPT1], o2 = h[H_OPT2], o3 = h[H_OPT3], o4 = h[H_OPT4], o6 = h[H_OPT6];
            static const char *F1[8] = {"--nomodel", "--broad", "--call-summits", "-B", "--SPMR", "--nolambda", "--fix-bimodal", "--cutoff-analysis"};
            for (int b = 0; b < 8; b++) if (o1 >> b & 1) { opt(F1[b]); c.tags.insert(F1[b] + (F1[b][1] == '-' ? 2 : 1)); }
            if (const char *k = KEEPDUP[o2 & 3]) { opt("--keep-dup", k); c.tags.insert(string("keep-dup-") + k); }
            if (CUTOFF[(o2 >> 2) & 7][0]) { opt(CUTOFF[(o2 >> 2) & 7][0], CUTOFF[(o2 >> 2) & 7][1]); c.tags.insert(string("cutoff") + CUTOFF[(o2 >> 2) & 7][0]); }
            if (o2 & 32) { opt("--scale-to", "large"); c.tags.insert("scale-large"); }
            if (o2 & 64) { opt("--down-sample"); opt("--seed", SEEDS[(h[H_OPT7] >> 6) & 3]); c.tags.insert("down-sample"); }
            if (o2 & 128) opt("--trackline");
            if (EXTSIZE[o3 & 7]) opt("--extsize", num(EXTSIZE[o3 & 7]));
            if (SHIFT[(o3 >> 3) & 7]) { opt("--shift", num(SHIFT[(o3 >> 3) & 7])); c.tags.insert("shift"); }
            int lo = o4 & 7;
            if (lo) { opt("--slocal", num(LOCAL[lo][0])); opt("--llocal", num(LOCAL[lo][1])); c.tags.insert("local"); }
            int gl = (o4 >> 3) & 7;
            if (GAPLEN[gl][0]) opt("--max-gap", num(GAPLEN[gl][0]));
            if (GAPLEN[gl][1]) opt("--min-length", num(GAPLEN[gl][1]));
            if (const char *fe = FECUT[(o4 >> 6) & 3]) opt("--fe-cutoff", fe);
            model();
            if (const char *bc = BROADCUT[o6 & 3]) opt("--broad-cutoff", bc);
            bufsize();
            if (o6 & 16) { opt("--to-large"); c.tags.insert("to-large"); }
            if (o6 & 32) { opt("--ratio", "0.5"); c.tags.insert("ratio"); }
            verbose();
            fragopts();
            opt("--tempdir", "{out}");
        } else if (cmd == "filterdup") {
            opt("-i"); for (auto &f : tfiles) c.args.push_back(f);
            fmtopt(); gsize();
            if (tagsize) opt("-s", num(readlen));
            if (const char *k = KEEPDUP[h[H_OPT2] & 3]) { opt("--keep-dup", k); c.tags.insert(string("keep-dup-") + k); }
            if (CUTOFF[(h[H_OPT2] >> 2) & 7][0] && CUTOFF[(h[H_OPT2] >> 2) & 7][0][1] == 'p') opt("-p", CUTOFF[(h[H_OPT2] >> 2) & 7][1]);
            if (h[H_OPT1] & 1) { opt("--dry-run"); c.tags.insert("dry-run"); }
            bufsize(); verbose();
            opt("--outdir", "{out}"); opt("-o", "r.bed");
        } else if (cmd == "pileup") {
            opt("-i"); for (auto &f : tfiles) c.args.push_back(f);
            fmtopt();
            if (h[H_OPT1] & 1) { opt("-B"); c.tags.insert("both-direction"); }
            if (EXTSIZE[h[H_OPT3] & 7]) opt("--extsize", num(EXTSIZE[h[H_OPT3] & 7]));
            bufsize(); verbose(); fragopts();
            opt("--outdir", "{out}"); opt("-o", "r.bdg");
        } else if (cmd == "predictd") {
            opt("-i"); for (auto &f : tfiles) c.args.push_back(f);
            fmtopt(); gsize();
            if (tagsize) opt("-s", num(readlen));
            model(); bufsize(); verbose();
            opt("--outdir", "{out}"); opt("--rfile", "r_model.r");
        } else if (cmd == "randsample") {
            opt("-i"); for (auto &f : tfiles) c.args.push_back(f);
            fmtopt();
            if (tagsize) opt("-s", num(readlen));
            int s = (h[H_OPT7] >> 3) & 7;
            opt(SAMPLE[s][0], SAMPLE[s][1]);
            opt("--seed", SEEDS[(h[H_OPT7] >> 6) & 3]);
            bufsize(); verbose();
            opt("--outdir", "{out}"); opt("-o", "r.bed");
        } else {   // refinepeak: the simulated peaks as the peak file
            string pk;
            for (size_t i = 0; i < peaks.size(); i++) {
                long w = PEAKW[(h[H_PEAKS] >> 4) & 3], b = std::max(0L, peaks[i].second - w), e = std::min(g.lens[peaks[i].first], peaks[i].second + w);
                pk += g.names[peaks[i].first] + "\t" + num(b) + "\t" + num(std::max(e, b + 1)) + "\tpeak" + num(i) + "\t" + num(10 * (long)i) + "\n";
            }
            c.put("peaks.bed", pk);
            opt("-b", c.in + "/peaks.bed");
            opt("-i"); for (auto &f : tfiles) c.args.push_back(f);
            fmtopt();
            int r = (h[H_OPT7] >> 3) & 7;
            if (REFINE[r][0]) opt("-c", REFINE[r][0]);
            if (REFINE[r][1]) opt("-w", REFINE[r][1]);
            bufsize(); verbose();
            opt("--outdir", "{out}"); opt("-o", "r_refine.bed");
        }
        c.note = cmd + " on " + FMTNAME[fmt] + ": " + num((long)g.names.size()) + " chromosomes, " + num((long)treat.size()) + " treatment records, " +
                 num((long)ctrl.size()) + " control records, " + num((long)peaks.size()) + " peaks";
        return true;
    }
};

// ---------------------------------------------------------------- raw surfaces
// byte 0: bits 0-2 the subcommand (CMDS), bits 3-6 the format (FORMATS for `text`, bit 3 BAMPE for `bam`), bit 7 no -f
// byte 1: bit 0 callpeak: build the model (without it --nomodel: a raw input is too small for one), pileup: -B;
//         bits 1-2 --keep-dup, bit 3 gzip (text), bits 4-5 BGZF block size (bam: BLOCK; gzip text: TEXTBLOCK), bit 6 no EOF
//         block (bam) or zero padding after the compressed file (gzip text)
//         block (bam), bit 7 --extsize 150
// Input constraints on the alignment records of a BAM stream (README.md, "Input constraints"): the first record that
// breaks one. truncated-bam-record: the stream ends inside a record's block_size field or inside the bytes that field
// declares. negative-bam-block-size: a record's block_size is negative. bam-record-shorter-than-core: a record's
// block_size is less than its 32 bytes of fixed fields. bam-fields-past-record: a record's read name and CIGAR end
// after its block_size. bam-tlen-int-min: a record's TLEN is -2^31, outside the range SAMv1 gives it. The header is walked as the programs walk it:
// they skip the text with seek(l_text + tell()), so a negative l_text moves back (not before the start), and a negative
// n_ref is no reference; OK when it cannot be walked (a negative l_name, a header past the end).
enum BamFraming { BAM_OK, BAM_TRUNCATED, BAM_NEGATIVE_SIZE, BAM_SHORT_RECORD, BAM_FIELDS_PAST_RECORD, BAM_TLEN_MIN, BAM_LARGE_COORDINATE };
BamFraming bamFraming(const string &s) {
    int64_t n = (int64_t)s.size(), o = 8;
    auto i32 = [&](int64_t at) { int32_t v; memcpy(&v, s.data() + at, 4); return (int64_t)v; };
    if (n < 8) return BAM_OK;
    o = std::max<int64_t>(o + i32(4), 0);
    if (o + 4 > n) return BAM_OK;
    int64_t nref = std::max<int64_t>(i32(o), 0); // the programs loop over range(n_ref): none when it is negative
    o += 4;
    for (int64_t k = 0; k < nref; k++) {
        if (o + 4 > n || i32(o) < 0) return BAM_OK;
        o += 4 + i32(o) + 4;
        if (o > n) return BAM_OK;
    }
    while (o < n) {
        if (n - o < 4) return BAM_TRUNCATED;
        int64_t bs = i32(o);
        if (bs < 0) return BAM_NEGATIVE_SIZE;
        if (o + 4 + bs > n) return BAM_TRUNCATED;
        if (bs < 32) return BAM_SHORT_RECORD;    // bam-record-shorter-than-core: the fixed fields are 32 bytes
        // bam-fields-past-record: the read name and the CIGAR (l_read_name at byte 8, n_cigar_op at 12 of the record)
        // lie within block_size
        if (32 + (uint8_t)s[o + 12] + 4 * (int64_t)((uint8_t)s[o + 16] | (uint8_t)s[o + 17] << 8) > bs)
            return BAM_FIELDS_PAST_RECORD;
        if (i32(o + 4 + 28) == INT32_MIN) return BAM_TLEN_MIN;   // bam-tlen-int-min: TLEN is -2^31
        // a range of the generator, not a constraint (README.md, "Valid inputs the generator does not produce"):
        // POS, MPOS, |TLEN| and the reference span of the CIGAR below 2^30
        {
            const int64_t lim = 1LL << 30;
            int64_t pos = i32(o + 4 + 4), mpos = i32(o + 4 + 24), tlen = i32(o + 4 + 28), span = 0;
            int64_t lrn = (uint8_t)s[o + 12], nc = (uint8_t)s[o + 16] | (uint8_t)s[o + 17] << 8;
            for (int64_t k = 0; k < nc; k++) {
                uint32_t c;
                memcpy(&c, s.data() + o + 4 + 32 + lrn + 4 * k, 4);
                if ((0x18D >> (c & 15)) & 1) span += c >> 4;   // M, D, N, =, X
            }
            if (pos >= lim || mpos >= lim || tlen >= lim || -tlen >= lim || span >= lim) return BAM_LARGE_COORDINATE;
        }
        o += 4 + bs;
    }
    return BAM_OK;
}

// Input constraint (README.md, "Input constraints", nonnumeric-fragment-coordinate): the start and end of every data
// line of a BEDPE or FRAG file are integers. pre takes the leading digits (atoi: "1203r1" is 1203); main rejects such
// a line since #815. Comment, track and browser lines and empty lines are not data lines.
bool fragmentCoordinatesNumeric(const string &body) {
    auto isInt = [](const string &x) {
        size_t i = (!x.empty() && x[0] == '-') ? 1 : 0;
        if (i >= x.size()) return false;
        for (; i < x.size(); i++) if (x[i] < '0' || x[i] > '9') return false;
        return true;
    };
    size_t at = 0;
    while (at < body.size()) {
        size_t nl = body.find('\n', at);
        if (nl == string::npos) nl = body.size();
        string line = body.substr(at, nl - at);
        at = nl + 1;
        while (!line.empty() && (line.back() == '\r' || line.back() == ' ')) line.pop_back();
        if (line.empty() || line[0] == '#' || line.compare(0, 5, "track") == 0 || line.compare(0, 7, "browser") == 0) continue;
        vector<string> f = split(line, '\t');
        if (f.size() >= 3 && (!isInt(f[1]) || !isInt(f[2]))) return false;
    }
    return true;
}

// A range of the generator (README.md, "Valid inputs the generator does not produce"): MACS3 keeps coordinates in
// C int and adds them (a position and a length, two ends for a midpoint); from 2^30 these sums overflow in all three
// versions. A text file is in range when every run of digits in it is below 2^30.
bool numbersBelow2_30(const string &body) {
    int64_t v = 0;
    bool in = false;
    for (char ch : body) {
        if (ch >= '0' && ch <= '9') {
            v = in ? std::min<int64_t>(v * 10 + (ch - '0'), 1LL << 40) : ch - '0';
            in = true;
            if (v >= (1LL << 30)) return false;
        } else in = false;
    }
    return true;
}

bool raw(const uint8_t *d, size_t n, Case &c) {
    if (n < 3) return false;
    string body((const char *)d + 2, n - 2);
    if (c.surface == "bam") {
        BamFraming fr = bamFraming(body);
        const char *key = fr == BAM_TRUNCATED ? "truncated_bam" : fr == BAM_NEGATIVE_SIZE ? "negative_bam_block_size"
                        : fr == BAM_SHORT_RECORD ? "bam_record_shorter_than_core"
                        : fr == BAM_FIELDS_PAST_RECORD ? "bam_fields_past_record"
                        : fr == BAM_TLEN_MIN ? "bam_tlen_int_min"
                        : fr == BAM_LARGE_COORDINATE ? "coordinates_from_2_30" : nullptr;
        if (key) {
            if (adapterOpt(key, "0") != "1") return false;
            c.tags.insert(fr == BAM_LARGE_COORDINATE ? "large-coordinate" : "invalid-bam-framing");
        }
    }
    string cmd = CMDS[d[0] & 7];
    if (cmd == "refinepeak") cmd = "callpeak";
    Fmt f = c.surface == "bam" ? ((d[0] & 8) ? BAMPE : BAM) : FORMATS[(d[0] >> 3) & 15];
    if (c.surface == "text" && (f == BAM || f == BAMPE)) f = f == BAM ? BED : BEDPE;
    f = accepted(cmd, f);
    if (c.surface == "text" && !numbersBelow2_30(body)) {
        if (adapterOpt("coordinates_from_2_30", "0") != "1") return false;
        c.tags.insert("large-coordinate");
    }
    if (c.surface == "text" && (f == FRAG || f == BEDPE) && !fragmentCoordinatesNumeric(body)) {
        if (adapterOpt("nonnumeric_fragment_coordinate", "0") != "1") return false;
        c.tags.insert("nonnumeric-coordinate");
    }
    string file;
    if (c.surface == "bam") { file = "t.bam"; c.put(file, bam::bgzf(body, BLOCK[(d[1] >> 4) & 3], 6, !(d[1] & 64))); }
    else {
        file = string("t") + FMTEXT[f] + ((d[1] & 8) ? ".gz" : "");
        string z = (d[1] & 8) ? compress(body, (d[1] >> 4) & 3) : body;
        if ((d[1] & 8) && (d[1] & 64)) z += string(512, '\0');   // zero padding after the last member
        c.put(file, z);
    }
    c.args.push_back(cmd);
    c.tags.insert(cmd);
    c.tags.insert(FMTNAME[f]);
    auto o = [&](const char *k, const string &v = "") { c.args.push_back(k); if (!v.empty()) c.args.push_back(v); };
    o(cmd == "callpeak" ? "-t" : "-i", c.in + "/" + file);
    if (d[0] & 0x80) c.tags.insert("auto-format"); else o("-f", FMTNAME[f]);
    const char *kd = KEEPDUP[(d[1] >> 1) & 3];
    if (cmd == "callpeak") {
        o("-g", "1e6"); o("-n", "r"); o("--outdir", "{out}"); o("--tempdir", "{out}");
        if (!(d[1] & 1)) o("--nomodel");
        else c.tags.insert("model");
        if (kd) o("--keep-dup", kd);
        if (d[1] & 128) o("--extsize", "150");
    } else if (cmd == "filterdup") {
        o("-g", "1e6"); if (kd) o("--keep-dup", kd); o("--outdir", "{out}"); o("-o", "r.bed");
    } else if (cmd == "pileup") {
        if (d[1] & 1) o("-B");
        if (d[1] & 128) o("--extsize", "150");
        o("--outdir", "{out}"); o("-o", "r.bdg");
    } else if (cmd == "predictd") {
        o("-g", "1e6"); o("-m", "2"); c.args.push_back("100"); o("--outdir", "{out}"); o("--rfile", "r_model.r");
    } else {
        o("-p", "50"); o("--seed", "12345"); o("--outdir", "{out}"); o("-o", "r.bed");
    }
    return true;
}
string outDir(const Case &c, int side) { return c.in.substr(0, c.in.size() - 3) + (side ? "/b" : "/a"); }
} // namespace

// The `api` surface: byte 0 picks the CPUs given to the programs (bits 0-1, CPUS), the rest is the input of the
// driver (api_driver.py in the data directory), which calls MACS3's Python API and prints the results.
bool api(const uint8_t *data, size_t size, Case &c) {
    if (size < 2) return false;
    int cpus = CPUS[data[0] & 3];
    if (cpus) { c.args.push_back("--dfz-cpus"); c.args.push_back(num(cpus)); c.tags.insert("cpus" + num(cpus)); }
    c.put("case.bin", string((const char *)data + 1, size - 1));
    for (const char *a : {"--dfz-script", "{data}/api_driver.py", "{in}/case.bin", "{out}"}) c.args.push_back(a);
    c.tags.insert("api");
    return true;
}

// The atoms of a difference in the driver's output: which operation and which of its items differ
// ("api:<operation>.<item>", the item's name up to its first space or parenthesis; "log" for MACS3's own messages),
// the first four in order (later ones tend to follow from them).
set<string> apiAtoms(const string &a, const string &b) {
    auto items = [](const string &s) {
        vector<std::pair<string, string>> r;   // (key, line)
        string op = "start", item = "start";
        size_t at = 0;
        while (at < s.size()) {
            size_t nl = s.find('\n', at);
            if (nl == string::npos) nl = s.size();
            string line = s.substr(at, nl - at);
            at = nl + 1;
            if (line.compare(0, 3, "op ") == 0) {
                size_t sp = line.find(' ', 3);
                op = sp == string::npos ? line.substr(3) : line.substr(sp + 1);
                item = "start";
                r.push_back({op + ".op", line});
            } else if (line.compare(0, 4, "    ") == 0) {
                r.push_back({op + "." + item + ".text", line});
            } else if (line.compare(0, 2, "  ") == 0 && line[2] != ' ') {
                size_t e = line.find_first_of(" (:", 2);
                item = line[2] == '(' ? "ended" : line.substr(2, (e == string::npos ? line.size() : e) - 2);
                r.push_back({op + "." + item, line});
            } else {
                r.push_back({op + ".log", line});
            }
        }
        return r;
    };
    auto ia = items(a), ib = items(b);
    set<string> out;
    size_t n = std::max(ia.size(), ib.size());
    for (size_t i = 0; i < n && out.size() < 4; i++) {
        if (i >= ia.size() || i >= ib.size()) { out.insert("api:" + (i < ia.size() ? ia[i].first : ib[i].first) + ":only_one"); break; }
        if (ia[i].second == ib[i].second) continue;
        out.insert("api:" + ia[i].first);
        if (ia[i].first != ib[i].first) break;   // the two outputs went different ways: what follows is not aligned
    }
    return out;
}

bool dfz_decode(const uint8_t *data, size_t size, Case &c) {
    if (c.surface == "reads") return Sim(data, size, c).run();
    if (c.surface == "api") return api(data, size, c);
    return raw(data, size, c);
}

// A BAM stream whose records break the constraints above, or a fragment file with a coordinate that is not an
// integer, is outside what the original defines (README.md, "Input constraints"): the outputs say nothing about the
// rewrite. A program dying from a signal still counts.
void dfz_compare(const Case &c, const Run &a, const Run &b, vector<Finding> &out) {
    auto died = [](const Run &r) { return r.cls.compare(0, 3, "sig") == 0; };
    if ((c.tags.count("invalid-bam-framing") || c.tags.count("nonnumeric-coordinate")) && !died(a) && !died(b)) out.clear();
    // the api surface: a difference in the driver's output is named by the operation and item that differ
    if (c.surface == "api") {
        for (Finding &f : out) {
            if (f.atoms.compare(0, 7, "stdout:") != 0) continue;
            string la, lb;
            if (!readFile(a.log, la) || !readFile(b.log, lb)) continue;
            dfz_normalize(c, "stdout", 0, la);
            dfz_normalize(c, "stdout", 1, lb);
            set<string> at = apiAtoms(la, lb);
            // exemption (README.md, "Exemptions"): pr756 grows a PETrack's arrays by copying them into new ones
            // (PETrackII.reserve, documented there), so an array a caller held before an append is no longer the
            // track's; pre resized it in place
            at.erase("api:parser_append.held");
            if (at.empty()) f.atoms.clear();
            else if (!at.empty()) f.atoms = joinAtoms(at);
        }
        out.erase(std::remove_if(out.begin(), out.end(), [](const Finding &f) { return f.atoms.empty(); }), out.end());
    }
}

// Outputs name the output directory of their own run (the xls header's command line, the log), which differs between
// the two sides by construction: it is written as {out}. The version that wrote a file (xls header, bedGraph track
// lines) is written as {version}: a and b are both 3.0.5, main is later. In the log, the time stamp and the memory
// figure of each line go (they depend on the moment and the machine), and so do the lines on how the work is scheduled
// that later versions print (threads available, process backend: the machine and the size of the work, not results).
bool dfz_normalize(const Case &c, const string &file, int side, string &content) {
    string o = outDir(c, side);
    string r = replaceAll(content, o, "{out}");
    static const std::regex version("MACS version [0-9][0-9A-Za-z.+-]*");
    r = std::regex_replace(r, version, "MACS version {version}");
    if (file == "stdout") {
        static const std::regex stamp("(^|\n)(\\w+) +@ \\d\\d \\w\\w\\w \\d{4} \\d\\d:\\d\\d:\\d\\d: (\\[ *\\d+ [KMGT]?B\\] )?");
        r = std::regex_replace(r, stamp, "$1$2 ");
        static const std::regex schedule("\\w+ (Execution: requested=|Peak process backend: ).*");
        string kept;
        size_t at = 0;
        while (at < r.size()) {
            size_t nl = r.find('\n', at);
            size_t end = nl == string::npos ? r.size() : nl + 1;
            string line = r.substr(at, end - at);
            if (!std::regex_match(line.substr(0, line.size() - (nl == string::npos ? 0 : 1)), schedule)) kept += line;
            at = end;
        }
        r = kept;
    }
    if (r == content) return false;
    content = r;
    return true;
}
