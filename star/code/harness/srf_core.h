// Differential test core: STAR vs rustar-aligner.
//
// One fuzz input is decoded into a test case, both programs are run on it as child processes, their outputs are
// normalised and compared, and every difference is reduced to a short signature (a set of "atoms").
// The core is engine independent: fuzz_entry.cpp exposes LLVMFuzzerTestOneInput and feeds the children's
// coverage maps back to whichever engine drives it; srf_tool.cpp replays, minimises and exports cases.
//
// Configuration comes from the environment (see Config).
#pragma once
#include <algorithm>
#include <cerrno>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <dirent.h>
#include <fcntl.h>
#include <fstream>
#include <map>
#include <set>
#include <spawn.h>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>
#ifdef __linux__
#include <sys/ipc.h>
#include <sys/shm.h>
#endif

extern char **environ;

namespace srf {
using std::map;
using std::set;
using std::string;
using std::vector;

struct ParamDef {
    const char *name;
    vector<const char *> values;
};
#include "params_table.inc"
static const size_t NPARAMS = sizeof(PARAMS) / sizeof(PARAMS[0]);

// ------------------------------------------------------------------ configuration
struct Config {
    string surface;      // align | solo | fastq | fasta | gtf
    string worlds;       // directory with w0, w1, ... (genome.fa, annotation.gtf, transcripts.tsv, star_idx, rustar_idx)
    string star, rustar; // binaries
    string work;         // scratch directory of this process (node local)
    string find;         // where divergent cases are stored ("" = do not store)
    size_t starMap = 0, rustarMap = 0; // coverage map sizes of the instrumented binaries (0 = not instrumented)
    int timeoutMs = 20000;
    int nWorlds = 0;
    int rawWorld = 1;    // world used by the raw-file surfaces
    int cap = 3;         // stored cases per signature
    bool verbose = false;
};
static string envs(const char *k, const char *d = "") { const char *v = getenv(k); return v ? v : d; }
static Config &cfg() {
    static Config c;
    static bool init = false;
    if (!init) {
        init = true;
        c.surface = envs("SRF_SURFACE", "align");
        c.worlds = envs("SRF_WORLDS");
        c.star = envs("SRF_STAR");
        c.rustar = envs("SRF_RUSTAR");
        c.work = envs("SRF_WORK", "/tmp/srf_work") + "/" + std::to_string(getpid());
        c.find = envs("SRF_FIND");
        c.starMap = strtoul(envs("SRF_STAR_MAP", "0").c_str(), 0, 10);
        c.rustarMap = strtoul(envs("SRF_RUSTAR_MAP", "0").c_str(), 0, 10);
        c.timeoutMs = atoi(envs("SRF_TIMEOUT_MS", "20000").c_str());
        c.rawWorld = atoi(envs("SRF_RAW_WORLD", "1").c_str());
        c.cap = atoi(envs("SRF_CAP", "3").c_str());
        c.verbose = !envs("SRF_VERBOSE").empty();
        struct stat st;
        while (stat((c.worlds + "/w" + std::to_string(c.nWorlds) + "/genome.fa").c_str(), &st) == 0) c.nWorlds++;
    }
    return c;
}

// ------------------------------------------------------------------ small utilities
static bool readFile(const string &p, string &out) {
    FILE *f = fopen(p.c_str(), "rb");
    if (!f) return false;
    out.clear();
    char buf[65536];
    size_t n;
    while ((n = fread(buf, 1, sizeof buf, f)) > 0) out.append(buf, n);
    fclose(f);
    return true;
}
static void writeFile(const string &p, const string &s) {
    FILE *f = fopen(p.c_str(), "wb");
    if (!f) return;
    fwrite(s.data(), 1, s.size(), f);
    fclose(f);
}
static vector<string> split(const string &s, char d) {
    vector<string> r;
    size_t a = 0;
    for (;;) {
        size_t b = s.find(d, a);
        if (b == string::npos) { r.push_back(s.substr(a)); break; }
        r.push_back(s.substr(a, b - a));
        a = b + 1;
    }
    return r;
}
static vector<string> lines(const string &s) {
    vector<string> r = split(s, '\n');
    if (!r.empty() && r.back().empty()) r.pop_back();
    return r;
}
static vector<string> words(const string &s) {
    vector<string> r;
    std::istringstream is(s);
    string w;
    while (is >> w) r.push_back(w);
    return r;
}
static void rmTree(const string &p) {
    DIR *d = opendir(p.c_str());
    if (!d) { unlink(p.c_str()); return; }
    while (dirent *e = readdir(d)) {
        if (!strcmp(e->d_name, ".") || !strcmp(e->d_name, "..")) continue;
        string q = p + "/" + e->d_name;
        struct stat st;
        if (lstat(q.c_str(), &st) == 0 && S_ISDIR(st.st_mode)) rmTree(q);
        else unlink(q.c_str());
    }
    closedir(d);
    rmdir(p.c_str());
}
static void mkdirs(const string &p) {
    for (size_t i = 1; i <= p.size(); i++)
        if (i == p.size() || p[i] == '/') mkdir(p.substr(0, i).c_str(), 0700);
}
static uint64_t fnv(const string &s, uint64_t h = 1469598103934665603ULL) {
    for (unsigned char c : s) { h ^= c; h *= 1099511628211ULL; }
    return h;
}
static string hex16(uint64_t h) {
    char b[17];
    snprintf(b, sizeof b, "%016llx", (unsigned long long)h);
    return b;
}
struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed * 0x9E3779B97F4A7C15ULL + 0x1234567) { next(); }
    uint64_t next() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; }
    char base() { return "ACGT"[next() >> 33 & 3]; }
};
static char comp(char c) {
    switch (c) { case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A'; default: return 'N'; }
}
static string revcomp(const string &s) {
    string r(s.rbegin(), s.rend());
    for (char &c : r) c = comp(c);
    return r;
}

// ------------------------------------------------------------------ worlds
struct World {
    bool ok = false, hasGtf = false;
    string dir;
    string G;                 // all chromosomes concatenated, upper case, non-ACGT -> N
    vector<size_t> chrStart;  // start of each chromosome in G, plus G.size() at the end
    vector<string> tr;        // spliced transcript sequences (genomic orientation)
};
static World &world(int i) {
    static map<int, World> cache;
    World &w = cache[i];
    if (w.ok) return w;
    w.dir = cfg().worlds + "/w" + std::to_string(i);
    string fa;
    if (!readFile(w.dir + "/genome.fa", fa)) return w;
    vector<string> names;
    for (const string &l : lines(fa)) {
        if (!l.empty() && l[0] == '>') { w.chrStart.push_back(w.G.size()); names.push_back(words(l.substr(1)).empty() ? "" : words(l.substr(1))[0]); continue; }
        for (char c : l) {
            c = toupper((unsigned char)c);
            if (c < 33) continue;
            w.G.push_back(c == 'A' || c == 'C' || c == 'G' || c == 'T' ? c : 'N');
        }
    }
    w.chrStart.push_back(w.G.size());
    struct stat st;
    w.hasGtf = stat((w.dir + "/annotation.gtf").c_str(), &st) == 0;
    string tt;
    if (readFile(w.dir + "/transcripts.tsv", tt))
        for (const string &l : lines(tt)) {
            vector<string> f = split(l, '\t');
            if (f.size() < 4) continue;
            size_t ci = std::find(names.begin(), names.end(), f[1]) - names.begin();
            if (ci >= names.size()) continue;
            string s;
            for (const string &ex : split(f[3], ',')) {
                size_t a, b;
                if (sscanf(ex.c_str(), "%zu-%zu", &a, &b) != 2 || a < 1 || b < a) continue;
                size_t off = w.chrStart[ci];
                if (off + b > w.chrStart[ci + 1]) continue;
                s += w.G.substr(off + a - 1, b - a + 1);
            }
            if (!s.empty()) w.tr.push_back(s);
        }
    w.ok = !w.G.empty();
    return w;
}

// ------------------------------------------------------------------ test case
struct Case {
    string surface;
    int world = 0;
    bool pe = false;
    vector<std::pair<string, string>> params; // name, value (may hold several words)
    string fq1, fq2;                          // align / fastq surfaces
    string raw;                               // raw-file surfaces: the fuzzed file
    int nReads = 0;
    string describe() const {
        string s = "surface=" + surface + " world=w" + std::to_string(world) + (pe ? " PE" : " SE") + " reads=" + std::to_string(nReads);
        for (auto &p : params) s += " --" + p.first + " " + p.second;
        return s;
    }
};

// Layout of an `align` input:
//   byte 0      world (mod number of worlds)
//   byte 1      bit0 paired-end, bit1 --quantMode GeneCounts (worlds with a GTF)
//   bytes 2-15  7 parameter slots (parameter index, value index); a slot is active when its index < NPARAMS
//   then        one 32-byte record per read (pair), at most MAXREADS
// Read record: 0 flags | 1-3 start | 4 length code | 5 mate-2 length code | 6 inner-distance code | 7 seed |
//              8-31 eight operations of 3 bytes (type, offset, argument)
static const size_t HDR = 16, REC = 32, MAXREADS = 12, NSLOT = 7;
static const int LEN_TAB[32] = {1, 5, 10, 12, 15, 18, 20, 22, 25, 30, 33, 36, 40, 45, 50, 51,
                                60, 70, 75, 76, 90, 100, 101, 110, 125, 150, 151, 175, 200, 250, 300, 320}; // a pair must stay below STAR's 650
static const int INNER_TAB[32] = {-400, -200, -150, -100, -75, -50, -30, -20, -10, -5, -2, -1, 0, 1, 2, 5,
                                  10, 20, 30, 50, 75, 100, 150, 200, 300, 400, 500, 750, 1000, 2000, 5000, 10000};
static const int INTRON_TAB[16] = {20, 21, 30, 50, 80, 100, 150, 200, 300, 500, 800, 1000, 2000, 3000, 5000, 10000};
enum Op { OP_NONE, OP_SUB, OP_INS, OP_DEL, OP_SPLICE, OP_JUMP, OP_N, OP_HEADJUNK, OP_TAILJUNK, OP_POLYA, OP_TRUNC, OP_LOWQ, OP_COUNT };

// Build the template of one read (or fragment) by walking the source string and applying the operations.
static string buildTemplate(const World &w, const unsigned char *r, int want, string *qualMask) {
    Rng rng(r[7] | (uint64_t)r[6] << 8 | (uint64_t)r[1] << 16);
    bool fromTr = (r[0] & 2) && !w.tr.empty();
    uint32_t pos = r[1] | r[2] << 8 | r[3] << 16;
    const string *S = &w.G;
    size_t cur, end; // walk [cur, end)
    if (fromTr) {
        S = &w.tr[pos % w.tr.size()];
        cur = (pos >> 8) % S->size();
        end = S->size();
    } else {
        cur = pos % S->size();
        size_t ci = std::upper_bound(w.chrStart.begin(), w.chrStart.end(), cur) - w.chrStart.begin();
        end = w.chrStart[ci]; // a read stops at the end of its chromosome
    }
    struct Ev { int off, type, arg; };
    vector<Ev> ev;
    int head = 0, tail = 0, polya = 0, lowq = -1;
    for (int k = 0; k < 8; k++) {
        const unsigned char *o = r + 8 + 3 * k;
        int t = o[0] % 16;
        if (t == OP_NONE || t >= OP_COUNT) continue;
        if (t == OP_TRUNC) { want = std::max(1, 1 + o[1] % std::max(1, want)); continue; }
        if (t == OP_HEADJUNK) { head = 1 + o[2] % 40; continue; }
        if (t == OP_TAILJUNK) { tail = 1 + o[2] % 40; continue; }
        if (t == OP_POLYA) { polya = 1 + o[2] % 60; continue; }
        if (t == OP_LOWQ) { lowq = o[1]; continue; }
        ev.push_back({o[1], t, o[2]});
    }
    for (auto &e : ev) e.off = e.off * want / 256;
    std::stable_sort(ev.begin(), ev.end(), [](const Ev &a, const Ev &b) { return a.off < b.off; });
    string out;
    size_t ei = 0;
    while ((int)out.size() < want) {
        bool consumed = false;
        while (ei < ev.size() && ev[ei].off <= (int)out.size() && !consumed) {
            const Ev &e = ev[ei];
            if (e.type == OP_SPLICE && (e.arg & 0x80) && !fromTr) {
                // motif-snapped intron: wait for a GT (or CT) donor, then extend to the next AG (or AC) acceptor
                const char *d = (e.arg & 0x40) ? "CT" : "GT", *a = (e.arg & 0x40) ? "AC" : "AG";
                if (cur + 2 <= end && (*S)[cur] == d[0] && (*S)[cur + 1] == d[1]) {
                    size_t len = INTRON_TAB[e.arg & 15];
                    while (cur + len <= end && !((*S)[cur + len - 2] == a[0] && (*S)[cur + len - 1] == a[1]) && len < 20000) len++;
                    if (cur + len <= end) cur += len;
                    ei++;
                } else if ((int)out.size() >= e.off + 64) ei++; // no donor nearby: give up
                else break;                                      // keep walking until a donor shows up
                continue;
            }
            ei++;
            switch (e.type) {
            case OP_SUB:
                if (cur < end) { char c = "ACGT"[e.arg & 3]; out.push_back(c == (*S)[cur] ? "ACGT"[(e.arg + 1) & 3] : c); cur++; consumed = true; }
                break;
            case OP_N:
                if (cur < end) { out.push_back('N'); cur++; consumed = true; }
                break;
            case OP_INS:
                for (int n = 1 + (e.arg & 7) + ((e.arg & 0x80) ? 12 : 0); n > 0 && (int)out.size() < want; n--) out.push_back(rng.base());
                break;
            case OP_DEL: cur += 1 + (e.arg & 15) + ((e.arg & 0x80) ? 20 : 0); break;
            case OP_SPLICE: cur += INTRON_TAB[e.arg & 15]; break;
            case OP_JUMP: cur = (cur + 1 + (rng.next() ^ (uint64_t)e.arg * 2654435761u)) % S->size(); break;
            }
        }
        if (consumed) continue;
        if ((int)out.size() >= want) break;
        if (cur >= end) break;
        out.push_back((*S)[cur++]);
    }
    if (out.empty()) out.push_back(rng.base());
    int L = out.size();
    for (int i = 0; i < head && i < L; i++) out[i] = rng.base();
    for (int i = 0; i < tail && i < L; i++) out[L - 1 - i] = rng.base();
    for (int i = 0; i < polya && i < L; i++) out[L - 1 - i] = 'A';
    if (qualMask) {
        qualMask->assign(L, 0);
        if (lowq >= 0) for (int i = lowq * L / 256; i < L && i < lowq * L / 256 + 12; i++) (*qualMask)[i] = 1;
    }
    return out;
}
static string qualString(const string &mask, int profile, Rng &rng, bool rev) {
    string q(mask.size(), 'I');
    for (size_t i = 0; i < q.size(); i++) {
        if (profile == 1) q[i] = '#';
        else if (profile == 2) q[i] = 33 + 2 + (rng.next() >> 40) % 39;
        else if (profile == 3) q[i] = 'F';
        if (mask[i]) q[i] = '#';
    }
    if (rev) std::reverse(q.begin(), q.end());
    return q;
}

static bool decodeAlign(const uint8_t *d, size_t n, Case &c) {
    const Config &C = cfg();
    if (n < HDR + REC || C.nWorlds == 0) return false;
    c.surface = "align";
    c.world = d[0] % C.nWorlds;
    const World &w = world(c.world);
    if (!w.ok) return false;
    c.pe = d[1] & 1;
    static const bool noParams = getenv("SRF_NOPARAMS") != nullptr; // default parameters only
    if ((d[1] & 2) && w.hasGtf && !noParams) c.params.push_back({"quantMode", "GeneCounts"});
    for (size_t s = 0; s < NSLOT; s++) {
        unsigned pid = d[2 + 2 * s], vid = d[3 + 2 * s];
        if (pid >= NPARAMS || noParams) continue;
        const ParamDef &p = PARAMS[pid];
        bool dup = false;
        for (auto &q : c.params) dup |= q.first == p.name;
        if (dup) continue;
        const char *v = p.values[vid % p.values.size()];
        if (v == string(p.values[0])) continue; // the default value: not a parameter change
        // STAR wants one value per mate for the clip parameters
        bool perMate = c.pe && !strncmp(p.name, "clip", 4);
        c.params.push_back({p.name, perMate ? string(v) + " " + v : string(v)});
    }
    size_t nr = std::min((n - HDR) / REC, MAXREADS);
    for (size_t i = 0; i < nr; i++) {
        const unsigned char *r = d + HDR + i * REC;
        Rng qr(r[7] * 131 + i);
        int prof = r[0] >> 2 & 3;
        bool rev = r[0] & 1;
        string name = "r" + std::to_string(i);
        if (!c.pe) {
            string mask, t = buildTemplate(w, r, LEN_TAB[r[4] & 31], &mask);
            if (rev) t = revcomp(t);
            c.fq1 += "@" + name + "\n" + t + "\n+\n" + qualString(mask, prof, qr, rev) + "\n";
        } else {
            int l1 = LEN_TAB[r[4] & 31], l2 = LEN_TAB[r[5] & 31];
            int frag = std::max(1, l1 + l2 + INNER_TAB[r[6] & 31]);
            string mask, t = buildTemplate(w, r, frag, &mask);
            if (rev) { t = revcomp(t); std::reverse(mask.begin(), mask.end()); }
            int L = t.size();
            l1 = std::min(l1, L);
            l2 = std::min(l2, L);
            string m1 = t.substr(0, l1), m2 = revcomp(t.substr(L - l2)), k2 = mask.substr(L - l2);
            c.fq1 += "@" + name + "\n" + m1 + "\n+\n" + qualString(mask.substr(0, l1), prof, qr, false) + "\n";
            c.fq2 += "@" + name + "\n" + m2 + "\n+\n" + qualString(k2, prof, qr, true) + "\n";
        }
        c.nReads++;
    }
    return c.nReads > 0;
}
// ---- STARsolo surface (CB_UMI_Simple): same record layout as `align`; the cDNA read is the single-end read, and
// the barcode read is built from bytes 5-7 of the record (whitelist entry, barcode mutation, UMI and UMI mutation).
static const ParamDef SOLO_PARAMS[] = {
    {"soloCBmatchWLtype", {"1MM_multi", "Exact", "1MM", "1MM_multi_pseudocounts", "1MM_multi_Nbase_pseudocounts"}},
    {"soloUMIdedup", {"1MM_All", "1MM_Directional_UMItools", "1MM_Directional", "Exact", "NoDedup", "1MM_CR"}},
    {"soloUMIfiltering", {"-", "MultiGeneUMI", "MultiGeneUMI_CR"}},
    {"soloStrand", {"Forward", "Reverse", "Unstranded"}},
    {"soloMultiMappers", {"Unique", "Uniform", "PropUnique", "EM", "Rescue"}},
    {"soloCellFilter", {"CellRanger2.2 3000 0.99 10", "None", "TopCells 3", "CellRanger2.2 5 0.99 10", "CellRanger2.2 3 0.5 2", "EmptyDrops_CR"}},
    {"soloUMIlen", {"10", "8", "9", "12", "11"}},
    {"soloBarcodeReadLength", {"1", "0"}},
    {"soloFeatures", {"Gene", "GeneFull", "Gene GeneFull", "SJ", "Gene Velocyto", "Gene SJ", "GeneFull_Ex50pAS", "GeneFull_ExonOverIntron"}},
    {"outFilterMultimapNmax", {"10", "1", "2", "20"}},
    {"outSAMmultNmax", {"-1", "1"}},
    {"clipAdapterType", {"Hamming", "None"}},
    {"soloCBlen", {"16", "15", "14"}},
};
static const size_t NSOLO = sizeof(SOLO_PARAMS) / sizeof(SOLO_PARAMS[0]);
static const vector<string> &whitelist() {
    static vector<string> wl;
    if (wl.empty()) { string t; if (readFile(cfg().worlds + "/whitelist.txt", t)) wl = lines(t); }
    return wl;
}
static bool decodeSolo(const uint8_t *d, size_t n, Case &c) {
    const Config &C = cfg();
    const vector<string> &wl = whitelist();
    if (n < HDR + REC || C.nWorlds == 0 || wl.empty()) return false;
    vector<int> gw;
    for (int i = 0; i < C.nWorlds; i++) if (world(i).hasGtf) gw.push_back(i);
    if (gw.empty()) return false;
    c.surface = "solo";
    c.world = gw[d[0] % gw.size()];
    const World &w = world(c.world);
    int umiLen = 10;
    for (size_t s = 0; s < NSLOT; s++) {
        unsigned pid = d[2 + 2 * s], vid = d[3 + 2 * s];
        if (pid >= 128 || getenv("SRF_NOPARAMS")) continue;
        const ParamDef &p = SOLO_PARAMS[pid % NSOLO];
        bool dup = false;
        for (auto &q : c.params) dup |= q.first == p.name;
        const char *v = p.values[vid % p.values.size()];
        if (dup || v == string(p.values[0])) continue;
        c.params.push_back({p.name, v});
        if (string(p.name) == "soloUMIlen") umiLen = atoi(v);
    }
    size_t nr = std::min((n - HDR) / REC, MAXREADS);
    for (size_t i = 0; i < nr; i++) {
        const unsigned char *r = d + HDR + i * REC;
        Rng qr(r[7] * 131 + i);
        bool rev = r[0] & 1;
        string name = "r" + std::to_string(i), mask, t = buildTemplate(w, r, LEN_TAB[r[4] & 31], &mask);
        if (rev) t = revcomp(t);
        c.fq1 += "@" + name + "\n" + t + "\n+\n" + qualString(mask, r[0] >> 2 & 3, qr, rev) + "\n";
        string cb = wl[r[5] % wl.size()];
        Rng br(r[5] * 7919 + r[6]);
        switch (r[6] >> 6) {
        case 1: { size_t p = (r[6] & 15) % cb.size(); char x = "ACGT"[r[6] >> 4 & 3]; cb[p] = x == cb[p] ? comp(x) : x; break; }
        case 2: cb[(r[6] & 15) % cb.size()] = 'N'; break;
        case 3: for (char &x : cb) x = br.base(); break;
        }
        // 16 base UMIs so that reads share molecules; bits 4-5 of byte 7 mutate the UMI
        Rng ur(1000 + (r[7] & 15));
        string umi;
        for (int k = 0; k < umiLen; k++) umi.push_back(ur.base());
        switch (r[7] >> 4 & 3) {
        case 1: { size_t p = (r[7] >> 6) * umiLen / 4; umi[p] = comp(umi[p]); break; }
        case 2: umi.assign(umiLen, "ACGT"[r[7] >> 6]); break;
        case 3: umi[(r[7] >> 6) * umiLen / 4] = 'N'; break;
        }
        string bc = cb + umi;
        c.fq2 += "@" + name + "\n" + bc + "\n+\n" + string(bc.size(), 'I') + "\n";
        c.nReads++;
    }
    return c.nReads > 0;
}
static bool decode(const uint8_t *d, size_t n, Case &c) {
    const string &s = cfg().surface;
    if (s == "align") return decodeAlign(d, n, c);
    if (s == "solo") return decodeSolo(d, n, c);
    if (n == 0 || n > 16384) return false;
    c.surface = s;
    c.world = cfg().rawWorld;
    c.raw.assign((const char *)d, n);
    return s == "fastq" || s == "fasta" || s == "gtf";
}

static string joinAtoms(const set<string> &a);
// What a structured input uses: world, layout, read source, length class and the kinds of operations present.
// Computed on minimised inputs, this says which input features a difference needs.
static string features(const uint8_t *d, size_t n, int only = -1) {   // only >= 0: that read record alone
    static const char *OPN[OP_COUNT] = {"", "SUB", "INS", "DEL", "SPLICE", "JUMP", "N", "HEADJUNK", "TAILJUNK", "POLYA", "TRUNC", "LOWQ"};
    const Config &C = cfg();
    if (n < HDR + REC || C.nWorlds == 0) return "";
    bool solo = C.surface == "solo", pe = !solo && (d[1] & 1);
    set<string> ops, src, len, inner;
    size_t nr = std::min((n - HDR) / REC, MAXREADS);
    for (size_t i = 0; i < nr; i++) {
        if (only >= 0 && (size_t)only != i) continue;
        const unsigned char *r = d + HDR + i * REC;
        src.insert((r[0] & 2) ? "tr" : "genome");
        int L = LEN_TAB[r[4] & 31];
        len.insert(L < 25 ? "short" : L > 200 ? "long" : "mid");
        if (pe) { int in = INNER_TAB[r[6] & 31]; inner.insert(in < 0 ? "overlap" : in > 1000 ? "far" : "near"); }
        for (int k = 0; k < 8; k++) {
            int t = r[8 + 3 * k] % 16;
            if (t == OP_NONE || t >= OP_COUNT) continue;
            string nm = OPN[t];
            if (t == OP_SPLICE && (r[8 + 3 * k + 2] & 0x80)) nm = "SPLICE_MOTIF";
            ops.insert(nm);
        }
    }
    int wi = d[0] % C.nWorlds;
    if (solo) { // the solo surface chooses among the worlds that have an annotation
        vector<int> gw;
        for (int i = 0; i < C.nWorlds; i++) if (world(i).hasGtf) gw.push_back(i);
        if (!gw.empty()) wi = gw[d[0] % gw.size()];
    }
    string s = "w" + std::to_string(wi) + " reads=" + std::to_string(only >= 0 ? 1 : nr) + " src=" + joinAtoms(src) + " len=" + joinAtoms(len);
    if (pe) s += " inner=" + joinAtoms(inner);
    return s + " ops=" + (ops.empty() ? "-" : joinAtoms(ops));
}

// ------------------------------------------------------------------ running one program
struct Run {
    string cls;                     // ok | err | sig<N> | timeout
    string msg;                     // normalised first error line (rustar: panic location or error text)
    vector<unsigned char> cov;      // coverage map of the child (empty when not instrumented)
};
struct ShmMap {
    int id = -1;
    unsigned char *p = nullptr;
    size_t size = 0;
    void ensure(size_t n) {
#ifdef __linux__
        if (p || !n) return;
        size = n;
        id = shmget(IPC_PRIVATE, n, IPC_CREAT | 0600);
        if (id < 0) return;
        void *a = shmat(id, nullptr, 0);
        // marked for removal at once: it lives while attached (Linux lets the child attach by id until then), so a
        // killed harness cannot leak a segment
        shmctl(id, IPC_RMID, nullptr);
        p = a == (void *)-1 ? nullptr : (unsigned char *)a;
#endif
    }
};
static string normMsg(string s) {
    // keep the template of the message only: quoted text, paths and numbers depend on the input.
    // Everything between the first and the last quote character is replaced by one '*'.
    size_t q1 = s.find_first_of("'\"`"), q2 = s.find_last_of("'\"`");
    if (q1 != string::npos) s = s.substr(0, q1) + "\x01" + (q2 > q1 ? s.substr(q2 + 1) : "");
    string r;
    for (size_t i = 0; i < s.size() && r.size() < 80; i++) {
        unsigned char c = s[i];
        if (c == 1) r += '*';
        else if (c == '/' && i + 1 < s.size() && (isalnum((unsigned char)s[i + 1]) || s[i + 1] == '_')) {
            while (i + 1 < s.size() && !isspace((unsigned char)s[i + 1])) i++;
            r += '*';
        } else if (isdigit(c)) { if (r.empty() || r.back() != '#') r += '#'; }
        else if (c < 32 || c > 126) { if (r.empty() || r.back() != '?') r += '?'; }
        else r += (char)c;
    }
    return r;
}
static Run runProg(const string &bin, const vector<string> &args, const string &outFile, ShmMap *shm) {
    Run r;
    vector<char *> argv;
    argv.push_back((char *)bin.c_str());
    for (auto &a : args) argv.push_back((char *)a.c_str());
    argv.push_back(nullptr);
    vector<string> envStore;
    for (char **e = environ; *e; e++) {
        if (!strncmp(*e, "__AFL_", 6) || !strncmp(*e, "AFL_", 4) || !strncmp(*e, "LD_PRELOAD=", 11) || !strncmp(*e, "ASAN_OPTIONS=", 13)) continue;
        envStore.push_back(*e);
    }
    if (shm && shm->p) {
        memset(shm->p, 0, shm->size);
        envStore.push_back("__AFL_SHM_ID=" + std::to_string(shm->id));
        envStore.push_back("AFL_MAP_SIZE=" + std::to_string(shm->size));
    }
    vector<char *> envp;
    for (auto &e : envStore) envp.push_back((char *)e.c_str());
    envp.push_back(nullptr);
    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    posix_spawn_file_actions_addopen(&fa, 0, "/dev/null", O_RDONLY, 0);
    posix_spawn_file_actions_addopen(&fa, 1, outFile.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
    posix_spawn_file_actions_adddup2(&fa, 1, 2);
    posix_spawn_file_actions_addclose(&fa, 198); // the fuzzer's fork-server pipes must not reach the child
    posix_spawn_file_actions_addclose(&fa, 199);
    pid_t pid;
    int rc = posix_spawn(&pid, bin.c_str(), &fa, nullptr, argv.data(), envp.data());
    posix_spawn_file_actions_destroy(&fa);
    if (rc != 0) { r.cls = "spawnfail"; return r; }
    int status = 0;
    struct timespec t0;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    for (;;) {
        pid_t w = waitpid(pid, &status, WNOHANG);
        if (w == pid) break;
        if (w < 0 && errno != EINTR) { r.cls = "waitfail"; return r; }
        struct timespec t1;
        clock_gettime(CLOCK_MONOTONIC, &t1);
        long ms = (t1.tv_sec - t0.tv_sec) * 1000 + (t1.tv_nsec - t0.tv_nsec) / 1000000;
        if (ms > cfg().timeoutMs) {
            kill(pid, SIGKILL);
            waitpid(pid, &status, 0);
            r.cls = "timeout";
            return r;
        }
        struct timespec ts = {0, ms < 50 ? 500000 : 2000000};
        nanosleep(&ts, nullptr);
    }
    if (WIFSIGNALED(status)) r.cls = "sig" + std::to_string(WTERMSIG(status));
    else r.cls = WEXITSTATUS(status) == 0 ? "ok" : "err";
    if (shm && shm->p) r.cov.assign(shm->p, shm->p + shm->size);
    if (cfg().verbose) {
        size_t nz = 0;
        for (unsigned char b : r.cov) nz += b != 0;
        fprintf(stderr, "srf: %s -> %s, coverage map %zu bytes, %zu non-zero\n", bin.c_str(), r.cls.c_str(), r.cov.size(), nz);
    }
    if (r.cls != "ok") {
        string o;
        readFile(outFile, o);
        // Only lines that START like an error report of the program count. Both programs echo input text in their
        // messages, and a fuzzer rewarded for new signatures learns to put "error" into its inputs.
        static const char *PFX[] = {"EXITING", "Fatal ", "FATAL", "BUG:", "Error:", "error:", "ERROR"};
        for (const string &l : lines(o)) {
            if (l.compare(0, 6, "thread") == 0) {
                size_t k = l.find("panicked at ");
                if (k != string::npos) {
                    string loc = l.substr(k + 12, l.find(':', l.find(':', k + 12) + 1) - k - 12);
                    bool ok = loc.compare(0, 4, "src/") == 0 || loc.compare(0, 1, "/") == 0;
                    for (char ch : loc) ok &= isalnum((unsigned char)ch) || strchr("/._-:", ch) != nullptr;
                    r.msg = ok ? "panic@" + loc : "panic";
                    break;
                }
            }
            bool hit = false;
            for (const char *p : PFX) hit |= l.compare(0, strlen(p), p) == 0;
            if (hit) { r.msg = normMsg(l); break; }
        }
    }
    return r;
}

// ------------------------------------------------------------------ comparison
struct Finding {
    string atoms;  // sorted, comma separated
    string detail; // one example, human readable
    int read = -1; // index of the read record the difference belongs to (SAM differences), else -1
};
struct Outcome {
    Run s, r;
    vector<Finding> findings;
    vector<string> cmdS, cmdR;
};
static string joinAtoms(const set<string> &a) {
    string s;
    for (auto &x : a) s += (s.empty() ? "" : ",") + x;
    return s;
}
struct SamRec {
    vector<string> f; // 11 mandatory fields
    vector<string> tags;
    string canon;
};
static void parseSam(const string &text, map<string, vector<SamRec>> &byRead, vector<string> &order, vector<string> &sq) {
    for (const string &l : lines(text)) {
        if (l.empty()) continue;
        if (l[0] == '@') { if (l.compare(0, 3, "@SQ") == 0) sq.push_back(l); continue; }
        vector<string> f = split(l, '\t');
        if (f.size() < 11) { byRead["<malformed>"].push_back(SamRec{{l}, {}, l}); continue; }
        SamRec r;
        r.f.assign(f.begin(), f.begin() + 11);
        r.tags.assign(f.begin() + 11, f.end());
        std::sort(r.tags.begin(), r.tags.end());
        for (int i = 1; i < 11; i++) r.canon += r.f[i] + "\t";
        for (auto &t : r.tags) r.canon += t + "\t";
        if (!byRead.count(f[0])) order.push_back(f[0]);
        byRead[f[0]].push_back(r);
    }
}
static const char *SAMF[11] = {"QNAME", "FLAG", "RNAME", "POS", "MAPQ", "CIGAR", "RNEXT", "PNEXT", "TLEN", "SEQ", "QUAL"};
static void compareSam(const string &a, const string &b, vector<Finding> &out) {
    map<string, vector<SamRec>> A, B;
    vector<string> oa, ob, sqa, sqb;
    parseSam(a, A, oa, sqa);
    parseSam(b, B, ob, sqb);
    if (sqa != sqb) out.push_back({"sam:@SQ", "STAR: " + (sqa.empty() ? "" : sqa[0]) + " | rustar: " + (sqb.empty() ? "" : sqb[0])});
    set<string> names;
    for (auto &x : A) names.insert(x.first);
    for (auto &x : B) names.insert(x.first);
    map<string, string> seen; // atoms -> detail (first read showing them)
    for (const string &q : names) {
        vector<SamRec> x = A[q], y = B[q];
        vector<string> cx, cy;
        for (auto &r : x) cx.push_back(r.canon);
        for (auto &r : y) cy.push_back(r.canon);
        set<string> at;
        if (cx == cy) continue;
        vector<string> sx = cx, sy = cy;
        std::sort(sx.begin(), sx.end());
        std::sort(sy.begin(), sy.end());
        if (sx == sy) at.insert("sam:order");
        else {
            auto mapped = [](const vector<SamRec> &v) { for (auto &r : v) if (r.f.size() == 11 && !(atoi(r.f[1].c_str()) & 4)) return true; return false; };
            bool mx = mapped(x), my = mapped(y);
            if (mx && !my) at.insert("sam:maponly_star");
            if (!mx && my) at.insert("sam:maponly_rustar");
            if (x.size() != y.size()) at.insert(x.empty() ? "sam:absent_star" : y.empty() ? "sam:absent_rustar" : "sam:nrec");
            if (mx == my && x.size() == y.size()) {
                auto key = [](const SamRec &r) {
                    int fl = r.f.size() == 11 ? atoi(r.f[1].c_str()) : 0;
                    char b[64];
                    snprintf(b, sizeof b, "%d|%d|", fl & 0xC0, fl & 0x900);
                    return string(b) + (r.f.size() == 11 ? r.f[2] + "|" + string(12 - std::min<size_t>(12, r.f[3].size()), '0') + r.f[3] + "|" + r.f[5] : "");
                };
                std::stable_sort(x.begin(), x.end(), [&](const SamRec &p, const SamRec &q2) { return key(p) < key(q2); });
                std::stable_sort(y.begin(), y.end(), [&](const SamRec &p, const SamRec &q2) { return key(p) < key(q2); });
                for (size_t i = 0; i < x.size(); i++) {
                    if (x[i].f.size() != 11 || y[i].f.size() != 11) { at.insert("sam:malformed"); continue; }
                    for (int k = 1; k < 11; k++)
                        if (x[i].f[k] != y[i].f[k]) {
                            if (k == 1) {
                                int d = atoi(x[i].f[1].c_str()) ^ atoi(y[i].f[1].c_str());
                                for (int bit = 0; bit < 12; bit++) if (d >> bit & 1) { char bb[32]; snprintf(bb, sizeof bb, "sam:FLAG0x%x", 1 << bit); at.insert(bb); }
                            } else at.insert(string("sam:") + SAMF[k]);
                        }
                    map<string, string> tx, ty;
                    auto tagName = [](const string &t) {
                        bool ok = t.size() >= 5 && isalpha((unsigned char)t[0]) && isalnum((unsigned char)t[1]) && t[2] == ':' && strchr("AifZHB", t[3]) && t[4] == ':';
                        return ok ? t.substr(0, 2) : string("??");
                    };
                    for (auto &t : x[i].tags) tx[tagName(t)] += t;
                    for (auto &t : y[i].tags) ty[tagName(t)] += t;
                    for (auto &t : tx) {
                        if (!ty.count(t.first)) at.insert("sam:tag-" + t.first + "_rustar");
                        else if (ty[t.first] != t.second) at.insert("sam:tag" + t.first);
                    }
                    for (auto &t : ty) if (!tx.count(t.first)) at.insert("sam:tag-" + t.first + "_star");
                }
            }
        }
        // two qualifiers, added to the field atoms (category() uses them, see there):
        //   sam:same_loci   both programs report the same set of (mate, chromosome, position, CIGAR)
        //   sam:halfmapped  a paired read for which either program reports a mate as unmapped
        {
            auto loci = [](const vector<SamRec> &v) {
                set<string> l;
                for (auto &r : v) if (r.f.size() == 11 && !(atoi(r.f[1].c_str()) & 4)) l.insert(std::to_string(atoi(r.f[1].c_str()) & 0xC0) + "|" + r.f[2] + "|" + r.f[3] + "|" + r.f[5]);
                return l;
            };
            set<string> lx = loci(A[q]), ly = loci(B[q]);
            if (!lx.empty() && lx == ly && !at.count("sam:order")) at.insert("sam:same_loci");
            bool half = false;
            for (auto *v : {&A[q], &B[q]}) for (auto &r : *v) if (r.f.size() == 11) { int fl = atoi(r.f[1].c_str()); half |= (fl & 1) && (fl & 8 || fl & 4); }
            if (half) at.insert("sam:halfmapped");
        }
        string key = joinAtoms(at);
        if (seen.count(key)) continue;
        string d = "read " + q + "\n";
        for (auto &r : A[q]) d += "  STAR   " + r.canon + "\n";
        for (auto &r : B[q]) d += "  rustar " + r.canon + "\n";
        seen[key] = d;
    }
    for (auto &s : seen) {
        Finding f{s.first, s.second};
        if (s.second.compare(0, 6, "read r") == 0) f.read = atoi(s.second.c_str() + 6);
        out.push_back(f);
    }
}
// generic line-set comparison of two text files; keyCols>0: lines are keyed by their first keyCols columns
static void compareTable(const string &tag, const string &a, const string &b, int keyCols, vector<Finding> &out, bool skipHash = true) {
    auto load = [&](const string &t, map<string, string> &m, vector<string> &all) {
        for (const string &l : lines(t)) {
            if (skipHash && !l.empty() && l[0] == '#') continue;
            all.push_back(l);
            vector<string> f = split(l, '\t');
            string k;
            for (int i = 0; i < keyCols && i < (int)f.size(); i++) k += f[i] + "\t";
            m[keyCols ? k : l] = l;
        }
    };
    map<string, string> A, B;
    vector<string> la, lb;
    load(a, A, la);
    load(b, B, lb);
    if (la == lb) return;
    set<string> at;
    string d;
    for (auto &x : A) {
        if (!B.count(x.first)) { at.insert(tag + ":only_star"); if (d.size() < 600) d += "  only STAR   " + x.second + "\n"; }
        else if (B[x.first] != x.second) {
            vector<string> f = split(x.second, '\t'), g = split(B[x.first], '\t');
            for (size_t i = 0; i < std::max(f.size(), g.size()); i++)
                if (i >= f.size() || i >= g.size() || f[i] != g[i]) at.insert(tag + ":col" + std::to_string(i + 1));
            if (d.size() < 600) d += "  STAR   " + x.second + "\n  rustar " + B[x.first] + "\n";
        }
    }
    for (auto &x : B) if (!A.count(x.first)) { at.insert(tag + ":only_rustar"); if (d.size() < 600) d += "  only rustar " + x.second + "\n"; }
    if (at.empty()) at.insert(tag + ":order");
    out.push_back({joinAtoms(at), d});
}
static void compareLog(const string &a, const string &b, vector<Finding> &out) {
    auto load = [](const string &t, map<string, string> &m) {
        for (const string &l : lines(t)) {
            size_t k = l.find('|');
            if (k == string::npos) continue;
            string key = l.substr(0, k), val = l.substr(k + 1);
            key.erase(0, key.find_first_not_of(" \t"));
            key.erase(key.find_last_not_of(" \t") + 1);
            val.erase(0, val.find_first_not_of(" \t"));
            if (key.find("Started") == 0 || key.find("Finished") == 0 || key.find("Mapping speed") == 0) continue;
            m[key] = val;
        }
    };
    map<string, string> A, B;
    load(a, A);
    load(b, B);
    set<string> at;
    string d;
    for (auto &x : A)
        if (!B.count(x.first) || B[x.first] != x.second) {
            string k = x.first;
            for (char &c : k) if (c == ' ' || c == ',') c = '_';
            at.insert("log:" + k);
            d += "  " + x.first + ": STAR " + x.second + " | rustar " + (B.count(x.first) ? B[x.first] : "<absent>") + "\n";
        }
    if (!at.empty()) out.push_back({joinAtoms(at), d});
}
static void compareBytes(const string &tag, const string &fa, const string &fb, vector<Finding> &out) {
    string a, b;
    bool ea = readFile(fa, a), eb = readFile(fb, b);
    if (!ea && !eb) return;
    if (ea != eb) { out.push_back({tag + (ea ? ":only_star" : ":only_rustar"), ""}); return; }
    if (a == b) return;
    size_t i = 0;
    while (i < a.size() && i < b.size() && a[i] == b[i]) i++;
    out.push_back({tag,
                   "  sizes " + std::to_string(a.size()) + " / " + std::to_string(b.size()) + ", first difference at byte " + std::to_string(i) + "\n"});
}

static void listTree(const string &root, const string &rel, vector<string> &out) {
    DIR *d = opendir((root + "/" + rel).c_str());
    if (!d) return;
    while (dirent *e = readdir(d)) {
        if (!strcmp(e->d_name, ".") || !strcmp(e->d_name, "..")) continue;
        string q = rel.empty() ? e->d_name : rel + "/" + e->d_name;
        struct stat st;
        if (stat((root + "/" + q).c_str(), &st) == 0 && S_ISDIR(st.st_mode)) listTree(root, q, out);
        else out.push_back(q);
    }
    closedir(d);
}
// Solo.out trees: one finding per case. Atoms are the differing files (with the kind of difference for tables);
// which keys of the statistics files differ is listed in the detail text only, to keep signatures few.
static void compareSoloTree(const string &a, const string &b, vector<Finding> &out) {
    vector<string> fa, fb;
    listTree(a, "", fa);
    listTree(b, "", fb);
    set<string> all(fa.begin(), fa.end());
    all.insert(fb.begin(), fb.end());
    set<string> at;
    string d;
    for (const string &f : all) {
        string x, y;
        bool ex = readFile(a + "/" + f, x), ey = readFile(b + "/" + f, y);
        if (ex != ey) { at.insert("solo:" + f + (ex ? ":only_star" : ":only_rustar")); continue; }
        if (x == y) continue;
        bool stats = f.size() > 6 && (f.compare(f.size() - 6, 6, ".stats") == 0 || f.compare(f.size() - 4, 4, ".csv") == 0);
        vector<string> lx = lines(x), ly = lines(y);
        if (stats) at.insert("solo:" + f);
        else {
            vector<string> sx = lx, sy = ly;
            std::sort(sx.begin(), sx.end());
            std::sort(sy.begin(), sy.end());
            at.insert("solo:" + f + (sx == sy ? ":order" : lx.size() != ly.size() ? ":nlines" : ":content"));
        }
        d += "  " + f + "\n";
        size_t shown = 0;
        for (size_t i = 0; i < std::max(lx.size(), ly.size()) && shown < 6; i++)
            if (i >= lx.size() || i >= ly.size() || lx[i] != ly[i]) { shown++; d += "    line " + std::to_string(i + 1) + ": STAR '" + (i < lx.size() ? lx[i] : "<none>") + "' | rustar '" + (i < ly.size() ? ly[i] : "<none>") + "'\n"; }
    }
    if (!at.empty()) out.push_back({joinAtoms(at), d});
}

// ------------------------------------------------------------------ run a case on both programs and compare
static ShmMap &shmS() { static ShmMap m; return m; }
static ShmMap &shmR() { static ShmMap m; return m; }

static void runCase(const Case &c, Outcome &o) {
    const Config &C = cfg();
    const string W = C.worlds + "/w" + std::to_string(c.world);
    rmTree(C.work);
    mkdirs(C.work + "/s");
    mkdirs(C.work + "/r");
    shmS().ensure(C.starMap);
    shmR().ensure(C.rustarMap);
    vector<string> common;
    bool gen = false;
    if (c.surface == "solo") {
        writeFile(C.work + "/cdna.fq", c.fq1);
        writeFile(C.work + "/barcode.fq", c.fq2);
        common = {"--runMode", "alignReads", "--runThreadN", "1", "--outSAMtype", "SAM", "--readFilesIn", C.work + "/cdna.fq", C.work + "/barcode.fq",
                  "--soloType", "CB_UMI_Simple", "--soloCBwhitelist", C.worlds + "/whitelist.txt"};
        for (auto &p : c.params) {
            common.push_back("--" + p.first);
            for (auto &v : words(p.second)) common.push_back(v);
        }
    } else if (c.surface == "align" || c.surface == "fastq") {
        if (c.surface == "align") {
            writeFile(C.work + "/reads_1.fq", c.fq1);
            if (c.pe) writeFile(C.work + "/reads_2.fq", c.fq2);
        } else writeFile(C.work + "/reads_1.fq", c.raw);
        common = {"--runMode", "alignReads", "--runThreadN", "1", "--outSAMtype", "SAM", "--readFilesIn", C.work + "/reads_1.fq"};
        if (c.pe) common.push_back(C.work + "/reads_2.fq");
        for (auto &p : c.params) {
            common.push_back("--" + p.first);
            for (auto &v : words(p.second)) common.push_back(v);
        }
    } else {
        gen = true;
        common = {"--runMode", "genomeGenerate", "--runThreadN", "1", "--genomeSAindexNbases", "4"};
        if (c.surface == "fasta") {
            writeFile(C.work + "/raw.fa", c.raw);
            common.insert(common.end(), {"--genomeFastaFiles", C.work + "/raw.fa"});
        } else {
            writeFile(C.work + "/raw.gtf", c.raw);
            common.insert(common.end(), {"--genomeFastaFiles", W + "/genome.fa", "--sjdbGTFfile", C.work + "/raw.gtf", "--sjdbOverhang", "49"});
        }
    }
    auto mk = [&](const string &side, const string &idx) {
        vector<string> a = common;
        if (gen) a.insert(a.end(), {"--genomeDir", C.work + "/" + side + "/idx", "--outFileNamePrefix", C.work + "/" + side + "/"});
        else a.insert(a.end(), {"--genomeDir", W + "/" + idx, "--outFileNamePrefix", C.work + "/" + side + "/"});
        return a;
    };
    o.cmdS = mk("s", "star_idx");
    o.cmdR = mk("r", "rustar_idx");
    if (gen) { mkdirs(C.work + "/s/idx"); mkdirs(C.work + "/r/idx"); }
    o.s = runProg(C.star, o.cmdS, C.work + "/s.out", &shmS());
    o.r = runProg(C.rustar, o.cmdR, C.work + "/r.out", &shmR());
    if (o.s.cls != o.r.cls) {
        // both failing in different ways (error vs signal) still counts; both plain errors do not
        string at = "exit:star=" + o.s.cls + ",rustar=" + o.r.cls;
        if (o.r.cls != "ok" && !o.r.msg.empty()) at += ",rmsg:" + o.r.msg;
        else if (o.s.cls != "ok" && !o.s.msg.empty()) at += ",smsg:" + o.s.msg;
        o.findings.push_back({at, "STAR: " + o.s.cls + " " + o.s.msg + "\nrustar: " + o.r.cls + " " + o.r.msg + "\n"});
        return;
    }
    if (o.s.cls != "ok") {
        if (o.r.msg.compare(0, 6, "panic@") == 0) o.findings.push_back({"exit:both=" + o.s.cls + ",rmsg:" + o.r.msg, "rustar panicked where STAR reports an error\n"});
        return;
    }
    auto rd = [&](const string &side, const string &f) { string t; readFile(C.work + "/" + side + "/" + f, t); return t; };
    if (c.surface == "solo") {
        compareSoloTree(C.work + "/s/Solo.out", C.work + "/r/Solo.out", o.findings);
    } else if (!gen) {
        size_t before = o.findings.size();
        compareSam(rd("s", "Aligned.out.sam"), rd("r", "Aligned.out.sam"), o.findings);
        bool samDiff = false;
        for (size_t i = before; i < o.findings.size(); i++) samDiff |= o.findings[i].atoms != "sam:order";
        compareTable("sj", rd("s", "SJ.out.tab"), rd("r", "SJ.out.tab"), 3, o.findings);
        if (!samDiff) compareLog(rd("s", "Log.final.out"), rd("r", "Log.final.out"), o.findings);
        compareTable("genecounts", rd("s", "ReadsPerGene.out.tab"), rd("r", "ReadsPerGene.out.tab"), 1, o.findings);
        compareTable("chimjunc", rd("s", "Chimeric.out.junction"), rd("r", "Chimeric.out.junction"), 0, o.findings);
        compareTable("unmapped1", rd("s", "Unmapped.out.mate1"), rd("r", "Unmapped.out.mate1"), 0, o.findings, false);
        compareTable("unmapped2", rd("s", "Unmapped.out.mate2"), rd("r", "Unmapped.out.mate2"), 0, o.findings, false);
    } else {
        static const char *files[] = {"chrName.txt", "chrLength.txt", "chrStart.txt", "chrNameLength.txt", "Genome", "SA", "SAindex",
                                      "sjdbList.out.tab", "sjdbList.fromGTF.out.tab", "sjdbInfo.txt", "exonInfo.tab", "transcriptInfo.tab",
                                      "geneInfo.tab", "exonGeTrInfo.tab"};
        vector<Finding> per;
        for (const char *f : files) compareBytes(string("idx:") + f, C.work + "/s/idx/" + f, C.work + "/r/idx/" + f, per);
        if (!per.empty()) {
            set<string> at;
            string d;
            for (auto &f : per) { at.insert(f.atoms); d += "  " + f.atoms + f.detail; if (f.detail.empty()) d += "\n"; }
            o.findings.push_back({joinAtoms(at), d});
        }
    }
}

// Coarse kind of a difference. Many atom sets are symptoms of one kind (a different alignment was chosen shows as
// any mix of POS / CIGAR / AS / NH ...); minimisation and grouping work on the kind, not on the exact atoms.
static string category(const string &atoms, bool refined = true) {
    vector<string> a0 = split(atoms, ','), a;
    bool sameLoci = false, half = false;
    for (auto &x : a0) {
        if (x == "sam:same_loci") sameLoci = true;
        else if (x == "sam:halfmapped") half = true;
        else a.push_back(x);
    }
    if (a.empty() || a[0].compare(0, 5, "exit:") == 0) return atoms;
    set<string> s(a.begin(), a.end());
    bool sam = false;
    for (auto &x : a) sam |= x.compare(0, 4, "sam:") == 0;
    if (sam) {
        // refined kinds separate two frequent situations from "a different alignment was chosen":
        // a pair where one mate is unmapped in either program, and identical loci with a different primary / order
        string pre = refined && half ? "SAM (one mate unmapped): " : "SAM: ";
        if (s.count("sam:maponly_star")) return pre + "mapped only by STAR";
        if (s.count("sam:maponly_rustar")) return pre + "mapped only by rustar";
        if (s.count("sam:nrec") || s.count("sam:absent_star") || s.count("sam:absent_rustar")) return pre + "number of records";
        if (s.size() == 1 && s.count("sam:order")) return pre + "record order";
        bool moved = s.count("sam:POS") || s.count("sam:CIGAR") || s.count("sam:RNAME");
        if (refined && sameLoci && (moved || s.count("sam:FLAG0x100") || s.count("sam:tagHI"))) return pre + "same loci, different primary or order";
        if (moved) return pre + "different alignment";
        set<string> f;
        for (auto &x : a) f.insert(x.compare(0, 8, "sam:FLAG") == 0 ? "FLAG" : x.substr(4));
        return pre + "same alignment, " + joinAtoms(f);
    }
    if (a[0].compare(0, 4, "log:") == 0) {
        // Log.final.out (only reported when the SAM records agree): families of lines instead of single lines
        set<string> f;
        for (auto &x : a) {
            if (x.find("unmapped") != string::npos || x.find("too_many_loci") != string::npos) f.insert("unmapped categories");
            else if (x.find("multiple_loci") != string::npos || x.find("Uniquely") != string::npos) f.insert("unique/multi counts");
            else if (x.find("splices") != string::npos) f.insert("splice counts");
            else if (x.find("himeric") != string::npos) f.insert("chimeric counts");
            else if (x.find("input_read") != string::npos) f.insert("input length");
            else if (x.find("Mismatch_rate") != string::npos) f.insert("mismatch rate");
            else f.insert("lengths and rates");
        }
        // "-nan%" against "0.00%" when nothing maps is the only difference of the mismatch-rate line alone
        return "LOG: " + joinAtoms(f);
    }
    if (a[0].compare(0, 3, "sj:") == 0) {
        // SJ.out.tab: columns 4-6 strand / motif / annotation, 7-9 read counts and overhang
        set<string> f;
        for (auto &x : a) {
            if (x == "sj:only_star" || x == "sj:only_rustar") f.insert(x.substr(3));
            else if (x == "sj:col7" || x == "sj:col8" || x == "sj:col9") f.insert("counts/overhang");
            else f.insert("strand/motif/annotation");
        }
        return "SJ: " + joinAtoms(f);
    }
    return atoms;
}

// Signature of a finding: its atoms plus the names of the parameters changed from their defaults.
static string signature(const Case &c, const Finding &f) {
    vector<string> ps;
    for (auto &p : c.params) ps.push_back(p.first);
    std::sort(ps.begin(), ps.end());
    string s = c.surface + (c.pe ? "/PE" : "/SE") + " [" ;
    for (size_t i = 0; i < ps.size(); i++) s += (i ? " " : "") + ps[i];
    return s + "] " + f.atoms;
}

// Stored under <find>/<hash of signature>/: sig.txt, feats.txt (one line per stored input: file, input features),
// <hash of features>.bin. One input per distinct feature string, so a signature keeps examples that differ in what
// they need (world, read source, operations); up to 64 of them for default parameters, 12 with one changed
// parameter, SRF_CAP otherwise. For structured surfaces the features are those of the read the difference is on.
static void store(const Case &c, const Outcome &o, const uint8_t *d, size_t n) {
    const Config &C = cfg();
    if (C.find.empty()) return;
    bool structured = c.surface == "align" || c.surface == "solo";
    for (const Finding &f : o.findings) {
        string sig = signature(c, f), dir = C.find + "/" + hex16(fnv(sig));
        struct stat st;
        if (stat((dir + "/full").c_str(), &st) == 0) continue;
        string feat = structured ? features(d, n, f.read) : hex16(fnv(string((const char *)d, n)));
        string file = dir + "/" + hex16(fnv(feat)) + ".bin";
        if (stat(file.c_str(), &st) == 0) continue;
        mkdirs(dir);
        if (stat((dir + "/sig.txt").c_str(), &st) != 0) writeFile(dir + "/sig.txt", sig + "\n" + c.describe() + "\n" + f.detail);
        int count = 0;
        if (DIR *dd = opendir(dir.c_str())) {
            while (dirent *e = readdir(dd)) count += strstr(e->d_name, ".bin") != nullptr;
            closedir(dd);
        }
        int cap = !structured ? C.cap : c.params.empty() ? 64 : c.params.size() == 1 ? 12 : C.cap;
        if (count >= cap) { writeFile(dir + "/full", ""); continue; }
        writeFile(file, string((const char *)d, n));
        if (structured)
            if (FILE *ff = fopen((dir + "/feats.txt").c_str(), "a")) { fprintf(ff, "%s.bin\t%s\n", hex16(fnv(feat)).c_str(), feat.c_str()); fclose(ff); }
    }
}
} // namespace srf
