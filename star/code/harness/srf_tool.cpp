// Replay, minimise and export stored cases with the same core as the fuzz entry point.
//
//   srf_tool replay <case.bin>            run both programs, print the case, the command lines and every difference
//   srf_tool sig <case.bin>...            one line per finding: file, signature, kind of difference
//   srf_tool min <case.bin> <out.bin> <kind>    shrink the case while a difference of this kind remains
//   srf_tool export <case.bin> <dir>      write a stand-alone reproducer (inputs + run.sh)
//   srf_tool decode <case.bin>            print the decoded reads and parameters only (no run)
//   srf_tool feat <case.bin>...           world, layout, read source and operation kinds used by structured cases
#include "srf_core.h"
using namespace srf;

static bool load(const char *p, string &d) { return readFile(p, d); }
static bool run(const string &d, Case &c, Outcome &o) {
    c = Case();
    o = Outcome();
    if (!decode((const uint8_t *)d.data(), d.size(), c)) return false;
    runCase(c, o);
    return true;
}
// does the case still show a difference of this kind (see category())?
static bool has(const string &d, const string &kind) {
    Case c;
    Outcome o;
    if (!run(d, c, o)) return false;
    for (auto &f : o.findings) if (category(f.atoms) == kind) return true;
    return false;
}
static string cmdline(const string &bin, const vector<string> &a) {
    string s = bin;
    for (auto &x : a) s += " " + x;
    return s;
}
int main(int argc, char **argv) {
    if (argc >= 2 && string(argv[1]) == "kind") {   // stdin: one atom list per line -> its kind of difference
        char buf[65536];
        while (fgets(buf, sizeof buf, stdin)) {
            string a = buf;
            while (!a.empty() && (a.back() == '\n' || a.back() == '\r')) a.pop_back();
            printf("%s\n", category(a, false).c_str());   // unqualified kind: defined for archives of any harness build
        }
        return 0;
    }
    if (argc < 3) { fprintf(stderr, "usage: srf_tool replay|sig|min|export|decode|feat|kind ...\n"); return 2; }
    string mode = argv[1], d;
    if (mode == "feat") {   // input features of structured cases, one line per file
        for (int i = 2; i < argc; i++) { load(argv[i], d); printf("%s\t%s\n", argv[i], features((const uint8_t *)d.data(), d.size()).c_str()); }
        return 0;
    }
    if (mode == "sig") {
        for (int i = 2; i < argc; i++) {
            Case c; Outcome o;
            if (!load(argv[i], d) || !run(d, c, o)) { printf("%s\tUNDECODABLE\n", argv[i]); continue; }
            if (o.findings.empty()) printf("%s\tNO_DIFFERENCE\t%s\n", argv[i], c.describe().c_str());
            // file, signature, kind, kind without the qualifiers (what older campaign archives were keyed by)
            for (auto &f : o.findings) printf("%s\t%s\t%s\t%s\n", argv[i], signature(c, f).c_str(), category(f.atoms).c_str(), category(f.atoms, false).c_str());
        }
        return 0;
    }
    if (!load(argv[2], d)) { fprintf(stderr, "cannot read %s\n", argv[2]); return 2; }
    Case c; Outcome o;
    if (mode == "decode") {
        if (!decode((const uint8_t *)d.data(), d.size(), c)) { printf("UNDECODABLE\n"); return 1; }
        printf("%s\n--- reads_1\n%s--- reads_2\n%s", c.describe().c_str(), c.fq1.c_str(), c.fq2.c_str());
        return 0;
    }
    if (mode == "replay") {
        if (!run(d, c, o)) { printf("UNDECODABLE\n"); return 1; }
        printf("%s\nSTAR:   %s  -> %s %s\nrustar: %s  -> %s %s\n", c.describe().c_str(), cmdline(cfg().star, o.cmdS).c_str(), o.s.cls.c_str(),
               o.s.msg.c_str(), cmdline(cfg().rustar, o.cmdR).c_str(), o.r.cls.c_str(), o.r.msg.c_str());
        if (o.findings.empty()) printf("NO_DIFFERENCE\n");
        for (auto &f : o.findings) printf("=== %s\n%s", signature(c, f).c_str(), f.detail.c_str());
        return 0;
    }
    if (mode == "min" && argc >= 5) {
        string atoms = argv[4];
        if (!has(d, atoms)) { fprintf(stderr, "the case does not show a difference of kind '%s'\n", atoms.c_str()); return 1; }
        if (cfg().surface == "align" || cfg().surface == "solo") {
            // 1. drop whole reads  2. disable parameter slots and header bits  3. blank single operations
            for (bool progress = true; progress;) {
                progress = false;
                for (size_t i = 0; HDR + (i + 1) * REC <= d.size() && d.size() > HDR + REC; i++) {
                    string t = d.substr(0, HDR + i * REC) + d.substr(HDR + (i + 1) * REC);
                    if (has(t, atoms)) { d = t; progress = true; i--; }
                }
            }
            d.resize(HDR + (d.size() - HDR) / REC * REC);
            for (size_t s = 0; s < NSLOT; s++) { string t = d; t[2 + 2 * s] = (char)0xFF; if (t != d && has(t, atoms)) d = t; }
            for (int bit : {1, 2}) { string t = d; t[1] &= ~bit; if (t != d && has(t, atoms)) d = t; }
            for (size_t i = 0; HDR + (i + 1) * REC <= d.size(); i++) {
                for (int k = 0; k < 8; k++) { string t = d; t[HDR + i * REC + 8 + 3 * k] = 0; if (t != d && has(t, atoms)) d = t; }
                // back to the plain form wherever the difference does not need the feature: uniform qualities, genome
                // source, forward strand, 100-base reads, inner distance 50
                size_t o = HDR + i * REC;
                auto tryByte = [&](size_t off, unsigned char v) { string t = d; t[off] = (char)v; if (t != d && has(t, atoms)) d = t; };
                tryByte(o, d[o] & ~0x0C);
                tryByte(o, d[o] & ~0x02);
                tryByte(o, d[o] & ~0x01);
                tryByte(o + 4, 21);
                if (cfg().surface == "align" && (d[1] & 1)) { tryByte(o + 5, 21); tryByte(o + 6, 19); }
            }
        } else {
            // raw files: remove chunks of decreasing size (ddmin over bytes), then whole lines
            for (size_t chunk = std::max<size_t>(1, d.size() / 2); chunk >= 1; chunk /= 2) {
                for (size_t i = 0; i + chunk <= d.size();) {
                    string t = d.substr(0, i) + d.substr(i + chunk);
                    if (!t.empty() && has(t, atoms)) d = t; else i += chunk;
                }
                if (chunk == 1) break;
            }
        }
        writeFile(argv[3], d);
        Case c2; Outcome o2; run(d, c2, o2);
        printf("minimised to %zu bytes: %s\n", d.size(), c2.describe().c_str());
        return 0;
    }
    if (mode == "export" && argc >= 4) {
        if (!run(d, c, o)) { printf("UNDECODABLE\n"); return 1; }
        string dir = argv[3], W = cfg().worlds + "/w" + std::to_string(c.world);
        mkdirs(dir);
        string t;
        auto cp = [&](const string &from, const string &to) { if (readFile(from, t)) writeFile(dir + "/" + to, t); };
        writeFile(dir + "/case.bin", d);
        string sh = "#!/usr/bin/env bash\n# Usage: STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh\ncd \"$(dirname \"$0\")\"\nSTAR=${STAR:-STAR}; RUSTAR=${RUSTAR:-rustar-aligner}\nrm -rf out; mkdir -p out/star out/rustar\n";
        auto sub = [&](vector<string> a, const string &side) {
            string s;
            for (size_t i = 0; i < a.size(); i++) {
                string x = a[i];
                if (x == cfg().work + "/reads_1.fq") x = c.surface == "fastq" ? "raw.fq" : "reads_1.fq";
                else if (x == cfg().work + "/cdna.fq") x = "cdna.fq";
                else if (x == cfg().work + "/barcode.fq") x = "barcode.fq";
                else if (x == cfg().worlds + "/whitelist.txt") x = "whitelist.txt";
                else if (x == cfg().work + "/reads_2.fq") x = "reads_2.fq";
                else if (x == cfg().work + "/raw.fa") x = "raw.fa";
                else if (x == cfg().work + "/raw.gtf") x = "raw.gtf";
                else if (x == W + "/genome.fa") x = "genome.fa";
                else if (x == W + "/star_idx" || x == W + "/rustar_idx") x = "out/" + side + "/idx";
                else if (x.compare(0, cfg().work.size(), cfg().work) == 0) x = "out/" + side + x.substr(cfg().work.size() + 2);
                s += " " + x;
            }
            return s;
        };
        bool gen = c.surface == "fasta" || c.surface == "gtf";
        if (!gen) {
            cp(W + "/genome.fa", "genome.fa");
            cp(W + "/annotation.gtf", "annotation.gtf");
            string g = " --runMode genomeGenerate --runThreadN 1 --genomeFastaFiles genome.fa";
            if (readFile(W + "/genomeGenerate.args", t)) g += " " + t.substr(0, t.find('\n'));
            sh += "mkdir -p out/star/idx out/rustar/idx\n$STAR" + g + " --genomeDir out/star/idx --outFileNamePrefix out/star/idx_ > out/star/gen.log 2>&1; echo \"star genomeGenerate exit=$?\"\n";
            sh += "$RUSTAR" + g + " --genomeDir out/rustar/idx --outFileNamePrefix out/rustar/idx_ > out/rustar/gen.log 2>&1; echo \"rustar genomeGenerate exit=$?\"\n";
            if (c.surface == "align") { writeFile(dir + "/reads_1.fq", c.fq1); if (c.pe) writeFile(dir + "/reads_2.fq", c.fq2); }
            else if (c.surface == "solo") { writeFile(dir + "/cdna.fq", c.fq1); writeFile(dir + "/barcode.fq", c.fq2); cp(cfg().worlds + "/whitelist.txt", "whitelist.txt"); }
            else writeFile(dir + "/raw.fq", c.raw);
        } else {
            sh += "mkdir -p out/star/idx out/rustar/idx\n";
            if (c.surface == "fasta") writeFile(dir + "/raw.fa", c.raw);
            else { cp(W + "/genome.fa", "genome.fa"); writeFile(dir + "/raw.gtf", c.raw); }
        }
        sh += "$STAR" + sub(o.cmdS, "star") + " > out/star/run.log 2>&1; echo \"star exit=$?\"\n";
        sh += "$RUSTAR" + sub(o.cmdR, "rustar") + " > out/rustar/run.log 2>&1; echo \"rustar exit=$?\"\n";
        if (c.surface == "solo") sh += "diff -r out/star/Solo.out out/rustar/Solo.out | head -60\n";
        else if (!gen) sh += "for f in Aligned.out.sam SJ.out.tab ReadsPerGene.out.tab Chimeric.out.junction; do [ -e out/star/$f ] || [ -e out/rustar/$f ] || continue; echo \"--- $f (STAR < > rustar)\"; diff <(grep -v '^@' out/star/$f) <(grep -v '^@' out/rustar/$f) | head -40; done\n";
        else sh += "for f in out/star/idx/*; do b=$(basename $f); cmp -s $f out/rustar/idx/$b || echo \"differs: $b\"; done\n";
        writeFile(dir + "/run.sh", sh);
        chmod((dir + "/run.sh").c_str(), 0755);
        string readme = "case: " + c.describe() + "\n\nobserved differences:\n";
        for (auto &f : o.findings) readme += "=== " + signature(c, f) + "\n" + f.detail;
        writeFile(dir + "/OBSERVED.txt", readme);
        printf("%s", readme.c_str());
        return 0;
    }
    fprintf(stderr, "bad arguments\n");
    return 2;
}
