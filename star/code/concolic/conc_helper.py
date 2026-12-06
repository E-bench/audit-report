#!/usr/bin/env python3
"""Hybrid-fuzzing helper: concolic execution (SymQEMU) of STAR / rustar-aligner on the inputs of an AFL++ campaign.

AFL++ fuzzes the differential harness (srf_afl) on one raw-file surface.  This helper
  1. watches the queues of all AFL++ instances (<afl-out>/*/queue/id:*),
  2. runs ONE real program (STAR_ref or rustar_ref, uninstrumented) under SymQEMU on each new queue entry, with the
     same command line the harness uses and the queue entry as the (symbolic) raw input file,
  3. hands the inputs SymQEMU's solver generates (one per input-dependent branch it could flip) back to AFL++.

Hand-back: the helper acts as an AFL++ instance, <pub-out>/<name>/queue/id:NNNNNN,...  A main instance (-M) imports
from every instance directory of its sync directory: it executes each file with the harness (which does the
STAR-vs-rustar comparison and stores findings) and keeps what is interesting as "...,sync:<name>,src:NNNNNN".  This is
the protocol SymCC's own fuzzing helper uses; it was preferred over `afl-fuzz -F <dir>` because -F tracks progress by
file mtime in whole seconds (a file that arrives in the second of a scan is skipped for good), whereas instance
directories are tracked by id in <main>/.synced/<name>, which the helper reads: a new batch is published only after
the previous one was consumed.

The importing main instance is a dedicated afl-fuzz ("importer", own sync directory <pub-out>), not the main instance
of the campaign: the campaign's main instance spends most of its time importing what the other instances find, and
in a test it executed 200 of 5700 generated inputs in 5 minutes.  The importer's instance directory is linked into the
campaign's sync directory, so the campaign imports what the importer kept (and the helper sees it as queue entries).
After publishing a batch the helper sends the importer SIGUSR2 (afl-fuzz: "force a sync"), repeated every 10 s until
the batch is consumed.  afl-fuzz serves that request only between two queue entries, which is why the importer runs
with a no-op custom mutator (import_only_mutator.c): it finishes an entry in 100 ms instead of minutes.

Python 3.9, standard library only.
"""
import argparse, hashlib, json, os, re, shutil, signal, struct, subprocess, sys, threading, time

MAX_INPUT = 16384  # the harness rejects larger raw inputs


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def target_cmd(surface, binary, idx_name, world, infile, rundir):
    """The harness's command line (srf_core.h, runCase) for one program on one raw file."""
    if surface == "fastq":
        return [binary, "--runMode", "alignReads", "--runThreadN", "1", "--outSAMtype", "SAM", "--readFilesIn", infile,
                "--genomeDir", world + "/" + idx_name, "--outFileNamePrefix", rundir + "/"]
    a = [binary, "--runMode", "genomeGenerate", "--runThreadN", "1", "--genomeSAindexNbases", "4"]
    if surface == "fasta":
        a += ["--genomeFastaFiles", infile]
    elif surface == "gtf":
        a += ["--genomeFastaFiles", world + "/genome.fa", "--sjdbGTFfile", infile, "--sjdbOverhang", "49"]
    else:
        raise SystemExit("unknown surface " + surface)
    return a + ["--genomeDir", rundir + "/idx", "--outFileNamePrefix", rundir + "/"]


class Helper:
    def __init__(self, a):
        self.a = a
        self.t0 = time.time()
        self.lock = threading.Lock()
        self.targets = a.targets.split(",")
        self.bins = {"star": a.star, "rustar": a.rustar}
        self.idx = {"star": "star_idx", "rustar": "rustar_idx"}
        self.world = a.worlds + "/w" + str(a.raw_world)
        self.ext = {"fastq": ".fq", "fasta": ".fa", "gtf": ".gtf"}[a.surface]
        self.pub = a.pub_out or a.afl_out
        self.qdir = os.path.join(self.pub, a.name, "queue")
        os.makedirs(self.qdir, exist_ok=True)
        os.makedirs(a.work, exist_ok=True)
        self.seen_entries = set()   # (instance, file name) of queue entries already looked at
        self.seen_hash = set()      # content hashes: queue entries and everything generated so far
        self.jobs = {t: [] for t in self.targets}  # pending concolic jobs per target: (priority, seq, path, srcid)
        self.seq = 0
        self.pending = []           # generated inputs waiting to be published: (bytes, src, target, optimistic)
        self.next_id = 0            # next id in our queue directory
        self.last_nudge = 0.0
        self.stop = False
        self.procs = {}
        self.st = {"queue_inputs": 0, "delivered": 0, "batches": 0, "dropped_backlog": 0}
        for t in self.targets:
            self.st[t] = {"runs": 0, "ok": 0, "exit_nonzero": 0, "signal": 0, "timeout": 0, "mem_kill": 0, "secs": 0.0,
                          "gen_files": 0, "gen_optimistic": 0, "gen_unique": 0, "runs_with_output": 0, "exit_codes": {}}

    # ---------------------------------------------------------------- AFL++ side
    def scan(self):
        """Queue entries of every AFL++ instance that were not seen yet become concolic jobs (for each target)."""
        try:
            insts = sorted(os.listdir(self.a.afl_out))
        except OSError:
            return
        for inst in insts:
            if inst == self.a.name or inst.startswith("."):
                continue
            q = os.path.join(self.a.afl_out, inst, "queue")
            try:
                names = os.listdir(q)
            except OSError:
                continue
            for n in names:
                if not n.startswith("id:") or (inst, n) in self.seen_entries:
                    continue
                self.seen_entries.add((inst, n))
                p = os.path.join(q, n)
                try:
                    data = open(p, "rb").read()
                    mt = os.path.getmtime(p)
                except OSError:
                    continue
                if not data or len(data) > MAX_INPUT:
                    continue
                h = hashlib.md5(data).digest()
                with self.lock:
                    if h in self.seen_hash:
                        continue  # a copy another instance synced, or one of our own inputs AFL++ imported unchanged
                    self.seen_hash.add(h)
                    self.st["queue_inputs"] += 1
                    # seeds first, then entries that reached new coverage, newest first within a class
                    cls = 2 if ",orig:" in n else 1 if "+cov" in n else 0
                    self.seq += 1
                    for t in self.targets:
                        self.jobs[t].append(((cls, mt), self.seq, data, inst + "/" + n[:9]))

    def next_job(self, target):
        with self.lock:
            js = self.jobs[target]
            if not js:
                return None
            i = max(range(len(js)), key=lambda k: js[k][:2])
            return js.pop(i)

    def cursor(self):
        """Next id the main instance will accept from our queue (0 until it has synced us once)."""
        try:
            b = open(os.path.join(self.pub, self.a.main, ".synced", self.a.name), "rb").read(4)
            return struct.unpack("<I", b)[0] if len(b) == 4 else 0
        except OSError:
            return 0

    def main_pid(self):
        try:
            for l in open(os.path.join(self.pub, self.a.main, "fuzzer_stats")):
                if l.startswith("fuzzer_pid"):
                    return int(l.split(":")[1])
        except (OSError, ValueError):
            pass
        return None

    def deliver(self):
        """Publish waiting inputs as one batch once the previous batch was consumed by the main instance.

        The main instance executes a few inputs per second (every execution runs both programs), SymQEMU can produce
        hundreds per run: a batch holds the most recently generated inputs (they come from the newest queue entries),
        older ones wait, and the backlog is bounded (oldest dropped, counted)."""
        with self.lock:
            if not self.pending or self.cursor() < self.next_id:
                return
            # newest first; inputs from a satisfiable full path condition before "optimistic" ones (only the negated
            # branch solved, path condition ignored: less likely to take the intended path)
            pick = set()
            for want_opt in (False, True):
                for i in range(len(self.pending) - 1, -1, -1):
                    if len(pick) >= self.a.batch_max:
                        break
                    if self.pending[i][3] == want_opt:
                        pick.add(i)
            batch = [self.pending[i] for i in sorted(pick)]
            self.pending = [x for i, x in enumerate(self.pending) if i not in pick]
            if len(self.pending) > self.a.backlog_max:
                self.st["dropped_backlog"] += len(self.pending) - self.a.backlog_max
                self.pending = self.pending[-self.a.backlog_max:]
        for data, src, target, opt in batch:
            name = "id:%06d,src:%s,%s%s" % (self.next_id, re.sub(r"[^0-9A-Za-z]", "_", src), target, ",opt" if opt else "")
            tmp = os.path.join(self.a.work, ".deliver.tmp")
            with open(tmp, "wb") as f:
                f.write(data)
            os.rename(tmp, os.path.join(self.qdir, name))
            self.next_id += 1
        self.st["delivered"] += len(batch)
        self.st["batches"] += 1
        self.nudge()

    def nudge(self):
        """Ask the importing instance to import now (SIGUSR2 = force a sync; served after its current queue entry)."""
        self.last_nudge = time.time()
        pid = self.main_pid()
        if pid:
            try:
                os.kill(pid, signal.SIGUSR2)
            except OSError:
                pass

    # ---------------------------------------------------------------- concolic side
    def run_one(self, wi, target, job):
        a = self.a
        _, _, data, src = job
        wd = os.path.join(a.work, "w%d" % wi)
        gen, run = wd + "/gen", wd + "/run"
        for d in (gen, run):
            shutil.rmtree(d, ignore_errors=True)
            os.makedirs(d)
        if a.surface != "fastq":
            os.makedirs(run + "/idx")
        infile = "%s/srfconc_input_w%d%s" % (wd, wi, self.ext)
        with open(infile, "wb") as f:
            f.write(data)
        env = {k: v for k, v in os.environ.items() if not (k.startswith("AFL_") or k.startswith("__AFL_") or k.startswith("SRF_"))}
        guest_ld = env.get("LD_LIBRARY_PATH", "")
        env["LD_LIBRARY_PATH"] = a.libdir + (":" + guest_ld if guest_ld else "")
        env.update(SYMCC_OUTPUT_DIR=gen, SYMCC_INPUT_FILE=infile, SYMCC_AFL_COVERAGE_MAP="%s/qsym_map_%s" % (a.work, target),
                   SYMCC_ENABLE_LINEARIZATION="1")
        cmd = ["setarch", "x86_64", "-R", a.symqemu, "-E", "LD_LIBRARY_PATH=" + guest_ld] + \
            target_cmd(a.surface, self.bins[target], self.idx[target], self.world, infile, run)
        t0 = time.time()
        outcome = "ok"
        with open(wd + "/log", "wb") as lf:
            p = subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=lf, stderr=subprocess.STDOUT, env=env, start_new_session=True)
            self.procs[wi] = p
            while p.poll() is None:
                time.sleep(0.05 if time.time() - t0 < 2 else 0.25)
                el = time.time() - t0
                kill = None
                if el > a.timeout or self.stop:
                    kill = "timeout"
                elif el > 2:
                    try:
                        rss = int(open("/proc/%d/statm" % p.pid).read().split()[1]) * 4096
                        if rss > a.mem_mb * 1048576:
                            kill = "mem_kill"
                    except (OSError, ValueError, IndexError):
                        pass
                if kill:
                    outcome = kill
                    try:
                        os.killpg(p.pid, signal.SIGKILL)
                    except OSError:
                        pass
                    p.wait()
            self.procs.pop(wi, None)
        secs = time.time() - t0
        if outcome == "ok" and p.returncode != 0:
            outcome = "signal" if p.returncode < 0 else "exit_nonzero"
        if self.stop and outcome == "timeout" and secs < a.timeout:
            return  # interrupted by the end of the campaign: not counted
        files = sorted(os.listdir(gen))
        new = []
        n_opt = 0
        for fn in files:
            opt = "optimistic" in fn
            n_opt += opt
            try:
                d = open(os.path.join(gen, fn), "rb").read()
            except OSError:
                continue
            if not d:
                continue
            # The solver writes only the input bytes the program had read when it solved the branch (rustar looks at
            # the first 6 bytes before it reads the rest); the unread remainder is unconstrained: keep the source's.
            if len(d) < len(data):
                d += data[len(d):]
            if len(d) > MAX_INPUT:
                continue
            h = hashlib.md5(d).digest()
            with self.lock:
                if h in self.seen_hash:
                    continue
                self.seen_hash.add(h)
            new.append((d, opt))
        try:
            tail = open(wd + "/log", "rb").read()[-20000:].decode("latin1")
        except OSError:
            tail = ""
        with self.lock:
            s = self.st[target]
            s["runs"] += 1
            s[outcome] += 1
            if outcome in ("signal", "exit_nonzero"):  # negative = killed by that signal (guest crash or SymQEMU abort)
                s["exit_codes"][str(p.returncode)] = s["exit_codes"].get(str(p.returncode), 0) + 1
            s["secs"] += secs
            s["gen_files"] += len(files)
            s["gen_optimistic"] += n_opt
            s["gen_unique"] += len(new)
            s["runs_with_output"] += 1 if files else 0
            for d, opt in new:
                self.pending.append((d, src, target, opt))
        if a.verbose or s["runs"] <= 3:
            log("w%d %s %s: %s in %.1fs, %d generated, %d new | %s" % (wi, target, src, outcome, secs, len(files), len(new),
                " / ".join(l for l in tail.splitlines()[-3:])[:300]))
        if a.keep_logs and s["runs"] <= a.keep_logs:
            shutil.copyfile(wd + "/log", "%s/sample_%s_%d.log" % (a.work, target, s["runs"]))
        if a.keep_logs and outcome == "signal" and s["signal"] <= a.keep_logs:  # what died: the guest or SymQEMU?
            with open("%s/sample_%s_signal_%d.log" % (a.work, target, s["signal"]), "w") as f:
                f.write("rc=%d src=%s\n%s" % (p.returncode, src, "\n".join(
                    l for l in tail.splitlines() if not l.startswith("[STAT]") and "New testcase" not in l)[-3000:]))

    def worker(self, wi):
        target = self.targets[wi % len(self.targets)]
        while not self.stop:
            job = self.next_job(target)
            if job is None:
                time.sleep(1)
                continue
            try:
                self.run_one(wi, target, job)
            except Exception as e:  # keep the worker alive, report
                log("w%d error: %r" % (wi, e))
                time.sleep(1)

    # ---------------------------------------------------------------- statistics
    def imported(self):
        """(inputs of ours the importing instance kept as interesting, how many of those the campaign's main kept)."""
        tag = ",sync:" + self.a.name + ","
        try:
            ours = {n[3:9] for n in os.listdir(os.path.join(self.pub, self.a.main, "queue")) if tag in n}
        except OSError:
            return 0, 0
        if not self.a.campaign_main or self.a.campaign_main == self.a.main:
            return len(ours), len(ours)
        pre = ",sync:" + self.a.main + ",src:"
        try:
            names = os.listdir(os.path.join(self.a.afl_out, self.a.campaign_main, "queue"))
        except OSError:
            names = []
        return len(ours), sum(1 for n in names if pre in n and n.split(pre)[1][:6] in ours)

    def stats(self):
        el = time.time() - self.t0
        with self.lock:
            o = {"elapsed": round(el, 1), "workers": self.a.workers, "timeout": self.a.timeout, "surface": self.a.surface,
                 "queue_inputs": self.st["queue_inputs"], "jobs_pending": {t: len(self.jobs[t]) for t in self.targets},
                 "delivered": self.st["delivered"], "batches": self.st["batches"], "waiting_to_deliver": len(self.pending),
                 "dropped_backlog": self.st["dropped_backlog"],
                 "executed_by_afl": min(self.cursor(), self.next_id)}
            o["imported_by_afl"], o["imported_by_campaign"] = self.imported()
            runs = secs = gen = uniq = opt = 0
            for t in self.targets:
                s = dict(self.st[t])
                s["exit_codes"] = dict(s["exit_codes"])
                s["secs"] = round(s["secs"], 1)
                s["mean_secs"] = round(s["secs"] / s["runs"], 2) if s["runs"] else None
                o[t] = s
                runs += s["runs"]; secs += s["secs"]; gen += s["gen_files"]; uniq += s["gen_unique"]; opt += s["gen_optimistic"]
            o.update(runs=runs, gen_files=gen, gen_optimistic=opt, gen_unique=uniq, execs_per_sec=round(runs / el, 4) if el > 0 else 0,
                     execs_per_sec_per_worker=round(runs / secs, 4) if secs > 0 else 0)
        return o

    def write_stats(self):
        tmp = self.a.stats + ".tmp"
        with open(tmp, "w") as f:
            json.dump(self.stats(), f, indent=1)
            f.write("\n")
        os.rename(tmp, self.a.stats)

    def main(self):
        a = self
        signal.signal(signal.SIGTERM, lambda *_: setattr(a, "stop", True))
        signal.signal(signal.SIGINT, lambda *_: setattr(a, "stop", True))
        log("concolic helper: surface=%s targets=%s workers=%d timeout=%ds dur=%ds" % (self.a.surface, self.targets, self.a.workers, self.a.timeout, self.a.dur))
        ths = [threading.Thread(target=self.worker, args=(i,), daemon=True) for i in range(self.a.workers)]
        for t in ths:
            t.start()
        last = 0
        while not self.stop and time.time() - self.t0 < self.a.dur:
            self.scan()
            self.deliver()
            if self.cursor() < self.next_id and time.time() - self.last_nudge > 10:
                self.nudge()
            if time.time() - last > 60:
                last = time.time()
                self.write_stats()
                s = self.stats()
                log("runs=%d gen=%d unique=%d delivered=%d executed=%d imported=%d/%d waiting=%d dropped=%d queue_inputs=%d jobs_pending=%s" % (
                    s["runs"], s["gen_files"], s["gen_unique"], s["delivered"], s["executed_by_afl"], s["imported_by_afl"],
                    s["imported_by_campaign"], s["waiting_to_deliver"], s["dropped_backlog"], s["queue_inputs"], s["jobs_pending"]))
            time.sleep(1)
        self.stop = True
        for p in list(self.procs.values()):
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except OSError:
                pass
        for t in ths:
            t.join(timeout=10)
        # End of the campaign.  afl-fuzz -V counts fuzzing time only (time spent importing extends its deadline), so the
        # importer, which does nothing but import, would never stop by itself: give it up to --drain seconds to finish
        # the batch that is out, then stop it.  Inputs still waiting here were generated but never executed by AFL++.
        t1 = time.time()
        while self.cursor() < self.next_id and time.time() - t1 < self.a.drain:
            if time.time() - self.last_nudge > 10:
                self.nudge()
            time.sleep(1)
        self.write_stats()
        if self.a.stop_main:
            pid = self.main_pid()
            if pid:
                try:
                    os.kill(pid, signal.SIGINT)
                except OSError:
                    pass
        log("final " + json.dumps(self.stats()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--afl-out", required=True, help="sync directory (-o) of the campaign: queues to take inputs from")
    ap.add_argument("--pub-out", default="", help="sync directory of the importing main instance (default: --afl-out)")
    ap.add_argument("--main", default="m0", help="name of the importing main instance (in --pub-out)")
    ap.add_argument("--campaign-main", default="", help="name of the campaign's main instance (in --afl-out), for statistics")
    ap.add_argument("--name", default="concolic", help="instance name of this helper inside --pub-out")
    ap.add_argument("--surface", required=True, choices=["fastq", "fasta", "gtf"])
    ap.add_argument("--worlds", required=True)
    ap.add_argument("--raw-world", type=int, default=1)
    ap.add_argument("--star", required=True)
    ap.add_argument("--rustar", required=True)
    ap.add_argument("--targets", default="star,rustar", help="programs to execute concolically; workers are assigned round-robin")
    ap.add_argument("--symqemu", required=True)
    ap.add_argument("--libdir", required=True, help="directory with libSymCCRtShared.so and libz3.so")
    ap.add_argument("--work", required=True, help="node-local working directory")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--timeout", type=int, default=90, help="wall-clock limit of one concolic execution (s)")
    ap.add_argument("--mem-mb", type=int, default=6000, help="resident-memory limit of one concolic execution")
    ap.add_argument("--batch-max", type=int, default=200, help="inputs published to AFL++ per batch")
    ap.add_argument("--backlog-max", type=int, default=20000, help="generated inputs kept waiting at most")
    ap.add_argument("--drain", type=int, default=60, help="seconds to wait at the end for the last batch to be executed")
    ap.add_argument("--stop-main", action="store_true", help="stop the importing instance (SIGINT) when done")
    ap.add_argument("--dur", type=int, required=True, help="seconds to run")
    ap.add_argument("--stats", required=True)
    ap.add_argument("--keep-logs", type=int, default=2, help="keep the output of the first N runs per target")
    ap.add_argument("--verbose", action="store_true")
    Helper(ap.parse_args()).main()
