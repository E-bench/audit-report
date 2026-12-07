# <launcher> --dfz-script check.py: filter_dup on a track while a weak reference to one of its arrays exists, or the
# list of its strands is held
import weakref
from MACS3.Signal.PairedEndTrack import PETrackI
from MACS3.Signal.FixWidthTrack import FWTrack


def run(label, f):
    try:
        print(label + ": " + str(f()), flush=True)
    except Exception as e:
        print(label + ": raises %s: %s" % (type(e).__name__, str(e).replace("\n", " ")), flush=True)


def pe(dups):
    t = PETrackI()
    for s, e in ([(100, 200)] * 3 if dups else [(100, 200)]) + [(300, 400), (500, 600)]:
        t.add_loc(b"chr1", s, e)
    t.finalize()
    w = weakref.ref(t.locations[b"chr1"])
    t.filter_dup(1)
    return "total %d, kept %s, weak reference %s" % (t.total, [tuple(map(int, x)) for x in t.locations[b"chr1"][:t.size[b"chr1"]]],
                                                    "dead" if w() is None else "alive (%d records)" % len(w()))


def fw(dups):
    t = FWTrack()
    for p in ([100] * 3 if dups else [100]) + [300, 500]:
        t.add_loc(b"chr1", p, 0)
    t.finalize()
    w = weakref.ref(t.get_locations_by_chr(b"chr1")[0])
    t.filter_dup(1)
    return "total %d, kept %s, weak reference %s" % (t.total, list(map(int, t.get_locations_by_chr(b"chr1")[0])),
                                                    "dead" if w() is None else "alive (%d tags)" % len(w()))


run("PETrackI with duplicates", lambda: pe(True))
run("PETrackI without duplicates", lambda: pe(False))
run("FWTrack with duplicates", lambda: fw(True))
run("FWTrack without duplicates", lambda: fw(False))


def fw_list():
    t = FWTrack()
    for p in [5, 5, 5, 9, 9, 12]:
        t.add_loc(b"chr1", p, 0)
    for p in [30, 30, 31]:
        t.add_loc(b"chr1", p, 1)
    t.finalize()
    held = t.get_locations_by_chr(b"chr1")     # the list of both strands
    t.filter_dup(1)
    return "held list: %s, %s" % (list(map(int, held[0])), list(map(int, held[1])))


run("FWTrack with the strand list held", fw_list)
