# <launcher> --dfz-script check.py: the single-end pileups with a uint8 array of plus tags and an int32 array of minus tags
import numpy as np
from MACS3.Signal.Pileup import se_all_in_one_pileup
from MACS3.Signal.PileupV2 import pileup_from_PN_shifted

for f in (se_all_in_one_pileup, pileup_from_PN_shifted):
    for three in (5, -10):
        try:
            p, v = f(np.array([1], dtype="u1"), np.array([257], dtype="i4"), 5, three, 1000, 1.0, 0.0)
            r = [list(map(int, p)), [float(x) for x in v]]
        except Exception as e:
            r = "raises %s: %s" % (type(e).__name__, e)
        print("%s(plus=uint8 [1], minus=int32 [257], five_shift=5, three_shift=%d): %s" % (f.__name__, three, r), flush=True)
