# <launcher> --dfz-script check.py: naive_call_peaks on a pileup whose only value above the cutoff is masked
import warnings
import numpy as np
from MACS3.Signal import Pileup, PileupV2
warnings.simplefilter("ignore")
ps = np.array([100], dtype="i4")
vs = np.ma.masked_array(np.array([8.0], dtype="f4"), mask=[True])
for m in (Pileup, PileupV2):
    print("%s.naive_call_peaks: %s" % (m.__name__.split(".")[-1], m.naive_call_peaks([ps, vs], 1.0, max_gap=50, min_length=1)), flush=True)
