import os, tempfile
from MACS3.IO.Parser import FragParser
d = tempfile.mkdtemp(); f = os.path.join(d, "fragments.tsv")
open(f, "w").write("chr1\t200000\t1200000\tAAACGAAAGAAACGAG-1\t2200\nchr1\t100\t300\tAAACGAAAGAAACGAT-1\t1\n")
t = FragParser(f).build_petrack()
t.finalize()
print(f"total={t.total} length={t.length} average_template_length={t.average_template_length}")
