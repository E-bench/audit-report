# Text Parsers Never End on a File Whose Last Line Has No Newline

pre (`ee5def7`) and pr756 (`170556d`) share a block-reading loop in every text parser that never ends when the file's last line has no final newline, so `macs3` hangs on such valid input. main (`1479c3c`) fixed it (#804, "Fix text parser EOF handling without final newlines"). This is not a difference between pre and pr756: both hang.

## Hang on Both Formats

`run.sh`:

```text
pre   FRAG: still running after 30 s    BED: still running after 30 s
pr756 FRAG: still running after 30 s    BED: still running after 30 s
main  FRAG: exit=0                      BED: exit=0
```

## Read Loop Tests the Leftover, Not the Read

Every text parser reads its file in blocks (`MACS3/IO/Parser.py`, pre `6` places, pr756 `4`):

```python
while True:
    tmp += self.fhd.read(READ_BUFFER_SIZE)
    if not tmp:              # tests what is left over, not whether the read returned anything
        break
    lines = tmp.split(b"\n")
    tmp = lines[-1]          # a last line without "\n" stays here for good
```

At the end of the file `read` returns nothing, but a last line without a newline is still in `tmp`, so the loop never ends. A file without a final newline is valid input. pr756 reads FRAG files with a new C reader (`load_petrack`) and kept this on purpose: when the stream ends inside a line it spins (`while True: PyErr_CheckSignals()`, "Kept as it was"). The code after the loop of the BEDPE and FRAG parsers would, once the loop ends, parse the loop's previous line (`thisline`) where the last line (`tmp`) is meant, in both programs.

## Patch

Patches [`../../patches/pre-0003-text-parser-eof-without-newline.diff`](../../patches/pre-0003-text-parser-eof-without-newline.diff) and [`../../patches/pr756-0002-text-parser-eof-without-newline.diff`](../../patches/pr756-0002-text-parser-eof-without-newline.diff) do what main's fix does, the same in both: the read loops stop when `read` returns nothing; the BEDPE and FRAG parsers parse the last line from `tmp`; pr756's FRAG reader parses the rest of the stream as a line of its own (`add_line`, as every other line that takes the general path). The builds with sanitizers (`san`, `fuzzsan`) are rebuilt with it when the sanitizers are taken up.

With the patch (`PRE=…/pre_refp PR756=…/pr756_refp MAIN=…/main_ref ./run.sh`) all three end at once and write the same `r.bdg` for both files (the fragment `100-200` with a pileup of `1`).

| File | Description |
|---|---|
| `run.sh` | Runs `pileup` on both inputs for each given version, `30` s limit per run |
| `in/` | `nl.tsv` (one-line FRAG) and `nl.bed` (one-line BED), neither ending with a newline |
