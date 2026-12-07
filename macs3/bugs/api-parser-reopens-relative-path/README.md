# Parser Built From a Relative Path Reads Another File After a Directory Change

In pr756 (`170556d`) and main (`1479c3c`), `FragParser`, `BAMParser` and `BAMPEParser` keep the file name and open it again when they build the track. With a relative name and a change of the current directory in between, they read whatever file has that name in the new directory; pre (`ee5def7`) reads from the handle it opened when the parser was made. pr756 and main behave alike (a ≠ b = c).

## Reopening by Name

pre opens the file when the parser is made (`GenericParser.__init__`, `BAMParser.__init__`) and reads from that handle. pr756 keeps the name and opens it again when it builds the track: `FragParser.build_petrack` and `BAMParser`'s `alignment_stream` (`_BAMStream(self.filename, ...)`, `Parser.py` lines `1985` and `3546` in `170556d`). With a relative name and a change of the current directory in between, pr756 reads whatever file has that name in the new directory. For a BAM file the header (the chromosome names, read through the old handle) and the records (read through the new one) then come from different files.

## Witness

`run.sh` (`check.py`): a parser is made in directory A (chromosome chrA, first record at `1000`), the build runs in directory B (a file of the same name: chrB, first record at `5000`).

```text
pre:          FragParser: chromosome b'chrA', first record (1000, 1100, 1)
              BAMParser: chromosome b'chrA', first record 1000
              BAMPEParser: chromosome b'chrA', first record (1000, 1200)
pr756, main:  FragParser: chromosome b'chrB', first record (5000, 5100, 1)
              BAMParser: chromosome b'chrA', first record 5000
              BAMPEParser: chromosome b'chrA', first record (5000, 5200)
```

## Impact

The same happens when the file is replaced or removed between making the parser and building. The `macs3` command line does not change directory between the two, so the CLI is not affected.

## Temporary Patch

Patches [`../../patches/pr756-0004-parser-reopens-relative-path.diff`](../../patches/pr756-0004-parser-reopens-relative-path.diff) and [`../../patches/main-0002-parser-reopens-relative-path.diff`](../../patches/main-0002-parser-reopens-relative-path.diff) make the parser keep `os.path.abspath(filename)`, which gives pre's result after a change of directory (not after the file is replaced).

| File | Description |
|---|---|
| `run.sh` | Runs `check.py` on each version |
| `check.py` | Makes each parser in one directory and builds its track in another |
