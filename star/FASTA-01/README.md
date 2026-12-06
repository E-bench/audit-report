# FASTA-01 — Off-by-One Base Placement in STAR After Skipped Control Bytes Inside a Sequence Line

Whenever a control byte (any value below `0x20`) appears between bases on the same FASTA sequence line, STAR 2.7.11b silently writes a corrupted `Genome` array. Matching **`Y12-1`** in the 119-witness formal baseline, this bug originates in STAR's FASTA conversion loop. Meanwhile, `rustar-aligner` (`32fbbc1`) appends retained bases contiguously. No warning is printed by STAR.

Because `raw.fa` (decoded from `case.bin`, cell `c387655`) also contains high-bit bytes covered by [FASTA-02](../FASTA-02/), unmodified runs diverge in `idx/chrLength.txt` and `idx/chrNameLength.txt` as well. Building [`fix_star.diff`](fix_star.diff) (`patch -p1` on STAR 2.7.11b) standalone across all 107 witnesses therefore does not clear this witness's harness diff on its own; instead, the shared `rustar` FASTA patch in [FASTA-02](../FASTA-02/), [FASTA-03](../FASTA-03/), and [FASTA-04](../FASTA-04/) removes that length mismatch (see [`../dedup/`](../dedup/)).

## Disagreement Between STAR's Two Passes

During `genomeGenerate`, STAR scans FASTA lines twice with inconsistent indexing:

- In `source/genomeScanFastaFiles.cpp` (L64-67), the sizing pass increments `N` only for characters satisfying `int(char) >= 32`, and line 62 advances the write cursor by the returned kept-base count: `N += convert...(lineIn.c_str(),G+N,lineIn.size())`.
- Inside `convertNucleotidesToNumbersRemoveControls` (`source/SequenceFuns.cpp` L170-192), skipped control bytes execute `continue`, yet each retained nucleotide is stored at `R1[jj]` (its raw byte offset in the input line) while the return counter tracks `iR1`.

Once a single control byte is skipped mid-line, every subsequent nucleotide on that line lands one slot too far right. At the skipped offset itself, STAR leaves the pre-filled `GENOME_spacingChar` (`5`). Worse, the final nucleotide of that line writes to `G[N + kept]`, where the next sequence line overwrites it — or, on the final line of a chromosome, where it spills into post-chromosome padding. By contrast, `rustar` (`src/genome/fasta.rs` L74-89) skips bytes `< 32` and pushes valid bases onto a vector without gaps.

Minimal byte sequence: `>1\nG\x021` (`3e 31 0a 47 02 31`, cell `c387651`), placing `0x02` (`NUL` in `c387652`, `c387653`, and `c387656`) between two bases on one line. Bytes `>= 0x80` trigger the exact same shift in STAR ([FASTA-02](../FASTA-02/)). Standard `CRLF` files escape unscathed because `CR` sits at the end of each line, whereas stray mid-line `TAB`, form-feed, `NUL`, or bare `CR` characters silently corrupt the indexed chromosome.

## Cell Analysis and Patch Results

Across `../results/analysed_reproducers.tsv` (build naming and experimental setup in [`../METHODS.md`](../METHODS.md); output logs under `evidence/out/`), `4` cells have this shift as their primary cause (`c387651 c387652 c387653 c387656`) and `4` more include it alongside other effects (`c387646 c387654 c387655 c387657`). On pure control-byte inputs, `chrLength` matches between tools while `Genome`, `SA`, and `SAindex` diverge.

- Stock binaries reproduce all four primary cells (`evidence/out/sig_ref.txt`). Inspecting the opening bytes of `Genome` on `c387651` (`G\x021`) shows `02 05 04` in STAR versus `02 04` in `rustar`; on `c387653` (`C\x00C`), STAR writes `01 05 01` versus `01 01` in `rustar`. Because both tools record chromosome length `2`, STAR's chromosome consists of one base plus a spacer code while its second base sits outside the chromosome bounds.
- Changing `R1[jj]` to `R1[iR1]` in [`fix_star.diff`](fix_star.diff) (compiled as `STAR_fix`) makes `c387651`, `c387652`, `c387653`, and `c387656` byte-identical to unpatched `rustar_ref` across every generated index file (`evidence/out/sig_rustar_ref_vs_STAR_fix.txt`).
- Pairing `STAR_fix` with patched `rustar_p1` yields byte-identical `Genome`, `SA`, and `SAindex` files across `c387646` and `c387651` through `c387658` (`evidence/out/sig_rustar_p1_vs_STAR_fix.txt`), whereas stock STAR still differs (`evidence/out/sig_p1.txt`). Note that `STAR_fix` also bundles the `FASTA-05`/`R6`/`R8` fixes, and the `SAindex` portion of `c387653`, `c387654`, `c387656`, and `c387657` was not isolated from [FASTA-06](../FASTA-06/).
- Hand checks confirm the positional condition: `>c\nT` produces identical `Genome` files, and `c387658` (`>1\nAC\xcc\x81`, where skipped bytes sit at line end) matches in `Genome` as soon as [FASTA-02](../FASTA-02/) is patched. Nothing needs modification in `rustar` beyond listing the divergence.

## Executing the Witness

Run `./run.sh` with paths to both aligners:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Index generation completes in seconds under `out/star/` and `out/rustar/`.

| STAR | rustar | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/chrLength.txt` differs; `idx/chrNameLength.txt` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Above, `_ref` marks unpatched builds, `rustar_ALLRS` applies the first 43 patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` includes all 67 `rustar` patches, and `STAR_fix2` includes all 13 STAR patches. Harness comparisons ignore logs/timings, `@PG`/`@CO` headers, `Log.final.out`'s `-nan%` entry, mate order, and runs where both programs fail.

Contents of `observed/run.log`:

```
star exit=0
rustar exit=0
differs: chrLength.txt
differs: chrNameLength.txt
differs: Genome
differs: genomeParameters.txt
differs: Log.out
differs: SA
```

## Witness Files

| Name | Role |
|---|---|
| `raw.fa` | Fuzzed FASTA input (`c387655`) |
| `run.sh` | Runs `genomeGenerate` with both tools and compares index artifacts |
| `observed/` | Baseline `run.log` and small index files, plus `run_<STAR build>_<rustar build>.log` logs |
| `fix_star.diff` | `R1[iR1]` write-index fix for STAR 2.7.11b (`patch -p1`) |
| `case.bin` | Binary fuzz input decoded to `raw.fa` |
| `evidence/` | Signature tables and experiment outputs (`evidence/out/`) |
| `meta.json` | Structured metadata for this witness |
