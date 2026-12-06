# GTF-12: Zero-Junction Annotations Omit `sjdbInfo.txt` and `sjdbList.out.tab` in `rustar`

Supplying a valid GTF that yields zero splice junctions—such as an annotation containing only single-exon transcripts—still writes `sjdbInfo.txt` and an empty `sjdbList.out.tab` in `STAR 2.7.11b`, whereas `rustar-aligner` (`32fbbc1`) skips both files and resets `sjdbOverhang` to `0`. Absent from the 119-witness formal baseline, `DATAPOINTS.md`, and `rustar`'s `DIVERGENCE.md`, this newly identified index-layout defect lies in `rustar-aligner`. Bundled witness `c387748` (`raw.gtf`, decoded from `case.bin`) triggers the divergence cleanly under default flags without co-occurring bugs.

## How Zero-Junction Indexes Diverge

In `../results/analysed_reproducers.tsv`, `c387748` is the single primary-cause cell for `GTF-12`, while 11 cells include it as a secondary consequence (`c387706`, `c387710`, `c387719`, `c387724`, `c387729`, `c387734`, `c387741`, `c387742`, `c387745`, `c387746`, `c387749`). A single well-formed exon row (`c387748`) suffices:

```text
chr1	s	exon	7	21	.	-	.	gene_id 1;transcript_id 1
```

Whenever a GTF contains zero introns like that, `STAR` writes `0\t49\n` into `sjdbInfo.txt`, creates a zero-byte `sjdbList.out.tab`, and records `sjdbOverhang 49` inside `genomeParameters.txt` (a file excluded from harness comparison). Instead, `rustar` creates neither `sjdb` file and writes `sjdbOverhang 0`.

Source inspection explains why. Inside `source/sjdbPrepare.cpp` (L196–200, L221–222) and `source/sjdbInsertJunctions.cpp` (L46–49), `STAR` opens both output files and writes the `0\t<overhang>` header before iterating over junctions, executing the `sjdb` pass even when junction count equals zero. Whereas C++ runs that pass unconditionally, `src/index/mod.rs` in `rustar-aligner` collapses `effective_sjdb_overhang` to `0` whenever no junctions exist (L140–145) and guards file creation behind `if !prepared_junctions.is_empty()` (L248–262), treating a zero-junction GTF identically to a run without `--sjdbGTFfile`.

## Running the Witness

Execute `./run.sh` to build both indexes on `c387748`:

```bash
STAR=/path/to/STAR RUSTAR=/path/to/rustar-aligner ./run.sh
```

Execution completes within seconds, writing `out/star/` and `out/rustar/`. Unmodified binaries generate `observed/run.log`:

```text
star exit=0
rustar exit=0
differs: genomeParameters.txt
differs: Log.out
differs: sjdbInfo.txt
differs: sjdbList.out.tab
```

Across tested binary pairs, Rust patches restore `sjdb` file parity:

| C++ Binary | Rust Binary | Result |
|---|---|---|
| `STAR_ref` | `rustar_ref` | differs: `idx/sjdbInfo.txt` differs |
| `STAR_ref` | `rustar_ALLRS` | same |
| `STAR_ref` | `rustar_ALL2` | same |
| `STAR_fix2` | `rustar_ALL2` | same |

Reference binaries end in `_ref`; `rustar_ALLRS` applies the first 43 Rust patches (`../patches/ALL-rustar.diff`), `rustar_ALL2` applies all 67 Rust patches, and `STAR_fix2` applies all 13 C++ patches. Excluded from diffing are logs, timings, `@PG`/`@CO` lines, `-nan%` in `Log.final.out`, mate ordering, and runs where both executables fail.

## Validation, ASAN Side Finding, and Fix

Experimental runs in `evidence/` (build glossary in [`../METHODS.md`](../METHODS.md)) confirm both standalone behavior and an unrelated C++ memory bug:

- **Single-exon verification (`c387748`, `g17`):** Only `sjdbInfo.txt` and `sjdbList.out.tab` (plus `sjdbOverhang` inside `genomeParameters.txt`) differ. Across the 11 secondary cells, another parser difference leaves `rustar` with zero junctions and therefore missing files (`only_star`).
- **Ported GTF check (`v_gtf` / `p1`):** Across all 52 GTF cells where `STAR` exits `0`, `rustar` with the GTF port and two `sjdb` patches matches every index file byte for byte (`Genome`, `SA`, `SAindex`, `sjdbInfo.txt`, `sjdbList.*`, `exonInfo.tab`, `transcriptInfo.tab`, `geneInfo.tab`, `exonGeTrInfo.tab`; see `evidence/out/sig_p1.txt`). Note that the patch emits both `sjdb` files whenever a GTF is supplied without altering `sjdbOverhang` in `genomeParameters.txt`.
- **AddressSanitizer side observation (`STAR_asan`):** On every zero-junction GTF run, `STAR`'s `source/sjdbInsertJunctions.cpp` L68 (`mapGen.SA.writePacked(mapGen.nSA,0)`) writes 8 bytes past the end of the `SA` buffer (heap-buffer-overflow inside `PackedArray::writePacked`), though output files remain unaffected.

Intronless annotations are standard for bacteria, viruses, organelles, and synthetic spike-in sets, leaving `rustar` indexes missing two files present in `STAR` indexes. Emitting `sjdbInfo.txt` (`0\t<overhang>`) and an empty `sjdbList.out.tab` whenever `--sjdbGTFfile` or `--sjdbFileChrStartEnd` is passed—while preserving `sjdbOverhang` in `genomeParameters.txt`—fixes the layout cleanly. Bundled [`fix.diff`](fix.diff) (`patch -p1` on `32fbbc1`, introducing `src/junction/star_gtf.rs` on the `genomeGenerate` path) resolves `GTF-12` standalone across all 107 witnesses alongside [GTF-01](../GTF-01/)–[GTF-11](../GTF-11/) and [GTF-13](../GTF-13/)–[GTF-16](../GTF-16/), and the shared `fix.diff` in [GTF-01](../GTF-01/)–[GTF-11](../GTF-11/), [GTF-13](../GTF-13/), [GTF-14](../GTF-14/), and [GTF-16](../GTF-16/) resolves `GTF-12` too ([`../dedup/`](../dedup/)).

## Included Files

| Entry | Contents |
|---|---|
| `genome.fa` | Reference FASTA |
| `raw.gtf` | Single-exon GTF witness (`c387748`) |
| `fix.diff` | Rust patch (`patch -p1` on `32fbbc1`) |
| `case.bin` | Raw fuzz input |
| `run.sh` | Reproduction script running both indexers |
| `observed/` | Baseline `run.log`, small output tables, and `run_<STAR build>_<rustar build>.log` logs |
| `evidence/` | Probe logs and verification tables |
| `meta.json` | Machine-readable witness summary |
