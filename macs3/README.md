# Differential Fuzzing and Sanitizer Audit: MACS3 Before and After Pull Request 756

| Side | Implementation | Repository | Audited Commits |
|---|---|---|---|
| `a` (`pre`) | MACS3 `main` just before pull request 756 | `https://github.com/macs3-project/MACS` | `ee5def7` (merge of #755, the pull request's base) |
| `b` (`pr756`) | MACS3 with pull request 756 | `https://github.com/macs3-project/MACS` | `170556d` (merge commit of #756) |
| `c` (`main`) | MACS3 `main`, 90 commits later | `https://github.com/macs3-project/MACS` | `1479c3c` (`main`, 2026-12-05; fixes #798–#815 among them) |

[Pull request 756](https://github.com/macs3-project/MACS/pull/756) ("Speed up callpeak 41–64× with C loops, per-chromosome fork pools and threaded BGZF inflate") moves the hot paths of `callpeak` and of the alignment parsers from Python-level Cython into C loops, runs the p/q-value and peak-calling steps per chromosome in fork pools, and inflates BGZF input on threads with a vendored libdeflate. It states that outputs are byte-identical to `main` and logs identical apart from time stamps and memory figures. Sides `a` and `b` were fuzzed against each other; side `c` was built in every flavour alongside them, and every input on which `a` and `b` still differed was replayed on `c` to tell whether current `main` still carries the pull request's behaviour (`a ≠ b = c`).

Across `8.56` million differential test cases in ten campaigns (`2,648` CPU hours) on the command line and on MACS3's Python API, differential fuzzing and AddressSanitizer/UndefinedBehaviorSanitizer replays isolated **nine confirmed bugs and undefined behaviors** ([`bugs/`](bugs/)): **four `a ≠ b = c` regressions** of the Python API that the pull request introduced and `main` still has, and **five defects shared by `pre` and `pr756`** (three of them fixed in `main`, two still present in all three versions). On the `macs3` command line, `pre` and `pr756` differed only on inputs `pre` does not define (**six input constraints** with witnesses, [`constraints/`](constraints/)), in run time and memory, and where both fail alike. Seven temporary patches on `pr756`, three on `pre` and five on `main` ([`patches/`](patches/)) mask known bugs in campaign builds so deeper code paths can be exercised without obstruction.

---

## 1. Campaign Setup, Coverage, and Sanitizer Methodology

### Execution Harness and Build Configuration

MACS3 is Python whose work is done in Cython extension modules and vendored C. Each side and build flavour is one executable ([`harness/build.sh`](harness/build.sh), [`harness/launcher.c`](harness/launcher.c)): it embeds CPython `3.12.8` and links all of the side's extension modules in statically, registered as built-in modules under their dotted names. The extension modules are compiled by MACS3's own `setup.py` with the flavour's compiler and flags. The pure Python modules (commands, option checks, logging) lie next to the executable without the sources of the compiled modules, so a module that failed to register raises `ImportError` instead of silently running as Python. Coverage and sanitizers therefore instrument the Cython-generated C and the vendored C (libdeflate, `cPosValCalculation`), not CPython or numpy.

All three sides use numpy `2.3.5`, Cython `3.1.4` and setuptools `80.9.0`, with hash randomisation off (`PYTHONHASHSEED=0`). numpy `2.3` or later is required: `pr756` calls `PyDataMem_SetHandler` (`PairedEndTrack`), which numpy 1.x's Cython declarations lack and numpy `2.0`–`2.2` declare only for a target API the default build does not select; with numpy `2.3.5` all three sides build from their sources unchanged. The launcher's option `--dfz-cpus <n>` restricts a run to `n` CPUs, since the rewrite sizes its pools and inflate threads by the CPUs in its affinity mask (`min(8, CPUs)`).

Subcommands `callpeak`, `filterdup`, `pileup`, `predictd`, `randsample` and `refinepeak` run on every input format MACS3 reads (BED, BAM, BAMPE, BEDPE, SAM, FRAG, BOWTIE, ELAND, ELANDMULTI, ELANDEXPORT, and `AUTO` detection). After each execution, [`harness/adapter.cpp`](harness/adapter.cpp) compares the exit class, every output file, the log (time stamps, memory figures and `main`'s scheduling lines removed; the output directory written as `{out}` and the writing version as `{version}`), and the names of the files left in the output directory. Reference runs enforce a `20`-second wall-clock budget and a `1,536` MiB RSS cap (the largest generated case, `200,000` fragments with a control, peaks near `550` MB in `pre` and `pr756`); sanitizer builds scale the time limit `5x`, pass `-fno-sanitize=function` at compile time (Cython calls every method through the generic `PyCFunction` pointer type, as the CPython API prescribes) and `detect_leaks=0` at runtime (CPython keeps its objects at exit).

Not run: `hmmratac` (its output varies between runs of the same build, as the pull request notes), `callvar` (fermi-lite assembly, untouched by the pull request), and the `bdg*` and `cmbreps` tools (bedGraph input only; the pull request removed one import line from them).

### Fuzzing Surfaces and Generator Coverage

Four distinct input surfaces drive the target:

| Surface | Fuzz Input Representation | Exercised Subsystems |
|---|---|---|
| `reads` | Structured descriptor ([`harness/adapter.cpp`](harness/adapter.cpp), layout at the top): a genome of `1`–`4` chromosomes, a simulated sample (peaks over background, fragment and read lengths, duplicates, strands; up to `200,000` fragments), an optional control, one output format (text plain, gzip or BGZF), a subcommand and its options, `--dfz-cpus` `1`, `2` or `8`, single unusual records | Every parser, the fork pools and threaded paths, pileups, the fragment-length model, peak calling, every subcommand's writers |
| `text` | One raw text alignment file (plain, gzip or BGZF); byte `0` picks the format and subcommand, byte `1` options | Text parsers and format detection |
| `bam` | One uncompressed BAM stream, wrapped into BGZF by the adapter; byte `0` picks BAM or BAMPE and the subcommand, byte `1` options, block size and the EOF block | The rewritten BAM/BAMPE decoder, threaded BGZF inflate, block-boundary handling |
| `api` | Calls of MACS3's Python API through a fixed driver ([`harness/api_driver.py`](harness/api_driver.py), run by each side's launcher with `--dfz-script`): byte `0` the CPUs, then up to `6` operations, each a byte that picks it and the bytes its arguments take | `FWTrack`/`PETrackI`/`PETrackII` pileups, `filter_dup`, `finalize`, `subset`; `Pileup.se_all_in_one_pileup`, `PileupV2.pileup_from_PN_shifted`; `naive_call_peaks` and `over_two_pv_array` of both modules; `PeakIO` writers; `Prob.poisson_cdf`; `FragParser`, `BAMParser`, `BAMPEParser`; `PeakModel.build`; `CallerFromAlignments` |

The `api` surface covers what the command line never varies but a library caller can: array dtypes, memory layout and ownership (strided and read-only views, held references, weak references), masked arrays, special float values (`NaN`, infinities, `-0.0`, subnormals), relative paths and the current directory, and the order of calls on one object. Its operations are the public functions and methods the pull request changed, called the way all three versions accept. The driver prints one line per argument summary, result or exception; a difference is named by the operation and item that differ (`api:<operation>.<item>`, `dfz_compare`). Values stay in the ranges the command-line surfaces generate (coordinates below `2^30`), and caller scaling factors are those `callpeak` derives. Seed corpora ([`harness/make_data.py`](harness/make_data.py)) exercise each operation and generator feature individually. Targeted probes of each change the pull request makes ([`harness/probes/`](harness/probes/), `53` probes) complement the fuzzers.

Cost bounds exclude samples of more than `200,000` fragments, chromosomes longer than `2` Mb, more than `4` chromosomes, FRAG samples whose counts add up to more than `10^7` reads, and coordinates or lengths of `2^30` and more ([`coordinate-int-overflow`](bugs/coordinate-int-overflow/) shows what happens beyond them in all three versions). Some rewritten paths need a size: `pr756` parses a BGZF fragment file on threads only when it inflates to more than `4` MB, and sorts and deduplicates a chromosome on threads only from `65,536` records; the largest generated sample reaches both.

### Campaign Results

Five fuzzers ran in every campaign: AFL++, AFL++ without feedback from the programs (black-box baseline), LibAFL, libFuzzer and honggfuzz. Campaigns ran on the plain builds until coverage stopped rising, then on the builds with sanitizers.

| Metric | Command line, plain builds (`r1`–`r3`) | Command line, sanitizer builds (`s1`) | Python API (`api1`) | All surfaces, sanitizer builds (`final`) |
|---|---|---|---|---|
| Matrix configuration | 3 x 5 fuzzers x 3 surfaces (1 h, 2 h, 2 h) | 5 fuzzers x 3 surfaces, 2 h | 5 fuzzers x 1 surface, 4 runs each | 5 fuzzers x 4 surfaces, 50 min |
| CPU hours | `1,214` | `485` | `305` | `255` |
| Executed test cases | `5.00` million | `1.08` million | `0.50` million | `0.51` million |
| Stored differential signatures | `1,343` | `285` (`216` `pre` alone past a limit, `69` transient) | `6` (all transient) | `85` (`47` `pre` alone past a limit, `38` transient) |
| Output / exit divergences on valid input, after the temporary patches | **0** | **0** | **0** | **0** |
| Sanitizer reports | — | `0` over `39,444` replayed inputs (seeds, corpora, stored differences) | — | `0` (fuzzers on sanitizer builds; recheck on sanitizer builds) |

Four further campaigns make up the rest of the `8.56` million test cases: `apismoke1`, `apismoke2` and `cbsmoke` (`0.25` million together) checked the `api` surface and the side-`c` replay before the longer runs, and `r4` (`1.22` million) ran all four surfaces on the plain builds. `apismoke1` produced the four Python API regressions; every later campaign left no open difference behind their temporary patches. A difference stored because only `pre` passed the time or memory limit is a large input on which `pr756` is faster and smaller, as the pull request intends.

Source coverage is measured on the Python source lines the Cython C was generated from and their conditions, without the checks Cython adds around every operation and without Cython's runtime code (`[coverage] generated_from = "cython"` in [`harness/target.toml`](harness/target.toml)). Code the six subcommands cannot run is taken out of the command-line totals (`[[coverage.out_of_scope]]`, each entry read twice, the second time by a reader whose task was to refute it).

| Program | Command line (`r3`): source lines | Command line (`r3`): source conditions | Python API (`api1`): source lines | Python API (`api1`): source conditions |
|---|---|---|---|---|
| `pre` (`ee5def7`) | `3,738 / 3,993` (`93.6%`) | `3,614 / 9,492` (`38.1%`) | `2,940 / 7,945` (`37.0%`) | `2,891 / 16,030` (`18.0%`) |
| `pr756` (`170556d`) | `6,849 / 7,568` (`90.5%`) | `5,833 / 14,276` (`40.9%`) | `5,810 / 11,596` (`50.1%`) | `4,931 / 20,776` (`23.7%`) |
| `main` (`1479c3c`, not adjusted) | `7,031 / 11,513` (`61.1%`) | `6,007 / 20,538` (`29.2%`) | `5,697 / 11,855` (`48.1%`) | `4,918 / 21,550` (`22.8%`) |

Coverage has saturated within generator limits: `r3` (`2,135,259` test cases) added no source-level coverage over `r2`, and the `api` surface moved from `5,788` to `5,810` source lines of `pr756` between `apismoke2` and `api1`. The `api` totals keep the code that only the library reaches, so they are not comparable with the command-line totals.

---

## 2. Confirmed Bugs and Undefined Behavior (`bugs/`)

All nine confirmed defects include standalone witness inputs and scripts under [`bugs/`](bugs/). Patches under [`patches/`](patches/) are applied only during fuzzing so downstream code can execute. Witness scripts run unpatched binaries directly.

| Bug Directory | Category | Faulty Side | Failure Mechanism & Impact | Temporary Fuzzing Patch |
|---|---|---|---|---|
| [`api-parser-reopens-relative-path`](bugs/api-parser-reopens-relative-path/) | Regression (`a ≠ b = c`) | `pr756`, `main` | `FragParser`, `BAMParser` and `BAMPEParser` open the file again by name when they build (`FragParser.build_petrack`; `_BAMStream(self.filename, ...)`, `Parser.py:1985,3546`); after an `os.chdir`, a relative path reads another file (for BAM: the header of one, the records of the other) | [`pr756-0004`](patches/pr756-0004-parser-reopens-relative-path.diff), [`main-0002`](patches/main-0002-parser-reopens-relative-path.diff) |
| [`api-filter-dup-under-weakref`](bugs/api-filter-dup-under-weakref/) | Regression (`a ≠ b = c`) | `pr756`, `main` | `filter_dup` filters in place when `Py_REFCNT(locs) == 2` (`PairedEndTrack.py:1229`, `FixWidthTrack.py:503`); a weak reference or a caller holding FWTrack's strand list sees the filtered array, and the call raises where `pre` does not or succeeds where `pre` raises | [`pr756-0005`](patches/pr756-0005-filter-dup-in-place-under-weakref.diff), [`pr756-0007`](patches/pr756-0007-filter-dup-in-place-under-shared-strand-list.diff), [`main-0003`](patches/main-0003-filter-dup-in-place-under-weakref.diff), [`main-0005`](patches/main-0005-filter-dup-in-place-under-shared-strand-list.diff) |
| [`api-pileup-mixed-dtypes`](bugs/api-pileup-mixed-dtypes/) | Regression (`a ≠ b = c`) | `pr756`, `main` | `se_all_in_one_pileup` and `pileup_from_PN_shifted` with a `uint8` array next to an `int32` one take the `int32` shortcut (`Pileup.py:425`, `PileupV2.py:1045`); `pre` computes the ends in each array's own dtype (wraps, or raises `OverflowError`) | [`pr756-0006`](patches/pr756-0006-pileup-fast-paths-other-arrays.diff), [`main-0004`](patches/main-0004-pileup-fast-paths-other-arrays.diff) |
| [`api-naive-call-peaks-ignores-mask`](bugs/api-naive-call-peaks-ignores-mask/) | Regression (`a ≠ b = c`) | `pr756`, `main` | `Pileup.naive_call_peaks` takes its C path for any contiguous `int32`/`float32` `np.ndarray` subclass (`isinstance`, `Pileup.py:1283`) and reads the data under a masked array's mask; `pre` sees `NaN` | [`pr756-0006`](patches/pr756-0006-pileup-fast-paths-other-arrays.diff), [`main-0004`](patches/main-0004-pileup-fast-paths-other-arrays.diff) |
| [`frag-single-fragment-chromosome`](bugs/frag-single-fragment-chromosome/) | Shared crash | `pre`, `pr756` (fixed in `main`) | `callpeak -f FRAG` exits `1` with `ValueError: cannot resize this array: it does not own its data` when a chromosome has exactly one fragment (`PileupV2.clean_up_ndarray` resizes a view) | Unpatched |
| [`frag-fragment-length-int-overflow`](bugs/frag-fragment-length-int-overflow/) | Shared UB, wrong values | `pre`, `pr756`, `main` | `(end - start) * count` in C `int` (`PETrackII.add_loc`) overflows: `length` becomes `18,446,744,071,614,584,520` and `average_template_length` `8.38e15` instead of `2,200,000,200` and `999,545.4`; paired-end peak calling uses both | [`pre-0002`](patches/pre-0002-frag-length-int-overflow.diff), [`pr756-0003`](patches/pr756-0003-frag-length-int-overflow.diff), [`main-0001`](patches/main-0001-frag-length-int-overflow.diff) (unsigned arithmetic: removes the UB, keeps the value) |
| [`coordinate-int-overflow`](bugs/coordinate-int-overflow/) | Shared UB, wrong values | `pre`, `pr756`, `main` | Coordinates and lengths summed in C `int`: the tag size of reads adding up past `2^31 - 1` is negative (`-129496729`), and the fragment-length model fails (`No proper d can be found!`) on peaks beyond `1.07` Gb | Unpatched (generator keeps coordinates below `2^30`) |
| [`text-parser-eof-without-newline`](bugs/text-parser-eof-without-newline/) | Shared hang | `pre`, `pr756` (fixed in `main`, #804) | Every text parser loops forever on a BED, BEDPE or FRAG file whose last line has no newline | [`pre-0003`](patches/pre-0003-text-parser-eof-without-newline.diff), [`pr756-0002`](patches/pr756-0002-text-parser-eof-without-newline.diff) |
| [`refinepeak-uninitialised-rewind`](bugs/refinepeak-uninitialised-rewind/) | Shared UB | `pre`, `pr756` (fixed in `main`, #812) | `FWTrack.compute_region_tags_from_peaks` uses an uninitialised C `int` as an index on a chromosome with an empty strand: `pre` exits `1` with `IndexError: index -365765441 is out of bounds`, `pr756` by chance does not | [`pre-0001`](patches/pre-0001-refinepeak-uninitialised-rewind.diff), [`pr756-0001`](patches/pr756-0001-refinepeak-uninitialised-rewind.diff) |

### Python API Regressions the Pull Request Introduced (`a ≠ b = c`)

Four behaviours changed with pull request 756 and remain in `main` (`1479c3c`); all are in MACS3's Python API, not reachable from the `macs3` command line:

- **Parsers read another file after a change of directory ([`api-parser-reopens-relative-path`](bugs/api-parser-reopens-relative-path/)).** `pre` reads from the handle it opened when the parser was made; `pr756` and `main` open the file again by name when they build the track. With a relative path and an `os.chdir` in between, they read the file of that name in the new directory:

  ```text
  made in A/ (chrA, first record 1000), built in B/ (chrB, first record 5000):
  pre:         FragParser chrA (1000, 1100, 1)   BAMParser chrA 1000   BAMPEParser chrA (1000, 1200)
  pr756, main: FragParser chrB (5000, 5100, 1)   BAMParser chrA 5000   BAMPEParser chrA (5000, 5200)
  ```

- **`filter_dup` in place under another holder ([`api-filter-dup-under-weakref`](bugs/api-filter-dup-under-weakref/)).** A weak reference does not count in `Py_REFCNT`, and neither does a caller holding FWTrack's list of strands; `pre` always builds new arrays:

  ```text
  filter_dup(1)                                   pre                                pr756, main
  PETrackI, weak ref, duplicates removed:         total 3, weak reference dead       ValueError: cannot resize an array that references ...
  PETrackI, weak ref, nothing removed:            total 3, weak reference dead       total 3, weak reference alive
  FWTrack, weak ref, nothing removed:             ValueError: cannot resize ...      total 3, weak reference alive
  FWTrack, strand list held (get_locations_by_chr): held list [], []                 held list [5, 9, 12], [30, 31]
  ```

- **Mixed-dtype single-end pileups ([`api-pileup-mixed-dtypes`](bugs/api-pileup-mixed-dtypes/)).** With `plus` `uint8 [1]`, `minus` `int32 [257]` and `five_shift` `5`: at `three_shift` `5`, `pre` returns `[[6, 252, 262], [0.0, 0.0, 1.0]]` and `pr756`/`main` `[[252, 262], [0.0, 2.0]]`; at `three_shift` `-10`, `pre` raises `OverflowError: Python integer -10 out of bounds` and `pr756`/`main` return `[[247, 252, 262], [0.0, 0.0, 0.0]]`. The values of `pr756` are the arithmetically correct ones; MACS3's own callers pass two `int32` arrays.
- **Masked arrays in `Pileup.naive_call_peaks` ([`api-naive-call-peaks-ignores-mask`](bugs/api-naive-call-peaks-ignores-mask/)).** On positions `[100]`, values masked `[8.0]` and `min_v` `1.0`, `pre` returns `[]` and `pr756`/`main` `[(50, 8.0)]`. `PileupV2.naive_call_peaks` is unchanged.

### Defects Shared by `pre` and `pr756`

- **Single-fragment FRAG chromosome ([`frag-single-fragment-chromosome`](bugs/frag-single-fragment-chromosome/)).** `callpeak -f FRAG` fails in `PETrackII.pileup_a_chromosome` → `PileupV2.pileup_from_LRC_as_list` → `PileupV2.clean_up_ndarray` (a resize of a view) whenever one chromosome (a contig, `chrM`, …) has a single fragment. Two fragments on that chromosome, or the same data as BEDPE, run; `main` exits `0`.
- **FRAG fragment-length overflow ([`frag-fragment-length-int-overflow`](bugs/frag-fragment-length-int-overflow/)).** A `1,000,000`-bp fragment seen `2,200` times (or a `40`-kb fragment seen `60,000` times) wraps the track's total length; UBSan reports `signed integer overflow: 1000000 * 2200 cannot be represented in type 'int'`. The new block reader of `pr756` (`_lrc_append`) reproduces the same wrapped value without undefined behaviour; lines that go through `add_loc` still overflow in `pr756` and `main`.
- **Coordinate and length sums in C `int` ([`coordinate-int-overflow`](bugs/coordinate-int-overflow/)).** In all three versions, the tag-size sum (`GenericParser.tsize`) and the peak midpoint of the fragment-length model (`(start + end) / 2`) overflow:

  ```text
  ten reads of 300 Mb (callpeak --nomodel):   pre, pr756, main: tag size is determined as -129496729 bps
  peaks near 1.1 Gb (fragment-length model):  pre, pr756, main: AssertionError: No proper d can be found!
  the same reads near 100 Mb (control):       pre, pr756, main: predicted fragment length is 199 bps, 150 peaks
  ```

  A BAM read's end and a BAMPE fragment's end past `2^31 - 1` also overflow in `pre`; `pr756` computes them in unsigned arithmetic with the same wrapped value and no undefined behaviour.
- **Text parser end-of-file loop ([`text-parser-eof-without-newline`](bugs/text-parser-eof-without-newline/)).** Each text parser reads blocks and breaks only when the leftover buffer is empty; a last line without `\n` stays in the buffer for good. `pre` and `pr756` are still running after `30` s on a one-line file; `main` exits `0`.
- **`refinepeak` uninitialised index ([`refinepeak-uninitialised-rewind`](bugs/refinepeak-uninitialised-rewind/)).** On a sample whose reads are all on the plus strand, the rewind loop never assigns its index; the accidental value differs between the compiled modules of `pre` (exit `1`) and `pr756` (exit `0`, same `r_refine.bed` as `main`).

### Behaviour Changed on Purpose

A `PETrackI`/`PETrackII` array held across `append_petrack` is no longer the track's array after the track grows: `pr756` copies into new arrays (`PETrackII.reserve`, `PairedEndTrack.py:1953`, which states that growing in place faulted in every page of each step). The track's contents agree; the harness exempts this item (`api:parser_append.held` in `dfz_compare`).

---

## 3. Undefined-Input Constraints and Cross-Cutting Diagnostics

### Input Domain Constraints (`constraints/`)

Inputs where `pre` lacks defined semantics live under [`constraints/`](constraints/), each with a witness and a control, and stay disabled by default under `[adapter]` in [`harness/target.toml`](harness/target.toml):

| Constraint Directory | Invariant Required | Evidence in `pre` | Behavior Outside Constraint | Adapter Toggle (Default) |
|---|---|---|---|---|
| [`truncated-bam-record`](constraints/truncated-bam-record/) | A BAM file ends between complete alignment records | `block_size` is the record's length (SAMv1 §4.2); `pre` parses the partial bytes `fread` returns (AddressSanitizer: heap-buffer-overflow) | `pre` `IndexError` on the partial record's refID, `pr756` exit `0` (record dropped), `main` `EOFError` (rejects the file since `6a5f2df`) | `truncated_bam = 0` |
| [`negative-bam-block-size`](constraints/negative-bam-block-size/) | `block_size` is not negative | `pre` calls `fread(-1)`, reads to the end of the file and stops silently | `pre` exit `0` on the records before it; `pr756` and `main` `Invalid BAM record: block_size is -1` | `negative_bam_block_size = 0` |
| [`bam-record-shorter-than-core`](constraints/bam-record-shorter-than-core/) | `block_size` is at least `32` (the fixed fields) | `pre` skips a `0`-byte record at an end-of-file guard and reads `1`–`31` through a C pointer past the record | `pre` exit `0`; `pr756` and `main` `Invalid BAM record: block_size is 0` | `bam_record_shorter_than_core = 0` |
| [`bam-fields-past-record`](constraints/bam-fields-past-record/) | Read name and CIGAR lie within `block_size` | `pre` reads the CIGAR of a minus-strand read through a C pointer past the record | `pre` exit `0` with positions from memory after the record; `pr756` and `main` `Invalid BAM record: CIGAR runs past the record` | `bam_fields_past_record = 0` |
| [`bam-tlen-int-min`](constraints/bam-tlen-int-min/) | No record has TLEN `-2^31` | SAMv1 gives TLEN the range `[-2^31+1, 2^31-1]`; `pre` takes `abs()` of it on a C `int` | All three compute a fragment size of `-14,221,552` bp and run on for minutes; with TLEN in range all end at once and agree | `bam_tlen_int_min = 0` |
| [`nonnumeric-fragment-coordinate`](constraints/nonnumeric-fragment-coordinate/) | BEDPE/FRAG start and end are integers | `pre` takes the leading digits with `atoi` (`1203r1` is `1203`); `main` rejects such lines since `408d6e0` (#815) | `pre` runs past `60` s, `pr756` `ValueError: cannot resize this array` in a pileup worker, `main` `Invalid start coordinate` | `nonnumeric_fragment_coordinate = 0` |

Four further constraints were established by the probes ([`harness/probes/`](harness/probes/)) and are not generated by the `api` driver: appending to a track that is already finalized (`pre` `IndexError`, `pr756` and `main` grow the arrays; probes `P05`/`P06`/`P13`/`P14`/`P26`/`P27`); using a `CallerFromAlignments` after `destroy()` (`pre` `ValueError` or `TypeError`, `pr756` and `main` compute the pileups again; `P50`, `P52`); changing a track's bookkeeping attributes `buf_size` or `size` (`P28`); and BAM headers with duplicate reference names or a refID past the references (SAMv1 §1.3; `P08`, `P09`).

Matching those boundaries, `dfz_compare` in [`harness/adapter.cpp`](harness/adapter.cpp) applies one exemption, `api:parser_append.held` (the documented change above).

### Additional Codebase Observations

- **Shared failures recorded without a directory.** `callpeak` with a control naming a chromosome the treatment lacks stops in `pre` and `pr756` with `TypeError: sequence item 0: expected str instance, bytes found` (`callpeak_cmd.check_names` joins `bytes` names into its message) where `main` reports `Chromosome names in control: …`. SAM records on the reverse strand stop `pre` and `pr756` with `an integer is required` (fixed in `main`, #800).
- **Changes in `main` after the pull request (`a = b ≠ c`), not regressions of it.** An empty track's `finalize` gives `0.0` instead of `ZeroDivisionError`; `FWTrack.filter_dup` counts strands of one tag in its total; `BAMParser.tsize()` and `sniff()` work on fewer than `10` records, where `pre` and `pr756` raise `struct.error: unpack requires a buffer of 4 bytes`; a BAMPE fragment of length `0` is left out; the exception type of a bad FRAG line; the `callpeak` message for control chromosomes the treatment lacks.
- **Run time and memory.** `pre` reads FRAG files line by line in Python and passes the `20`-second limit on the larger samples where `pr756` takes a few seconds; every stored signature of the last two campaigns that did not vanish on recheck was `pre` alone past the time or memory limit.
- **Shared limits beyond the generator.** FRAG samples whose counts reach pileup heights of `10^8` and more make all three versions spend minutes on the p-score table; above `2^31` the height overflows the `int` it is cast to (`pre` carries the wrapped value on for hours, `pr756` and `main` stop with `OverflowError: can't convert negative value to npy_uint32`).

---

## 4. Directory Layout and Reproduction

```text
macs3/
├── README.md                  # Master audit report (this document)
├── bugs/                      # 4 Python API regressions (a != b = c) and 5 defects shared by pre and pr756
│   ├── api-filter-dup-under-weakref/
│   ├── api-naive-call-peaks-ignores-mask/
│   ├── api-parser-reopens-relative-path/
│   ├── api-pileup-mixed-dtypes/
│   ├── coordinate-int-overflow/
│   ├── frag-fragment-length-int-overflow/
│   ├── frag-single-fragment-chromosome/
│   ├── refinepeak-uninitialised-rewind/
│   └── text-parser-eof-without-newline/
├── constraints/               # 6 BAM and fragment-file shapes pre does not define
│   ├── bam-fields-past-record/
│   ├── bam-record-shorter-than-core/
│   ├── bam-tlen-int-min/
│   ├── negative-bam-block-size/
│   ├── nonnumeric-fragment-coordinate/
│   └── truncated-bam-record/
├── harness/                   # Adapter, launcher, build script, seed generator, Python API driver, probes
└── patches/                   # 3 pre patches, 7 pr756 patches, 5 main patches
```

To reproduce any witness against the unpatched reference builds, pass the launchers of the three sides via `PRE`, `PR756` and `MAIN` (each script runs the sides it is given):

```bash
# Command-line witnesses
PRE=/path/to/pre PR756=/path/to/pr756 MAIN=/path/to/main ./bugs/frag-single-fragment-chromosome/run.sh
PRE=/path/to/pre PR756=/path/to/pr756 MAIN=/path/to/main ./bugs/coordinate-int-overflow/run.sh
PRE=/path/to/pre PR756=/path/to/pr756 MAIN=/path/to/main ./constraints/truncated-bam-record/run.sh

# Python API witnesses (each runs check.py through the launcher's --dfz-script)
PRE=/path/to/pre PR756=/path/to/pr756 MAIN=/path/to/main ./bugs/api-parser-reopens-relative-path/run.sh
```

Each launcher is built by [`harness/build.sh`](harness/build.sh) from the side's commit with the extension modules linked in. For the undefined-behaviour witnesses (`frag-fragment-length-int-overflow`, `coordinate-int-overflow`), build with `-fsanitize=address,undefined -fno-sanitize=function` and run with `UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 ASAN_OPTIONS=detect_leaks=0`.
