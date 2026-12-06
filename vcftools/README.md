# VCFtools / NuVCFtools Fuzzing & Memory-Safety Audit

Fuzzing and randomized CLI differential testing in `BioCode-Commons/NuVCFtools` (against upstream `vcftools/vcftools` commit `1f87a83`, v0.1.17) combined an in-process `libFuzzer` + ASan/UBSan target (`1,508,659` executions on `tab_field_reader`) with seeded synthetic VCF generators exercising C++ and Perl entrypoints. While valid diploid cohorts matched byte-for-byte, malformed and ragged sample rows uncovered severe memory-safety and silent data-corruption defects in the C++ VCF parser and BCF writer.

## Confirmed Bugs & Undefined Behavior

| Defect Directory | Affected Side | Failure Class | Trigger & Impact |
|---|---|---|---|
| [`bugs/bcf-extra-format-subfields-oob/`](bugs/bcf-extra-format-subfields-oob/) | Upstream VCFtools `0.1.17` (`1f87a83`), plus NuVCFtools `>= 2 GiB` fallback | Heap out-of-bounds write (`SIGSEGV` under ASan) | A sample token containing more `:`-separated subfields than column 9 (`FORMAT`) grows `tmp_split` past `format_matrix[ui].size()`, writing `std::string` objects beyond the heap buffer in `vcf_entry::parse_FORMAT()` (`vcf_entry.cpp:239`) during `--recode-bcf`. |
| [`bugs/short-sample-row-stale-carry/`](bugs/short-sample-row-stale-carry/) | Upstream VCFtools `0.1.17` & NuVCFtools C++ reader/writer | Heap corruption (`9640286`) & silent cross-site genotype contamination | Truncated sample rows caused heap corruption in pre-cursor C++ output builds (`d8afd0b`, Slurm job `9640286`); in upstream `1f87a83`, `vcf_entry::reset()` never clears `GENOTYPE_str`, so failed `std::getline` calls on short rows silently copy trailing samples' genotypes from the previous variant site into `--recode` output with exit code `0`. |

### Additional Parser Hazards Noted During Fuzzing

- **Intra-row subfield bleed in `parse_FORMAT()`.** Because `tmp_split` is reused across `ui = 0 .. N_indv - 1` without shrinking or clearing trailing elements when a sample omits optional trailing `FORMAT` subfields, shorter samples inherit residual subfield values from whichever preceding sample last populated those slots.
- **Abrupt termination on polyploid `GT` tokens.** Randomized CLI runs (`benchmarks/common-speed-cpp-reader-20261126.md`) frequently terminated early in the C++ binary whenever a generated genotype contained two phase separators (e.g., `0/1/1`), hitting `LOG.error("Polyploidy found...")` in `vcf_entry_setters.cpp:95`.

## Repository Layout

```text
vcftools/
├── README.md                                  # Pipeline audit summary
├── bugs/
│   ├── bcf-extra-format-subfields-oob/        # ASan SEGV/OOB write reproducer (--recode-bcf)
│   │   ├── README.md
│   │   ├── in.vcf
│   │   ├── run.sh
│   │   └── observed/vcftools_asan.log
│   └── short-sample-row-stale-carry/          # Truncated-row heap corruption & silent genotype leakage
│       ├── README.md
│       ├── in.vcf
│       ├── run.sh
│       └── observed/
└── harnesses/                                 # libFuzzer target & randomized differential generators
    ├── README.md
    ├── tab_field_reader_fuzz.cpp
    ├── tab_field_reader.h
    ├── contrast_differential.py
    ├── run_subset_fuzz.py
    └── run_validator_fuzz.py
```

## Running the Reproducers

Make sure `vcftools` (built with `-fsanitize=address,undefined` for memory-error detection) is on `PATH` or passed via `VCFTOOLS`:

```bash
chmod +x bugs/*/run.sh
VCFTOOLS=/path/to/vcftools_asan ./bugs/bcf-extra-format-subfields-oob/run.sh
VCFTOOLS=/path/to/vcftools_asan ./bugs/short-sample-row-stale-carry/run.sh
```

Both witnesses finish in milliseconds and require only a few hundred bytes of input.
