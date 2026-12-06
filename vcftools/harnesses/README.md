# Fuzzing and Randomized Differential Harnesses (`NuVCFtools`)

Extracted from the `Jiapeng-27` / `codex/*` development branches of `BioCode-Commons/NuVCFtools`, these harnesses drive both in-process libFuzzer checks and randomized CLI differential testing against upstream VCFtools (`1f87a83`).

## Included Drivers

| File | Target Component | Execution Mode |
|---|---|---|
| [`tab_field_reader_fuzz.cpp`](tab_field_reader_fuzz.cpp) + [`tab_field_reader.h`](tab_field_reader.h) | C++ owned tab-delimited row cursor (`tab_field_reader`) vs. `std::istringstream` + `std::getline` | In-process `libFuzzer` with ASan + UBSan (ran 1,508,659 inputs in Oscar job `9639845` with zero cursor divergences) |
| [`contrast_differential.py`](contrast_differential.py) | `vcf-contrast` (`GT` and `PL` scoring paths) | Seeded random VCF generator comparing stdout bytes and normalized stderr across revisions |
| [`run_subset_fuzz.py`](run_subset_fuzz.py) | `vcf-subset` (`GT`, `DP`, `PL`, `AD` multi-field cohorts) | Randomized synthetic VCF generator testing sample subsetting and ALT trimming |
| [`run_validator_fuzz.py`](run_validator_fuzz.py) | `vcf-validator` across VCF `3.3`, `4.0`, `4.1`, `4.2` (`-d`, `-u`) | Seeded differential fuzzing of diagnostic message order and exit codes |

## Building the `libFuzzer` Target

Compile `tab_field_reader_fuzz.cpp` directly with `clang++` (LLVM 16+):

```bash
clang++ -O1 -g -fsanitize=fuzzer,address,undefined -std=c++11 \
  tab_field_reader_fuzz.cpp -o tab_field_reader_fuzz
./tab_field_reader_fuzz -runs=500000
```

During the initial randomized CLI runs (before malformed rows were excluded from throughput benchmarks), generated polyploid `GT` strings triggered upstream C++ parser exits (`Polyploidy found, and not supported by vcftools`), while shortened sample rows exposed the heap corruption and stale-field carry documented under [`../bugs/`](../bugs/).
