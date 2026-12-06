# Out-of-Bounds Heap Write in `vcf_entry::parse_FORMAT()` During BCF Recoding

Upstream VCFtools (`0.1.17`, commit `1f87a83`) allocates each sample row of `format_matrix` to match the tag count declared in column 9 (`FORMAT`). When a sample column supplies extra colon-separated tokens beyond that count, `header::split` expands `tmp_split` dynamically while `format_matrix[ui]` stays fixed in length.

## Root-Cause Code Path

Inside `src/cpp/vcf_entry.cpp` (lines 225–242), BCF serialization tokenizes every individual's genotype string before packing binary fields:

```cpp
format_matrix[ui].resize(FORMAT.size());
if ((GENOTYPE_str[ui] != "") and (GENOTYPE_str[ui] != "."))
    header::split(GENOTYPE_str[ui], ':', tmp_split);
else
    tmp_split.assign(FORMAT.size(), ".");

for (unsigned int uj = 0; uj < tmp_split.size(); uj++)
    format_matrix[ui][uj] = tmp_split[uj];
```

Once `tmp_split` holds four tokens for a single-key `FORMAT` field (`GT`), `uj = 1` indexes past the end of `format_matrix[ui]` and invokes `std::string::operator=` on unallocated heap memory adjacent to the vector buffer. Memory corruption follows immediately. Under AddressSanitizer or standard `glibc` allocators, `std::string::_M_assign` dereferences garbage metadata and faults with `SIGSEGV` on a write access.

Instead of materializing the full `N_indv x FORMAT.size()` string matrix, NuVCFtools (`0.1.18`, commit `2b84214`) advances a streaming per-column cursor (`next_field` offsets in `src/cpp/vcf_entry.cpp`, lines 254–302) on ordinary line lengths. Trailing subfields beyond `FORMAT.size()` are never read, so NuVCFtools exits `0` and writes a valid BCF—creating a direct differential crash between upstream (`SIGSEGV`) and the rewrite (`exit 0`). Note, however, that NuVCFtools's `legacy_split` fallback for `>= 2 GiB` strings still retains the unchecked loop.

## Reproduction

To verify both binaries on [`in.vcf`](in.vcf) (`FORMAT` = `GT`, sample `S1` = `0/1:10:20:30`), pass their paths to `run.sh`:

```bash
VCFTOOLS=/path/to/vcftools_asan NUVCFTOOLS=/path/to/nuvcftools_asan ./run.sh
```

On [`in.vcf`](in.vcf), upstream `--recode-bcf` crashes at `vcf_entry.cpp:239` ([`observed/vcftools_asan.log`](observed/vcftools_asan.log)), while NuVCFtools completes cleanly ([`observed/nuvcftools.log`](observed/nuvcftools.log)):

```text
ERROR: AddressSanitizer: SEGV on unknown address 0x000000000002
The signal is caused by a WRITE memory access.
    #3 vcf_entry::parse_FORMAT() vcftools-0.1.17/src/cpp/vcf_entry.cpp:239
    #4 vcf_entry::print_bcf(...) vcftools-0.1.17/src/cpp/vcf_entry.cpp:379
```

## Directory Contents

- `in.vcf` — minimal two-sample VCF record where sample tokens outnumber `FORMAT` keys.
- `run.sh` — invokes `--recode-bcf` on upstream VCFtools (and optionally NuVCFtools).
- `observed/vcftools_asan.log` — captured AddressSanitizer stack trace on upstream `1f87a83`.
- `observed/nuvcftools.log` — clean ASan run (`exit=0`) on NuVCFtools `2b84214`.
