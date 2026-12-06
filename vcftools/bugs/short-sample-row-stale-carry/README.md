# Truncated Sample Rows: Silent Stale-Genotype Carry and Heap Corruption

Randomized CLI differential runs in `BioCode-Commons/NuVCFtools` (Slurm job `9640286`, documented in `benchmarks/common-speed-cpp-output-20261126.md` and `benchmarks/common-tool-speed-20261126.md`) exposed memory unsafety and silent data corruption when a VCF body line contains fewer tab-delimited sample columns than the `#CHROM` header declares.

## Two Distinct Failure Modes

1. **Heap corruption in intermediate C++ output builds (`9640286`).** During randomized malformed-row testing of the C++ genotype output pipeline (`--freq`, `--missing-indv`, `--het`, `--recode`), feeding a deliberately shortened sample row triggered heap corruption in the pre-patch C++ binary (`d8afd0b`), whereas the candidate cursor build survived without diagnosing the truncated record. Neither binary rejected the malformed line.
2. **Silent cross-site genotype contamination in upstream VCFtools (`1f87a83`) and NuVCFtools.** Upstream `vcf_file::print` allocates a single `vcf_entry` instance before the site loop and calls `e->reset(variant_line)` on every record (`src/cpp/vcf_entry.cpp`, lines 38–63). Look at what `reset()` clears: boolean flags (`parsed_GT`, `include_genotype`) and `FORMAT_*` metadata vectors, but **never `GENOTYPE_str`**. When `parse_full_entry()` subsequently loops `ui = 0 .. N_indv - 1`:

```cpp
string tmpstr; tmpstr.reserve(64);
GENOTYPE_str.resize(N_indv, tmpstr);

for (unsigned int ui = 0; ui < N_indv; ui++)
    getline(data_stream, GENOTYPE_str[ui], '\t');
```

Once `data_stream` hits end-of-line early on a truncated row, `std::getline` sets `failbit` without clearing or modifying `GENOTYPE_str[ui]`!! Every missing trailing sample silently inherits whatever genotype and depth string occupied `GENOTYPE_str[ui]` on the **previous variant site**.

## Minimal Demonstration

Run `run.sh` with upstream `vcftools` on [`in.vcf`](in.vcf), where header `#CHROM` lists four samples (`S1..S4`), site `1:100` carries all four (`0/1:12`, `1/1:34`, `0/0:56`, `0/1:78`), and site `1:200` is truncated after `S1` (`0/0:9`):

```bash
VCFTOOLS=/path/to/vcftools ./run.sh
```

Zero warnings appear on `stderr`, exit status is `0`, and [`observed/vcftools.recode.vcf`](observed/vcftools.recode.vcf) fabricates genotypes for `S2..S4` at `1:200` by pasting row 1's values verbatim:

```text
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3	S4
1	100	.	A	G	50	PASS	.	GT:DP	0/1:12	1/1:34	0/0:56	0/1:78
1	200	.	C	T	50	PASS	.	GT:DP	0/0:9	1/1:34	0/0:56	0/1:78
```

A similar carry bug exists inside `vcf_entry::parse_FORMAT()` when one sample has fewer colon-separated subfields than the preceding sample on the same row: `tmp_split` is reused across `ui = 0 .. N_indv - 1` without resetting trailing slots, copying earlier samples' subfield values into shorter neighbors.

## Files Included

- `in.vcf` — two-site, four-sample VCF input whose second row stops after sample `S1`.
- `run.sh` — runs `--recode` and prints the emitted table rows.
- `observed/vcftools.log` — console output showing clean exit (`0`) with no diagnostic warning.
- `observed/vcftools.recode.vcf` — corrupted output VCF exhibiting cross-site genotype leakage.
