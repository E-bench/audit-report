# Signed 32-Bit Overflow Computing Fragment Origins on Long Alleles

Both ExpansionHunter v5.0.0 (`9f5db1d`) and NuExpansionHunter (`96bdca4`) square `numPossibleStarts` in 32-bit signed `int` arithmetic when scoring fragment log-likelihoods for long repeat alleles. UndefinedBehaviorSanitizer caught this defect during corpus replay; uninstrumented reference builds of both programs produce identical outputs.

## Overflowing Expression and Sanitizer Trace

To evaluate a read fragment under a candidate allele of `alleleMotifCount` repeat units, both codebases count possible fragment start pairs using the exact same formula:

```cpp
// v5.0.0: ehunter/genotyping/FragLogliks.cpp:67-68 (computeLoglik); NuExpansionHunter: lines 56-57 (forAllele)
const int numPossibleStarts = alleleMotifCount * motifLen_ + fragLen_ + 1;
const int numPossibleOrigins = numPossibleStarts * numPossibleStarts / 2;
```

Once `numPossibleStarts` reaches `46,341`—meaning allele length plus fragment length reaches `46,340` bases—the product `numPossibleStarts * numPossibleStarts` exceeds `INT_MAX`. Signed overflow is undefined behavior in C++. Under GCC and Clang on x86-64, 32-bit wraparound produces a bogus `numPossibleOrigins` value (negative for the first overflowing sizes), turning `std::log(numPossibleOrigins)` into `NaN` inside the likelihood sum.

```text
ehunter/genotyping/FragLogliks.cpp:68:54: runtime error: signed integer overflow: 48493 * 48493 cannot be represented in type 'int'
    #0 ehunter::strgt::FragLogliks::computeLoglik(...) ehunter/genotyping/FragLogliks.cpp:68:54
    #1 ehunter::strgt::FragLogliks::getLoglik(int, int) ehunter/genotyping/FragLogliks.cpp:60:27
    #2 ehunter::strgt::getTopFragLogliks(...) ehunter/genotyping/StrGenotyper.cpp:92:50
    #3 ehunter::strgt::genotype(...) ehunter/genotyping/StrGenotyper.cpp:108:37
```

## Witness Input and Candidate Generation

In this directory, `in/` pairs a `(CAG)*` locus with `83` read pairs run at `--threads 4`. Both binaries estimate `fragLen_ = 342`, so `numPossibleStarts = 48,493` comes from scoring a `16,050`-unit (`48,150`-bp) candidate allele. Upstream genotyping synthesizes that candidate via its long-expansion heuristic (`StrGenotyper.cpp:76-77`: `readLength + 2 * inRepeatReads * readLength / depth`, expressed in motif units), which balloons whenever a locus accumulates many in-repeat reads alongside sparse flanking coverage. Biological expansions of 3- to 6-bp motifs can also reach tens of kilobases.

Running `EH=... NUEH=... ./run.sh` on reference binaries exits `0` with byte-identical VCF and JSON outputs. Sanitizer builds tell a different story. Compiling either codebase with `-fsanitize=undefined` halts immediately at `FragLogliks.cpp:68:54` in v5.0.0 (`sanitizer-eh.txt`) and `FragLogliks.cpp:57:54` in NuExpansionHunter (`sanitizer-nueh.txt`).

## Fuzzing Workaround Versus 64-Bit Arithmetic

Patches [`../../patches/eh-0006-fragment-origins-overflow.diff`](../../patches/eh-0006-fragment-origins-overflow.diff) and [`../../patches/nueh-0003-fragment-origins-overflow.diff`](../../patches/nueh-0003-fragment-origins-overflow.diff) evaluate the multiplication in `unsigned` before casting back to `int`, reproducing the wrapped 32-bit value without undefined behavior so sanitizer campaigns can proceed uninterrupted. Fixing the underlying math requires widening that product to 64 bits (`long long`) in both implementations.

To test whether 64-bit evaluation alters genotypes on existing test cases, v5.0.0 was rebuilt with `static_cast<long long>(numPossibleStarts) * numPossibleStarts / 2` and compared against the patched 32-bit fuzzing binary:

- On this witness input, both builds emit identical VCF and JSON calls (`8/8050`; the `16,050`-unit candidate loses under exact 64-bit likelihoods just as it does when wrapped to `NaN`).
- Across `8,189` `locus`-surface inputs (every seed plus the `main5` honggfuzz and libFuzzer corpora), zero outputs differed, while `19` runs hit the timeout on one build or the other.

How many of those `8,189` cases exceed `46,340` bases was not tallied. If `numPossibleStarts` hit a value whose wrapped unsigned product stayed small and positive—or `0`, as occurs at `65,536` possible starts—the understated denominator would inflate that candidate's log-likelihood; no targeted input for that wrap window was constructed.

| File | Description |
|---|---|
| `in/`, `run.sh` | Witness inputs and differential runner |
| `observed/` | Reference build logs and identical output files |
| `sanitizer-eh.txt`, `sanitizer-nueh.txt` | Full UBSan stack traces for v5.0.0 (`:68:54`) and NuExpansionHunter (`:57:54`) |
| `case.bin`, `finding.txt` | Raw `locus` fuzz case and campaign record |
