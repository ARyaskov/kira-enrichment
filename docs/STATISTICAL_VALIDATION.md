# Statistical validation

The Rust test suite uses exact combinatorial mass sums for all margins through population 13, an extreme log-probability case, and a known BH family. The CLI differential harness evaluates greater, less, and two-sided tests with independently computed integer mass sums and SciPy 1.16.3. It checks true testing-family membership, unannotated universe handling, overlaps, odds ratios, and BH.

| Check | Observed result |
| --- | --- |
| Public CLI rows evaluated | 189 |
| Maximum absolute disagreement with SciPy Fisher probabilities | 4.4409e-16 |
| Maximum absolute disagreement with SciPy hypergeometric tails | 4.4409e-16 |
| Maximum absolute disagreement with integer-oracle log probabilities | 1.1369e-12 |
| Maximum absolute disagreement with integer-oracle log BH | 1.1369e-12 |
| Underflowed probabilities retaining finite log probabilities | 4 |

See the [machine-readable result](../benchmarks/scipy-fisher.json) and [public-path harness](../tools/validate_fisher.py). Those are fixture tolerances and observations, with no cross-platform numerical guarantee.

GSEA independently tests the sparse extrema against full rank walks for 2,040 score comparisons, checks signed permutation p-values and NES on a small enumerated distribution, and verifies positive and negative leading edges. A rare-event test and a 32-seed fixture compare multilevel estimates with exact enumeration. See [measurements](BENCHMARKS.md).

The cohort excludes real biological release benchmarks and external GSEA implementations. Workflow-level empirical FDR, power, pathway sensitivity, cross-platform tolerance, and biological interpretation reproducibility remain open validation tasks.
