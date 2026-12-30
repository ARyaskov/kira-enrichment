# Statistical validation

The Rust test suite uses exact combinatorial mass sums for all margins through population 13, an extreme log-probability case, and a known BH family. The CLI differential harness evaluates greater, less, and two-sided tests with independently computed integer mass sums and SciPy 1.16.3 and 1.18.1, with identical aggregate metrics. It checks true testing-family membership, unannotated universe handling, overlaps, odds ratios, and BH.

| Check | Observed result |
| --- | --- |
| Public CLI rows evaluated | 189 |
| Maximum absolute disagreement with SciPy Fisher probabilities | 4.4409e-16 |
| Maximum absolute disagreement with SciPy hypergeometric tails | 4.4409e-16 |
| Maximum absolute disagreement with integer-oracle log probabilities | 1.1369e-12 |
| Maximum absolute disagreement with integer-oracle log BH | 1.1369e-12 |
| Underflowed probabilities retaining finite log probabilities | 4 |

See the [SciPy 1.16.3 result](../benchmarks/scipy-fisher.json), [SciPy 1.18.1 result](../benchmarks/scipy-fisher-1.18.1.json), and the [public-path harness](../tools/validate_fisher.py). Those are fixture tolerances and observations, with no cross-platform numerical guarantee.

GSEA independently tests the sparse extrema against full rank walks for 2,040 score comparisons, checks signed permutation p-values and NES on a small enumerated distribution, and verifies positive and negative leading edges. A rare-event test and a 32-seed fixture compare multilevel estimates with exact enumeration. See [measurements](BENCHMARKS.md).

The pinned yeast GO and human Reactome controls independently validate membership and exact ORA tails. Three weighted synthetic pathways agree with GSEApy and PyFgsea for ES, with GSEApy leading edges identical. A rare-tail comparison against both tools also uses an independent exact score-walk enumeration. See [comparator results](../benchmarks/gsea-comparators.json).

## ORA FDR calibration

At nominal BH 0.05, 128 seeded foregrounds against 60 correlated true nulls had empirical FDR 0.0156 (Monte Carlo standard error 0.0110). A second scenario combined 10 planted overrepresented terms with 60 conservatively depleted terms. It measured empirical FDR 0.00213 (standard error 0.00122) and empirical power 1.00. No numerical failures were observed in the 16,640 result rows. These synthetic cases check specific behaviors and do not establish FDR control in observational biological datasets. See [simulation outputs](../benchmarks/ora-calibration.json).

The [0.2.0 validation report](VALIDATION_0.2.0.md) adds R comparisons, PBMC3k and [GSEA FDR, power and held-out calibration](GSEA_MULTILEVEL.md). The [multilevel recheck](GSEA_REVALIDATION.md) includes independent subset counting, disjoint seed ranges and both sampling budgets. Cross-platform tolerance and biological interpretation reproducibility remain open.
