# Conditional interval calibration

This report preserves the unadjusted conditional baseline. The [subsequent calibration audit](GSEA_CALIBRATION_AUDIT.md) compares it with the skew adjustment on the same draws and on fresh streams.

**The strict calibration gate remains open.** The conditional interval passed 230 of 234 checks on the three previously exercised ranges, compared with 229 for the modified Cox interval. Two ranges passed every check. The separate 2,048-seed study still passed seven of eight. A new 128-seed range passed 75 of 78. An additional 4,096-seed check of each missed setting passed seven of seven. No later result replaces an earlier failure.

The [paired data](../benchmarks/gsea-conditional-intervals.json) include both methods, resolution, evaluation counts, bias, RMSE, interval widths, Wilson limits and the complete failed lists. See [reproduction](../validation/README.md#paired-interval-calibration) and the [previous baseline at c87f422](GSEA_TAIL_BOUNDS.md). The three documented PBMC3k discrepancies with fgsea remain open. This study changes uncertainty reporting only and did not rerun those comparisons.

## Comparison design

Before the study, the interval rule was fixed to equal-tailed conditional inversion under an independent lognormal replicate model. Neither thresholds, RNG streams, replicate counts, pilot selection nor evaluation budgets changed. The choice uses no seed, ranking identity, set name, calibration counts or reference p-value. All four full suites retain the original 23 terms, four routes and 78 eligible checks. The nominal coverage is 95%. Every term and route with at least 100 resolved multilevel estimates must have 90% to 99% coverage and a Wilson interval containing 95%. The new [audit](../validation/summarize_gsea_intervals.py) also verifies each decision independently by inverting the binomial score test. It rejects loss of a previously eligible check or a mismatch in the recorded point diagnostics.

The [conditional model](GSEA_MULTILEVEL.md#experimental-simulation-intervals) removes the unknown log variance from the reference distribution under its assumptions. This addresses asymmetry and uncertainty in the sample variance when there are few replicates. For actual survival products the model remains approximate. The algorithm retains direct binomial inversion without cuts, the two-replicate Cox fallback and the existing treatment of zero-survival replicates.

The calibration driver computes the previous limits on the same log moments as the new limits. For the three earlier ranges, the previous coverage counts matched the archive. Comparing the full driver outputs also verified identical non-interval term metrics, including evaluations and outcomes, for all 276 term and route records. The original 0 to 127 baseline and all four BH simulation scenarios with 128 trials each reproduced their archived scientific results. This includes zero power under the constrained budget. All routed multilevel attempts in the four full suites resolved.

## Full suites

| First seed | Adaptive | Fixed pilot | Varying pilot | 16 replicates | Conditional | Previous | Median width ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100000 | 17/18 | 19/20 | 19/20 | 19/20 | 74/78 | 75/78 | 1.045 |
| 200000 | 18/18 | 20/20 | 20/20 | 20/20 | 78/78 | 76/78 | 1.043 |
| 600000 | 18/18 | 20/20 | 20/20 | 20/20 | 78/78 | 78/78 | 1.049 |
| 700000 | 18/18 | 20/20 | 20/20 | 17/20 | 75/78 | 72/78 | 1.051 |

The last range was specified before evaluating the method. Ratios compare median probability widths per eligible check, then take the median across checks. There is a cost in width. The first range lost one passing check, despite the improvement on the other ranges.

* **100000**. Positive-skew Top covered 115 of 128 on both adaptive and varying routes. Fixed-pilot unweighted positive TopThree covered 127. Quadratic negative BottomFour with 16 replicates covered 116.
* **700000**. All three failures used 16 replicates. Weighted signed DiscreteTieA and DiscreteTieB each covered 127 of 128. Square-root positive TopThree covered 115.

For 128 resolved draws, the allowed counts are 117 through 126. If independent indicators have true coverage 0.95, summing the binomial probabilities over those counts gives a 96.19% chance of passing a single check. This corresponds to about three misses in expectation over 78 such checks. The routes and terms share estimates, so their counts are dependent. The calculation explains why local misses can persist. It does not change any decision.

## Original extended study

All eight settings used seeds 300000 through 302047. The acceptance interval is 1,927 through 1,964 covered estimates.

| Setting | Replicates | Pilot | Previous | Conditional |
| --- | ---: | --- | ---: | ---: |
| Positive-skew Weak | 8 | Varying | 1963 | 1963 |
| Positive-skew Top | 8 | Varying | 1934 | 1931 |
| Positive-skew Top | 8 | Fixed | 1964 | **1973** |
| Weighted signed DiscreteTieA | 8 | Fixed | 1946 | 1937 |
| Unweighted signed NearTail | 8 | Fixed | 1953 | 1949 |
| Unweighted positive TopThree | 16 | Varying | 1967 | 1958 |
| Quadratic negative BottomFour | 16 | Varying | 1952 | 1948 |
| Quadratic negative BottomFour | 8 | Varying | 1952 | 1961 |

## Direction of errors on disjoint seeds

The [follow-up driver](../tools/check_gsea_directions.py) takes the union of missed settings from the four suites and the original extended study. It probes the isolated varying-pilot law once when the same estimate failed under both adaptive and varying routes. It retains both tied terms as separate checks. Each row uses seeds 900000 through 904095 and the same budgets. Below and above count intervals entirely on the indicated side of the exact target. All seven counts fall within the required 3,864 through 3,918. This check probes repeatability and does not erase the failed tests.

| Setting | Replicates | Pilot | Previous below / above | Conditional below / above | Conditional covered |
| --- | ---: | --- | ---: | ---: | ---: |
| Positive-skew Top | 8 | Varying | 124 / 65 | 94 / 96 | 3906 |
| Positive-skew Top | 8 | Fixed | 138 / 86 | 99 / 115 | 3882 |
| Quadratic negative BottomFour | 16 | Varying | 111 / 78 | 83 / 101 | 3912 |
| Square-root positive TopThree | 16 | Varying | 118 / 76 | 93 / 103 | 3900 |
| Unweighted positive TopThree | 8 | Fixed | 128 / 70 | 76 / 105 | 3915 |
| Weighted signed DiscreteTieA | 16 | Varying | 100 / 96 | 80 / 112 | 3904 |
| Weighted signed DiscreteTieB | 16 | Varying | 100 / 96 | 80 / 112 | 3904 |

The new interval reduces directional imbalance in the first five settings. Both tied rows worsened on that measure. Both methods passed the longer coverage study. No empirical correction was fitted to those outcomes.

## Independent numerical checks

Rust uses panelled Gauss-Legendre quadrature. The calibration driver checks the endpoints at log-scale tolerance 1e-12 using Clenshaw-Curtis integration from the opposite direction. [Base R](../validation/conditional_lognormal.R) uses adaptive integration and an independent root finder. The verifier accepted 12 R interval pairs and rejected all 24 individually perturbed endpoints. Rust tests include closed-form three-replicate probabilities, the small-spread Student limit, reference limits for three to 100 replicates, legacy labels and the public JSON, TSV and HTML paths. The recorded executable fingerprints identify the scientific runs before the final HTML wording update. A paired eight-seed smoke test starting at 920000 matched all scientific fields after that wording change across 23 terms and four routes. The diagnostic executable was byte-identical.
