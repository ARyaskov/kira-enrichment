# GSEA tail accuracy and interval coverage

The PBMC3k results below remain the reference for both budgets. See the [subsequent interval calibration](GSEA_INTERVAL_CALIBRATION.md) for updated coverage.

**Both original gates remain open.** Stratifying narrow tails reduced sampling error against independent counts. The standard-budget comparison to fgsea now has three failures, up from two. All three corresponding population probabilities exceed the upper limit allowed by the same R seed. The two original calibration suites still have five failed checks between them. The additional disjoint suite passed all 78.

See the [estimator and interval formulas](GSEA_MULTILEVEL.md), [reproduction instructions](../validation/README.md) and [earlier study](GSEA_REVALIDATION.md). The machine-readable reports cover [PBMC3k and deterministic bounds](../benchmarks/pbmc-stratified.json), [independent triple counts](../benchmarks/pbmc-stratified-oracle.json) and [calibration and family simulations](../benchmarks/gsea-stratified.json).

## PBMC3k at the original budget

The nine contrasts use the same SCG 0.6.1 executable from source at `1f6de17`, pinned hg19 archive, signatures, ordered rankings, native seed 42, fgsea 1.40.0 seeds 104760, 104802 and 104878, 1,000 initial permutations, 128 particles, eight replicates, 12 moves and two million evaluations per target. The R sample size is 101. No seed was dropped. The pass rule for positive p-values is an absolute difference at most twice the smaller value. For a fixed reference r, the allowed range is [r/3, 3r].

| Signature | Previous native | New native | Independent target | fgsea 104760 | Maximum allowed | Proven lower bound |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| c000002 CD8 T cells | 9.02408e-6 | 6.04911e-6 | 5.85905e-6 | 1.58056e-6 | 4.74168e-6 | 5.55056e-6 |
| c000007 B cells | 4.84512e-8 | 4.90559e-8 | 4.96917e-8 | 9.68432e-9 | 2.90530e-8 | 4.83303e-8 |
| c000009 naive CD4 T cells | 2.88521e-5 | 3.40395e-5 | 3.38407e-5 | 1.11494e-5 | 3.34483e-5 | 3.37495e-5 |

All three rows agree on size, direction, ES within 1e-12 and ordered leading edges. NES passes its existing tolerance. The two other R seeds pass. The earlier c000009 estimate happened to fall within the allowed range while underestimating its target by 14.7%. Its new error is +0.59%. A noisy estimate can still pass by chance. Substituting the population probabilities would fail all three checks.

### Deterministic bounds

The [independent sign audit](../validation/pbmc_gate_bounds.py) needs no draws. For each threshold above one half, an oriented positive excursion that reaches it dominates the opposite excursion. The [rational counter](../validation/pbmc_tail_oracle.py) finds 1,133,860 and 5,394,949 extreme triples among 429,685,957,736 for c000002 and c000009 respectively. For c000007, ES equals one for the leading pair and the first rank paired with the single distant zero. Exhaustive enumeration gives 2/40,248,145 in the strict positive null.

To upper-bound the eligible denominator, exclude only subsets proved strictly negative. Partition the ranking into contiguous blocks. For a hit after j previous hits, bound the cumulative hit fraction above using the largest preceding weights and smallest remaining weights. Subtract the miss penalty at the earliest possible rank. This bounds every peak and trough from above. If even the sum of the upper bounds on the maximum and minimum is strictly negative, every subset in that box is ineligible. Keep unclassified subsets in the denominator bound, including ties and repeated blocks. All divisions round outwards.

For the closer c000009 comparison, refine with two ranks in blocks of five and the third rank free. If the last hit is nonpositive, increasing its rank increases its weight. Otherwise all hits are positive and increasing the first rank decreases its weight. Both operations can only decrease the cumulative fraction bounds and increase the corresponding miss penalty. Binary search finds a certified negative suffix. The two cases are disjoint. The audit includes 249 small controls against full rational walks.

This gives upper bounds of 204,278,271,272 eligible CD8 triples, 41,381,880 B-cell pairs and 159,852,444,756 naive CD4 triples. Dividing the exact numerators by these upper bounds proves the last column for decimal inputs. The same argument with fgsea-rescaled integers gives lower bounds 5.55037e-6, 4.83303e-8 and 3.37502e-5. These are statements about the ideal fixed-rank nulls with the audited weight conventions. They do not assert that floating-point scores or every Monte Carlo run equal those ideal probabilities.

### Independent precision and reference checks

Five million independent draws per triple ranking place the conditional targets in denominator-only Wilson ranges 5.85338e-6 to 5.86473e-6 for CD8 and 3.38021e-5 to 3.38793e-5 for naive CD4. Direct simulation saw only 25 CD8 extremes and its interval missed the count. The two separate two-million-draw prefix-stratum checks remain in the report. The deterministic proof above does not rely on any simulated denominator.

Across seeds 400000 to 400127 and 500000 to 500127, all 1,280 estimates for five audited terms resolved and fell within a factor of three of their independent targets. These checks use native draws against the population targets. The strict fgsea comparison remains separate.

| Contrast | Relative RMSE, first range | Relative RMSE, second range | Intervals covering target, first | Second |
| --- | ---: | ---: | ---: | ---: |
| c000001 | 8.61% | 9.14% | 118/126 | 117/123 |
| c000002 | 2.50% | 2.86% | 124/128 | 118/128 |
| c000003 | 1.26% | 1.23% | 120/128 | 124/128 |
| c000007 | 0.76% | 0.79% | 124/128 | 119/128 |
| c000009 | 1.75% | 1.63% | 124/128 | 122/128 |

Seven c000001 estimates took the permutation route and have no multilevel interval. All four stratified targets used at most 75,130 evaluations per estimate in the two ranges. The PBMC runs repeated the native outputs identically at each budget.

| Budget | Pass | Fail | Non-comparable | Unavailable | Multilevel significance agreement | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Standard | 231 | 3 | 18 | 0 | 157/159 | 0 |
| High precision | 234 | 0 | 18 | 0 | 159/159 | 0 |

The sensitivity run used 20,000 initial draws, 1,024 particles, 16 replicates, ten million evaluations and R sample size 1,001. Neither this run nor non-comparable checks count toward the standard gate. The synthetic strict R suite passed 60 checks with seven non-comparable. Deliberately corrupted expectations failed 18 checks. GSEApy 1.3.2, PyFgsea 0.2.0 and the 26-command live SCG integration check also ran successfully.

## Exact calibration

The independent integer-walk oracle and the coverage decision are unchanged. Each term and route with at least 100 resolved multilevel estimates must cover the exact target in 90% to 99% of those estimates and have a Wilson interval containing 95%. The checker also verifies the new direct endpoints using binomial masses and the log-replicate bounds using independent t quantiles. Shared term estimates and overlapping routes make the tests dependent. All previously eligible checks remain present. All routed multilevel attempts resolved in all three ranges.

| Start, 128 seeds | Adaptive | Fixed pilot | Varying pilot | 16 replicates | Total | Previous total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 100000 | 17/18 | 19/20 | 19/20 | 20/20 | 75/78 | 72/78 |
| 200000 | 17/18 | 20/20 | 19/20 | 20/20 | 76/78 | 76/78 |
| 600000 | 18/18 | 20/20 | 20/20 | 20/20 | 78/78 | Unmeasured |

The first range missed unweighted signed NearTail with a fixed pilot (116/128) and positive-skew Top on both adaptive and varying routes (115/128). The second missed quadratic negative BottomFour on both adaptive and varying routes (128/128, previously 127/128). Passing counts for 128 resolved estimates are 117 to 126. The third range was added before inspecting its results. It cannot replace either earlier range.

The separate 2,048-seed follow-up starting at 300000 passed seven of eight cases, previously six. Weak improved from 1,977 to 1,963 covered, and varying-pilot Top from 1,923 to 1,934. The unweighted positive TopThree with 16 replicates now overcovers at 1,967/2,048, above the allowed 1,964. The interval model remains experimental. These observations do not establish a general 95% guarantee.

The 512 BH family simulations at 0.05 gave multilevel mean false discovery proportions of 0.0625 for independent nulls, 0.046875 for overlapping nulls and 0.0549 for mixed tied sets with power 0.8164. The constrained mixed family had 841 unresolved hypotheses and zero power. Its zero observed false discovery proportion gives no useful evidence of calibration.
