# Multilevel GSEA calibration audit

**Experimental. The strict gate remains open.** Short-run coverage counts fluctuate. The unadjusted product interval also has a reproducible directional error. An analytic correction reduced this error by about two thirds in two independent experiments. A smaller systematic imbalance remains. It leaves the probability estimate, standard error, random streams, budgets, pilot and multiple-testing procedure unchanged. The [machine-readable audit](../benchmarks/gsea-calibration-audit.json) preserves failed rows. See [reproduction](../validation/README.md#calibration-audit-and-independent-confirmation) and the [unadjusted baseline](GSEA_INTERVAL_CALIBRATION.md). The three [standard-budget PBMC3k discrepancies](GSEA_TAIL_BOUNDS.md) remain documented. This investigation did not rerun fgsea.

## What would fluctuate under a calibrated method?

A row needs at least 100 resolved multilevel draws, empirical coverage from 90% through 99% and a two-sided 95% Wilson interval containing 0.95. The separate audit inverts the score test. For 128 draws the allowed counts are 117 through 126. The exact binomial probability of falling outside this range under independent 95% coverage is 0.038054. Two of the 312 eligible rows used 127 draws, with allowed counts 116 through 125 and failure probability 0.037134. The expected number of failures is 11.87. Linearity of expectation does not require independence across rows. A binomial test treating all 312 rows as independent would be inappropriate.

The [discovery plan](../validation/gsea_calibration_plan.json) fixed two disjoint 8,192-seed blocks per setting, starting at 1000000 and 2000000. Its seven historical follow-up rows represent six distinct calculations. Both tied IDs share a single estimate. Adaptive Top and forced varying-pilot Top share estimation streams when routed. The audit keeps all original gates, checks both tied IDs and verifies the adaptive CLI against forced output for the first 128 seeds of each block. The long study estimates the isolated law. Adaptive selection is still tested separately in the short suites. Each block uses the original 128 particles, replicate counts and pilot policy.

For the six settings, 27 of 768 disjoint 128-draw subblocks missed the original gate before correction. Across 128 aligned groups, 103 had no miss, 23 had one and two had two. The expected count under 95% coverage is 29.23. The subblocks reuse the discovery data and do not constitute additional trials. On paired Top seeds the two pilot policies disagreed about coverage on 1,362 trials, split 667 to 695 (exact McNemar p = 0.464). There is no strong evidence of a pilot effect on overall coverage here.

## Systematic component

Each block was compared with an exact finite-population target computed by independent enumeration. For each setting the combined diagnostic tests coverage against 0.95, each directional miss rate against 0.025 and relative mean error against zero. The first three use two-sided exact binomial tests. The mean uses a large-sample t test. Holm adjustment covers all 24 tests without assuming independence. A reproduced departure requires the same direction in both blocks. These diagnostics never alter a gate.

All six combined discovery coverage counts were in range. One individual block failed, with 7,832 of 8,192 covered for fixed-pilot unweighted TopThree (allowed 7,744 to 7,821). Its intervals fell entirely below truth 166 and 159 times, or 325/16,384 combined (1.984%, Holm p = 0.00032). They fell entirely above truth 440 times. No relative mean error met the reproduced-departure criterion. A pooled exploratory contrast, averaging settings within each seed, gave 0.420 percentage points more misses above than below truth (95% interval 0.280 to 0.560). Aggregate coverage was 95.193% (95% interval 95.057% to 95.330%). Thus a small conservative component and an imbalance can coexist with ordinary sampling fluctuations.

For a fixed pilot and independent log replicates, n times the covariance between sample mean and unbiased sample variance equals the third central moment of a replicate. Dividing by the mean variance to the power 3/2 estimates standardized skew. This gives about -0.114 for fixed Top and -0.222 for fixed unweighted TopThree. The audit reports the standard error of the cross-product with the scale held fixed, suitable for testing zero covariance. A random pilot mixes different conditional moments, so this diagnostic is restricted to fixed pilots. The unadjusted conditional pivot assumes zero log skew. The numerical oracle found no discrepancy in the model inversion.

## Leading correction

Let n be the number of positive replicates, m their mean log probability, v their unbiased log variance and L the number of cuts plus the final survival event. For a binomial survival fraction with M particles and probability q, set a = (1-q)/q. Expanding the logarithm gives leading variance a/M and third cumulant -a(1+2a)/M². Adding cumulants over L independent equal stages gives the ratio K = (2 + 1/a)/L of negative third cumulant to squared variance. The implementation estimates q by exp(m/L). Equal survival is a working approximation. Ties, variable cuts, correlated descendants and the final inclusive threshold can break it.

For a conditional lognormal endpoint m+d, use

```text
h = 2 + 1/(n-1)
adjusted endpoint = m + d - K (v/n + h d²)/6
```

To obtain the coefficient, write a standardized normal draw as Z and expand a log replicate as `mu + sigma Z - K sigma^2 (Z^2-1)/6`. The log of the target mean is `mu + sigma^2/2` to this order. At small spread the base endpoint offset is b times the sample standard deviation to leading order, with b the signed Student quantile divided by sqrt(n). Write S for the sample standard deviation of the Z draws. At the limiting endpoint boundary the normal sample mean equals -bS. Odd centered residual moments average to zero by reflection. Expanding the sample mean, sample standard deviation and correction on this boundary leaves a perturbation proportional to

```text
1 - [1 + (h-1)b²] S².
```

Weighting the chi-square law of (n-1)S² by the normal density at -bS gives conditional mean S² equal to (n-1)/(n-1+n b²). The perturbation averages to zero for the stated h. This is a leading-order argument. The implementation uses the actual conditional offsets, preserving their asymmetry. During discovery we also examined an equal translation based on the small-spread Student limit. That variant increased overcoverage in the skewed fixed-pilot example. The [confirmation plan](../validation/gsea_confirmation_plan.json) fixed the endpoint-specific formula before drawing confirmation data. No fitted coefficients, term-specific rules or changes to tail probabilities are used.

The derivative with respect to the offset is 1 - Kh d/3. If it is nonpositive at the upper endpoint the original pair is retained. Bounds still include the point estimate and are capped at log(1). Direct binomial observations, weighted sums over edge strata, two-replicate intervals and extinctions keep their existing methods. The adjustment has no exact finite-sample guarantee.

## Original checks after the correction

| First seed | Before | After | Median ratio of probability widths |
| --- | ---: | ---: | ---: |
| 100000 | 74/78 | 73/78 | 0.974 |
| 200000 | 78/78 | 76/78 | 0.973 |
| 600000 | 78/78 | 78/78 | 0.974 |
| 700000 | 75/78 | 74/78 | 0.973 |

All 368 term and route summaries matched on the non-interval quality metrics and evaluation counts. The strict count fell from 305 to 301 of 312. The same seven rows still failed. Four additional failures came from three settings. At 100000 fixed unweighted signed NearTail covered 116/128. At 200000 quadratic negative BottomFour covered 128/128 on adaptive and isolated varying-pilot routes. At 700000 unweighted signed NearTail with 16 replicates covered 116/128. The earlier square-root TopThree miss moved from 115 to 114. See the report for every changed count. No selection was made based on passing these ranges.

The 2,048-seed study still passed seven of eight. Fixed Top covered 1,972 compared with 1,973 before adjustment and an allowed maximum of 1,964. Its pre-adjustment two-sided exact p-value under 95% coverage was 0.00447. This is unusual even allowing for the eight comparisons. The original and corrected results on this range use the same draws, so their agreement is not replication. The disjoint discovery sample gave 15,599/16,384 for the original method (95.21%). This does not reproduce the magnitude of the old excess.

## Replay on the discovery streams

Replaying both blocks through the corrected binary reproduced all non-interval row hashes across 98,304 distinct estimates, including both IDs for shared estimates. The independent conditional CDF recovered all original counts from the new log moments. The signed imbalance fell from 0.420 to 0.051 percentage points. Fixed unweighted TopThree now had 361 misses below and 410 above. Its second block still failed, with 7,822 covered against a maximum of 7,821. Eleven of twelve blocks and all six pooled settings passed. These are paired development results. They do not count as confirmation.

## Independent confirmation

The two confirmation ranges start at 3000000 and 4000000. Each has 8,192 draws for each of the six settings. For each seed the comparison averages the signed miss across settings (+1 entirely above, -1 entirely below, 0 covered). The uncertainty calculation uses 16,384 independent seed units across blocks. The unadjusted decisions come from integrating the conditional density at the exact target on the same log moments. The audit checks for clipping and separately validates the inverse transformation of both corrected endpoints.

| Setting | Original below / above | Adjusted below / above | Adjusted coverage count | First block | Second block |
| --- | ---: | ---: | ---: | ---: | ---: |
| Positive-skew Top, 8 varying | 358 / 467 | 392 / 438 | 15554 | 7786 | 7768 |
| Positive-skew Top, 8 fixed | 363 / 429 | 394 / 397 | 15593 | 7783 | 7810 |
| Quadratic negative BottomFour, 16 varying | 331 / 427 | 368 / 403 | 15613 | 7788 | **7825** |
| Square-root TopThree, 16 varying | 363 / 426 | 406 / 403 | 15575 | 7809 | 7766 |
| Unweighted positive TopThree, 8 fixed | 325 / 475 | 372 / 447 | 15565 | 7786 | 7779 |
| Signed tied A and B, 16 varying | 338 / 439 | 388 / 424 | 15572 | 7809 | 7763 |

The original directional excess was 0.595 percentage points (95% interval 0.454 to 0.736). Both blocks independently showed this excess. The correction reduced it by 0.400 points (paired 95% interval 0.360 to 0.439). The reductions were 0.348 and 0.452 points in the separate blocks. Mean coverage changed from 95.177% to 95.085% (adjusted 95% interval 94.947% to 95.223%). All six combined counts passed the original gate of 15,511 to 15,619. Eleven of twelve block counts passed. Quadratic BottomFour in the second block exceeded the upper limit by four. None of the 24 setting-specific tests rejected after Holm adjustment.

The remaining signed difference was 0.195 points (95% interval 0.054 to 0.337). Its signs differed by block (+0.405 and -0.014 points). This aggregate signal warrants separate replication even though no single adjusted setting passes the diagnostic significance threshold. The [residual plan](../validation/gsea_residual_plan.json) therefore specifies a single further test of the adjusted contrast on two new ranges. It uses exactly the same binaries as confirmation.

## Follow-up of every original and new miss

The 4,096-seed suite starts at 900000. All seven original settings passed. Two additional NearTail settings passed. Quadratic BottomFour with eight replicates failed with excessive coverage, giving nine of ten overall. The eight-replicate and sixteen-replicate distributions are distinct. They share some simulation streams, so the counts should not be pooled.

| Setting | Replicates | Pilot | Below | Above | Covered, required 3864 to 3918 |
| --- | ---: | --- | ---: | ---: | ---: |
| Positive-skew Top | 8 | Varying | 100 | 86 | 3910 |
| Positive-skew Top | 8 | Fixed | 110 | 110 | 3876 |
| Quadratic negative BottomFour | 8 | Varying | 88 | 77 | **3931** |
| Quadratic negative BottomFour | 16 | Varying | 93 | 97 | 3906 |
| Square-root positive TopThree | 16 | Varying | 103 | 98 | 3895 |
| Unweighted positive TopThree | 8 | Fixed | 92 | 99 | 3905 |
| Unweighted signed NearTail | 8 | Fixed | 115 | 88 | 3893 |
| Unweighted signed NearTail | 16 | Varying | 100 | 105 | 3891 |
| Weighted signed DiscreteTieA | 16 | Varying | 89 | 106 | 3901 |
| Weighted signed DiscreteTieB | 16 | Varying | 89 | 106 | 3901 |

A separate check used two fresh 8,192-seed blocks for every newly added setting that failed this longer suite. Only eight-replicate quadratic BottomFour qualified. It covered 7,802 and 7,786 draws starting at 7000000 and 8000000, respectively. Both blocks and the total of 15,588 passed. The excess at 900000 did not recur. The two original route failures and the 4,096-draw failure remain in the report.

## Final independent test of residual imbalance

The [residual plan](../validation/gsea_residual_plan.json) was fixed after confirmation and before drawing the two final blocks, starting at 5000000 and 6000000. The primary statistic is the mean within-seed signed miss after correction. Both block estimates were positive (+0.151 and +0.183 percentage points). The combined estimate was **+0.167 percentage points** (95% interval +0.024 to +0.309). This meets the prespecified definition of a reproducible residual. The corresponding original imbalance was +0.536 points. The paired reduction was 0.369 points (95% interval 0.332 to 0.407). The corrected coverage was 95.107% (95% interval 94.970% to 95.244%). The original coverage was 95.200%.

Eleven of twelve individual blocks and five of six combined settings passed. Square-root positive TopThree with 16 replicates covered 7,855 and 7,792 draws, or 15,647 of 16,384 combined. The first block and the combined count exceeded their upper limits. That setting had missed on the low side at 700000 and passed in both preceding large studies. In the final experiment no individual setting met the separate Holm criterion. That observation neither cancels the aggregate signal nor makes the failed gates pass.

**Interpretation.** The specific large excursions in total coverage did not repeat consistently in direction and magnitude. Fluctuation is a plausible explanation for much of the row-level failure pattern. The unadjusted interval also showed a small conservative tendency and systematic tail imbalance. The adjustment removed much of the directional error and reduced the conservative tendency, with a cost in short-run passes. The remaining aggregate imbalance is statistically detectable. The evidence cannot separate unequal survival, particle dependence and higher-order terms as causes of the residual. Applying an empirical multiplier from these draws would turn the final test into training data. The interval remains experimental.

## Controls and limits

The short-suite driver now protects all 78 previously eligible checks, including three absent from the first archive. The direction driver takes the union of current misses and all seven historical follow-ups. Losing a previously tested case, ignoring a linked tied target, changing resolution, changing point diagnostics or running with disabled assertions invalidates the corresponding audit. The baseline at seeds 0 through 127 and all four BH scenarios (128 trials each) matched the historical scientific results. This includes zero power in the budget-constrained scenario.

Rust computes conditional limits by Gauss-Legendre quadrature. Python inverts the increasing branch of the quadratic and independently integrates from the opposite direction with Clenshaw-Curtis weights. R computes the correction from binomial cumulants and checks both increasing and fallback cases. For three replicates the oracle uses a closed-form truncated exponential to avoid precision loss at a very distant upper limit. All 12 original and 32 additional reference pairs passed the log-scale tolerance of 1e-12. The verifier rejected all 120 corrupted endpoints or method flags.

The per-setting comparisons concern the tested ranked lists, scores, budgets and routes. The aggregate assigns equal weight to each distinct setting. Other mixtures can give different results. Measurement uncertainty for the simulation does not include biological variation. No missing result, earlier failure or disagreement with an external implementation is reclassified by a later experiment.
