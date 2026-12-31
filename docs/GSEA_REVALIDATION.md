# Multilevel GSEA revalidation

This historical study predates edge stratification. See [the latest independent validation](GSEA_TAIL_BOUNDS.md) for current results.

The standard-budget PBMC3k comparison and the nominal interval gate both fail. Simple inference remains the default. The [estimator description](GSEA_MULTILEVEL.md) explains the changes. The [initial validation](VALIDATION_0.2.0.md) and its measurements remain available. [Reproduction commands](../validation/README.md) cover both budgets, the independent tail oracles and the exact calibration runs.

## Two initial discrepancies

The original binary at `33b723d` reproduced both discrepancies on the pinned rankings with native seed 42 and fgsea seed 104760. Projected membership, sign, size, ES within 1e-12 and ordered leading edges agreed for both terms. The two other R seeds passed. These were probability discrepancies. Input ties make other terms non-comparable.

* For c000001, the original adaptive path used 20 exceedances among 574 negative draws to choose the permutation route and to report 21/575 = 0.036522. Reusing the count selects larger estimates near the threshold. Counting error also matters at this sample size. The separate screen observed 15 exceedances and the new precision rule sent this term to splitting. Its estimate now agrees with all three R seeds.
* For c000002, the original splitting estimate was 5.19651e-6. The low-budget R result of 1.58056e-6 is 3.71 times below the independently estimated conditional tail. Matching the independent target exactly would still fail the threefold comparison. The revised native estimate at seed 42 is itself 54% above that target. The seed sweep below quantifies this variability.
* Two size-two tails could stall. Proposals drawn from 13,713 positions rarely moved the few extreme hits. Proposing only edge ranks also missed distant low-weight members. The revised symmetric mixture moves both. For c000007, the leading pair and the first rank paired with the zero-weight rank both attain ES=1. Resolving this term exposes an additional failure against R seed 104760.

### Independent nulls

The [triple audit](../validation/pbmc_tail_oracle.py) uses an integer inequality counter with an inclusive rational threshold. Reversing the negative ranking orients the target upwards. A peak above one half dominates any negative excursion. The counter partitions triples by the number of hits in the possible peak prefix. It passed 462 small threshold cases covering 46,309 brute-force triple checks.

Of 429,685,957,736 triples, 6,663,262,574 and 1,133,860 reached the two respective thresholds on decimal weights. Five million independent draws per contrast estimated the sign denominators. The resulting 95% Wilson ranges for conditional p were 0.0269993–0.0270401 and 5.85338e-6–5.86473e-6. These ranges describe only denominator sampling error. Repeating the calculation with integer-rescaled weights and inclusive signs gave 0.0270190 and 5.85877e-6. Neither convention explains the discrepancy.

The crude direct CD8 control observed 25 extremes in five million triples. Its interval missed the counted target. This negative result is retained alongside separate samples of two million triples per one-hit and two-hit prefix stratum. The stratified checks included the counted fractions in both weight models. The [oracle output](../benchmarks/pbmc-tail-oracle.json) records the individual counts and seeds. The [pair audit](../validation/pbmc_sensitivity.py) enumerated all 94,016,328 pairs for each of the two additional terms. It found 111/55,743,302 and 2/40,248,145 in the positive conditional nulls.

### Matched PBMC3k runs

The [paired report](../benchmarks/pbmc-recheck.json) retains both runs, the three R seeds per audited term, every failure and the per-contrast counts. The table shows R seed 104760. The other seeds were 104802 and 104878.

| Contrast and signature | Independent target | Native | fgsea | Native high precision | fgsea high precision |
| --- | ---: | ---: | ---: | ---: | ---: |
| c000001 Naive_CD4_T_cells | 0.0270197 | 0.0267065 | 0.0107253 | 0.0270648 | 0.0295013 |
| c000002 CD8_T_cells | 5.85905e-6 | 9.02408e-6 | 1.58056e-6 | 5.42201e-6 | 4.34646e-6 |
| c000003 FCGR3A-positive_monocytes | 1.99127e-6 | 1.88519e-6 | 1.06683e-6 | 1.96120e-6 | 1.82355e-6 |
| c000007 B_cells | 4.96917e-8 | 4.84512e-8 | 9.68432e-9 | 5.29171e-8 | 6.13934e-8 |

Both runs used SCG `1f6de17`, the same nine contrasts, rank hashes, native seed, R seeds and factor of three. Each repeated native analysis gave identical scientific rows. The standard run used 1,000 initial draws per engine, 128 particles, 8 replicates and fgsea sample size 101. The sensitivity run used 20,000 initial draws, 1,024 particles, 16 replicates, an evaluation cap of ten million and fgsea sample size 1,001. NES tolerance tightened from 0.358 to 0.08. Simple results used the original budget throughout.

| Run | Passed | Failed | Non-comparable | Unavailable | Multilevel significant decisions matching | Unresolved multilevel rows | Stage seconds | Largest stage RSS, bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Standard | 232 | 2 | 18 | 0 | 157/159 | 0 | 54.38 | 742998016 |
| High precision | 234 | 0 | 18 | 0 | 159/159 | 0 | 81.57 | 672153600 |

The 18 non-comparable checks concern clusterProfiler projection and absent GO annotations. Within fgsea, only 159 of 243 term/seed comparisons had matching inputs and score evidence. Simple significance decisions matched in 158/159. The higher-budget experiment cannot supersede the original gate. Workloads overlapped, so stage times and RSS are indicative.

For seeds 400000–400127, a kernel proposing only from the combined low-weight and edge region in its local moves resolved 101/128 B-cell estimates. The resolved mean was 14.79% low. Reserving a separate edge proposal resolved 128/128 with mean error -2.16%. On the disjoint 500000–500127 range, all 512 estimates for the four terms were resolved and within a factor of three of their independent targets. Mean relative errors in table order were -0.25%, +0.40%, +0.72% and -0.93%. These are small-set checks on fixed ranks. They do not establish general equivalence with fgsea or biological validity.

## Calibration and power

The [recheck data](../benchmarks/gsea-recheck.json) retain the exact 0–127 baseline, both 128-seed suites, targeted 2,048-seed cases and family simulations. The original 90%–99% empirical coverage rule and a Wilson interval containing 95% both apply at 100 or more resolved multilevel estimates per term and route. All 75 previously eligible checks remain. Three more became eligible. Tests are dependent across shared estimates and repeated routes. Counts describe diagnostic checks, never independent trials pooled across terms.

The baseline took 16.76 s with peak driver RSS of 30,900,224 bytes. The first and second full suites took 84.06 and 84.02 s with peak driver RSS of 35,979,264 and 35,569,664 bytes. The family simulation took 124.65 s with peak driver RSS of 31,883,264 bytes. These are concurrent macOS arm64 measurements of the Python drivers using wait4. RSS excludes child processes.

The seven-setting baseline produced 2,048 multilevel estimates. Of these, 2,047 were within a factor of two of the exact result. One TopSix estimate missed that diagnostic. A one-sided threshold of zero has probability one and is checked directly. Balanced standard scores remain unresolved. In the two full suites, all 2,305 and 2,304 adaptive multilevel attempts resolved.

| Route | Original normal, 100000 | Revised normal, 100000 | New bounds, 100000 | Revised normal, 200000 | New bounds, 200000 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Adaptive | 9/15 | 8/18 | 17/18 | 10/18 | 17/18 |
| Fixed pilot | 10/20 | 8/20 | 18/20 | 9/20 | 20/20 |
| Varying pilot | 11/20 | 9/20 | 19/20 | 12/20 | 19/20 |
| Sixteen replicates | 16/20 | 16/20 | 18/20 | 16/20 | 20/20 |
| Total | 46/75 | 41/78 | 72/78 | 47/78 | 76/78 |

The small number of independent replicates makes normal critical values unreliable. Replicate jackknife log bounds with Student t critical values improve coverage at the cost of wider intervals. Across adaptive terms the median of median probability widths rose from 0.000807 to 0.000986 on the first range. The weak upper-boundary term has no actual splits. Treating its iid indicators as binomial observations avoids estimating a tiny variance from eight population averages. Wilson coverage there rose from 111/128 to 125/128 on the varying-pilot run.

The first range still missed six checks, including 114/128 for the skewed Top term. The fresh range missed twice on the same BottomFour estimates, with 127/128 coverage above the upper limit. The 2,048-seed follow-up at 300000 passed six of eight checks. Weak covered 1,977/2,048 (96.53%, Wilson 95.65%–97.24%). Its count distribution is discrete near one. Top covered 1,923/2,048 with varying pilots (93.90%, Wilson 92.78%–94.85%) and 1,960/2,048 with one fixed pilot. Conditioning on one schedule does not establish a general cure. Skew, discrete outcomes and pilot-dependent variance still limit calibration. The bounds are experimental Monte Carlo diagnostics.

Across 512 family trials, mixed tied multilevel power increased from 63.02% to 81.64% with FDR 5.49% (Monte Carlo SE 0.86 percentage points). Unresolved terms decreased from 274 to 135, including 128 level limits. The low-budget case had 841 evaluation limits and zero power. Independent-null FDR was 6.25% (SE 2.15 points). These trials cannot establish a universal FDR bound.

## Regression checks

All 49 tests passed in each of the debug, release and no-default-feature configurations, including the documentation test. Formatting, workspace checks, Clippy with warnings denied in both feature configurations and API documentation passed. Live SCG integration executed 26 commands. R synthetic comparisons had 60 passes, seven non-comparable and no failures or unavailable checks. The corrupted reference control detected 18 failures and returned 1. GSEApy and PyFgsea checks passed. The release readiness check still rejects publication.
