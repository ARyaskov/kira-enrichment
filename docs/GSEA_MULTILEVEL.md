# Adaptive multilevel inference

Simple permutations are the default. The experimental multilevel method first draws the same size-matched permutation samples. If the selected direction has samples and fewer than ten reach the observed score, multilevel estimates the same tail mass with sequential Monte Carlo. A pilot defines strict score levels independently of the estimating replicates. The final event includes scores equal to the observed score.

Weighted inference rounds generated and observed scores to the nearest multiple of 2^-42 before comparing thresholds. The same score order controls permutation tails, pilot levels, resampling, replicate tails, and estimate reuse. This prevents small floating-point differences from splitting many mathematically tied weighted scores across an inclusive threshold. Raw ES and leading edges still use the original sparse score. Unweighted inference keeps the order of the integer-scaled running-sum scores without rounding.

### Estimator and budget

The initial population uses uniform subsets of the projected set size. Standard signed scoring conditions on the observed sign by rejection. At each fixed pilot level, a replicate multiplies its estimate by the surviving fraction and resamples survivors with replacement. Each mutation chooses a member and an absent gene uniformly and reverses a proposal outside the specified level. The proposal is symmetric and the lazy self-loop makes the restricted transition aperiodic. A disconnected or slowly mixing level can still limit exploration. At the last level the replicate counts the inclusive event. A replicate with zero survival contributes zero mass to the arithmetic mean.

Conditional on successfully obtaining independent pilot levels and ideal uniform random draws, the fixed-level particle estimator uses a sequence of invariant kernels. Its target mass is independent of the chosen level schedule. Gene set size, ranking, sign convention, seed and target determine the deterministic analysis streams. Replicates have distinct streams and independent particle populations conditional on the pilot. Particles inside a population share ancestors, so their survival indicators do not supply independent uncertainty observations. Sets of the same size, direction and rounded target share the same estimate and therefore have dependent errors.

The score evaluation budget covers the pilot and all estimation replicates. It includes rejected initial samples and evaluated swap proposals. Lazy self-loops require no score evaluation. Initial permutations are accounted for separately. Particle membership and level budgets also apply. A budget limit or a stalled pilot ends the work at the corresponding limit. The algorithm does not retry with a different seed, and does not publish a point estimate from partially completed replicates. The memory limit applies to estimated private null workspace, with the database, ranking and retained results outside its scope.

### Outcome fields

| Field | Interpretation |
| --- | --- |
| `inference_route` | No route, permutation or multilevel |
| `computation_outcome` | Estimated, unavailable direction, insufficient tail draws, permutation resolution, evaluation budget exhausted, level budget exhausted, particle membership budget exhausted, pilot stalled, insufficient precision or representational underflow |
| `uncertainty_reliability` | Unavailable, binomial diagnostic or experimental delta method |
| `adjusted_probability_underflow` | A finite adjusted log probability whose exponential is unrepresentable |
| `multilevel_replicates_completed`, `multilevel_replicates_nonzero` | Completed replicates and the subset with positive final mass |

The library exposes enum values and the CLI uses their snake-case names in JSON and TSV. Summaries count unresolved hypotheses by the absence of a log probability. These hypotheses occupy a neutral p=1 slot for multiple-testing correction and retain empty probability fields. For underflow, the log probability remains available for correction and significance decisions. The reported natural-log standard error applies the delta method to the arithmetic mean of independent replicate estimates. It differs from fgsea's log2err. This uncertainty measure is diagnostic and has no confidence-interval guarantee.

## Exact enumeration calibration

The [calibration script](../tools/calibrate_gsea_multilevel.py) generates synthetic rankings and calls the normal CLI. Its independent oracle walks every gene position for every possible hit subset. The walk uses integer steps and groups rational scores without a floating-point tolerance. It checks one-sided and sign-conditional tails and uses perfect squares as the input magnitudes for the square-root weighting oracle.

```sh
cargo build --release --locked --bin kira-enrichment
python3 -B tools/calibrate_gsea_multilevel.py target/release/kira-enrichment --seeds 128
```

Seven settings with 20 terms and 128 seeds each produced 2,560 result rows. These included 1,708 multilevel estimates, 596 simple estimates, and 256 expected no-direction rows. No unexpected unresolved estimate occurred within this fixture matrix. Among terms with multilevel estimates, conditional mean relative bias ranged from -1.93% to +1.53%. All reported multilevel estimates were within a factor of two of their exact probabilities. Counts are by term and seed. Two terms intentionally share an estimate, so the corresponding rows are dependent.

| Fixture | Convention and weight | Example exact p | Multilevel estimates | Approximate 95% log interval coverage |
| --- | --- | ---: | ---: | ---: |
| Six top-ranked hits out of 27 genes | Positive, 0 | 0.000003378 | 128 | 117/128 |
| Five top-ranked hits out of 24 genes | Positive, 0 | 0.000023527 | 128 | 108/128 |
| Five bottom-ranked hits out of 24 genes | Negative, 0 | 0.000023527 | 128 | 113/128 |
| Four top-ranked hits out of 24 genes | Standard, 0 | 0.000200240 | 128 | 113/128 |
| Discrete weighted tie with tied ranks | Standard, 1 | 0.009150552 | 125 | 110/125 |
| Weighted bottom four out of 24 genes | Negative, 2 | 0.001411632 | 128 | 122/128 |
| Square-root-weighted top three | Positive, 0.5 | 0.003458498 | 128 | 113/128 |

The approximate log intervals use `log(p estimate) ± 1.96 × reported log standard error` as a diagnostic. Coverage is conditional on the multilevel route producing a result. Among the 13 term rows with at least 100 multilevel estimates, coverage ranged from 84.4% to 95.3%. Several Wilson intervals exclude 95% on the low side. The configured standard error and a normal quantile therefore do not support generally calibrated 95% interval claims. The [machine-readable results](../benchmarks/gsea-multilevel-calibration.json) include the conditional count, Wilson interval, relative bias and its Monte Carlo standard error, exact null denominator, and evaluation range for every term.

Two additional controls exercise intentional behavior. With a limit of three evaluations, the multilevel route stops at three evaluations and returns no p-value. The sibling simple route reports its permutation resolution limit. In the weighted tie control, the exact ES is 0.7 for both four-hit sets and the exact inclusive conditional p-value is 1,644/5,792. The CLI displays 0.7 and 0.7000000000000001 and counts 3,156 exceedances for both sets in the 20,000-permutation run. With 32 initial draws, both sets reuse a multilevel result of 0.28910.

## Held-out uncertainty and family simulations

The independent exact oracle compares the original normal-delta diagnostic with two alternatives. Both use a Student t critical value with one fewer degree of freedom than completed replicates. One applies the t critical value to the log-scale delta-method standard error. The other computes the interval for the replicate mean in probability space and clips to [0,1]. Log transforms of clipped bounds are unbounded below when the lower probability bound is zero. The Student t calibration assumes approximately normal replicate means and an informative sample variance. Rare events, skew, shared ancestry inside replicates and resolution-dependent reporting can all violate the approximation.

The full exact suite evaluates seeds 100000 through 100127, disjoint from the original 128 seeds. It compares the adaptive decision path with forced multilevel inference using varying pilots, one independently chosen fixed pilot per target, and 16 replicates instead of 8. Forcing the route reveals cases selected out by the permutation screen. Fixing the pilot controls threshold variation for that one schedule. Increasing replicate count probes the effect of variance estimation with a small sample. The fixed pilot suite does not estimate every possible threshold schedule. Coverage is evaluated separately by term and route and reports the unconditional fraction of attempts that produced an interval covering the truth. Outcomes retain unresolved attempts and track cost by score evaluations. Shared estimates are never treated as independent terms in a pooled coverage claim.

Before running the holdout, the diagnostic criterion required conditional coverage between 90% and 99%, with a Wilson interval covering 95%, for each term and route with at least 100 usable estimates. Widths and coverage are reported together. This criterion is for investigating the uncertainty estimates on these exact finite nulls. The production output retains the experimental delta-method estimate and does not report confidence interval bounds.

The family simulations extend this check to rankings of 768 and 1,536 genes with tied and unmatched ranks, overlapping null terms, both tail directions, a strongly unbalanced score distribution, several weight exponents and set sizes, and a low-budget configuration. Each null term is marginally uniform over all positions. Shared random hits induce dependence without changing that marginal null. Injected alternatives concentrate a fixed fraction of their members near the appropriate tail. Per-trial false discovery proportions are false rejections divided by the larger of one and total rejections. The report averages those proportions and uses independent trials for Monte Carlo standard errors. Power includes unresolved alternatives in its denominator. An independent log-space BH computation checks every reported adjustment.

```sh
cargo build --release --locked --bin kira-enrichment --example gsea_multilevel_diagnostic
python3 -B tools/calibrate_gsea_multilevel.py target/release/kira-enrichment \
  --suite full --diagnostic-binary target/release/examples/gsea_multilevel_diagnostic
python3 -B tools/simulate_gsea_fdr.py target/release/kira-enrichment --suite full
```

Use `--suite smoke` for eight repetitions per configuration. Full simulations use 128 trials per scenario. They are diagnostic and cannot establish general FDR or power guarantees.

### Observed holdout results

The [full exact holdout](../benchmarks/gsea-multilevel-holdout.json) ran on macOS 27.0.1 arm64 in 150.26 seconds with 29,114,368 bytes maximum resident set size reported by `/usr/bin/time -l`. It covered 23 terms with 128 seeds each and four routes. The adaptive route attempted multilevel for 1,944 term and seed pairs and resolved 1,943. One deep-tail pilot stalled. Across well-sampled adaptive terms, conditional mean relative bias ranged from -2.16% to +2.03%.

| Route | Normal interval checks met | Log Student t checks met | Probability Student t checks met |
| --- | ---: | ---: | ---: |
| Adaptive | 9/15 | 15/15 | 14/15 |
| Isolated with varying pilots | 11/20 | 19/20 | 18/20 |
| Isolated with one fixed pilot | 10/20 | 16/20 | 16/20 |
| Isolated with 16 replicates | 16/20 | 18/20 | 16/20 |

The normal interval covered 85.2% to 94.5% of resolved adaptive estimates for terms with at least 100 estimates. Log Student t increased that range to 92.2% to 96.9% with a median absolute interval width across those term summaries of 0.000687, up from 0.000568. The forced analysis of the positive-skew weak term, whose exact p-value is 0.995842, covered only 86.7% under both interval methods with eight replicates. Sixteen replicates reached 93.0% for that term at roughly 1.9 times the mean score-evaluation cost. The weighted discrete tie showed 89.1% coverage with the log Student t interval under the fixed pilot, compared with 95.3% under varying pilots. The results associate undercoverage with multiple factors. Neither holding the pilot fixed nor increasing replication eliminated failures, and adaptive selection hid several weak-tail cases. No candidate met every prespecified check.

The [family simulations](../benchmarks/gsea-family-simulations.json) ran 512 trials in 131.25 seconds with 30,916,608 bytes maximum resident set size. The following estimates use percentage points for both results and their Monte Carlo standard errors.

| Scenario | Simple FDR | Multilevel FDR | Simple power | Multilevel power | Multilevel unresolved |
| --- | ---: | ---: | ---: | ---: | ---: |
| Independent null | 3.91 ± 1.72 | 6.25 ± 2.15 | | | 2 |
| Overlapping tied null | 6.25 ± 2.15 | 4.69 ± 1.88 | | | 0 |
| Mixed tied signed | 4.81 ± 0.76 | 5.10 ± 0.95 | 98.70 ± 0.40 | 63.02 ± 0.69 | 274 |
| Mixed unbalanced with low budget | 3.19 ± 0.67 | 0.00 ± 0.00 | 100.00 ± 0.00 | 0.00 ± 0.00 | 792 |

The mixed tied multilevel run reached the level limit 273 times. The low-budget case reached its 900-evaluation limit 792 times. Zero observed false discoveries under that limit coincide with zero power. At the independent null, the GSEA family simulation is too small to establish a calibrated FDR bound near 5%. The synthetic data do not establish performance under biological gene dependence.
