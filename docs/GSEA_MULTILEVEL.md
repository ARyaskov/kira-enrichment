# Adaptive multilevel inference

The experimental multilevel method uses simple permutations first. If fewer than ten of the initial conditional draws reach the observed score, it estimates the same tail probability with sequential Monte Carlo. A pilot defines strict score levels independently of the estimating replicates. The estimator multiplies conditional survival fractions in log space. Within each level, multinomial resampling and lazy symmetric swaps produce restricted transitions. The final event includes scores equal to the observed score.

Weighted inference rounds generated and observed scores to the nearest multiple of 2^-42 before comparing thresholds. The same score order controls permutation tails, pilot levels, resampling, replicate tails, and estimate reuse. This prevents small floating-point differences from splitting many mathematically tied weighted scores across an inclusive threshold. Raw ES and leading edges still use the original sparse score. Unweighted inference keeps the order of the integer-scaled running-sum scores without rounding.

Estimates carry levels, evaluation counts, reuse, probability and log probability, and uncertainty when available. The reported log uncertainty is a delta-method standard error from independent replicates. It has a different definition from fgsea's log2err. Budget exhaustion, a stalled pilot, and insufficient precision produce explicit unresolved statuses.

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

The exact tests and pinned GSEApy and PyFgsea comparison exercise selected synthetic nulls. Large-rank and biological validation, R fgsea comparison, GSEA FDR calibration, and interval coverage beyond these fixtures remain release requirements.
