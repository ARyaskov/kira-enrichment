# Overrepresentation analysis

For each projected term, N is the universe size, K is the effective term size, n is foreground size, and k is the overlap. The native default tests Pr(X >= k) under the hypergeometric distribution with these margins. Less tests Pr(X <= k). The Fisher two-sided alternative sums tables of probability at most that of the observed table, with an explicit small log-space tie tolerance.

Expected overlap is nK/N. Gene ratio is k/n, background ratio is K/N, fold enrichment divides the first by the second, and rich factor is k/K. Odds ratio is the sample cross-product estimate. A zero denominator with a nonzero numerator is flagged as infinite, while two zero products make the estimate undefined. Confidence intervals and conditional odds ratios are unavailable.

Term size filters apply after background projection. Including zero-overlap terms in the native testing family makes the correction independent of an enrichment result's foreground overlap. Per-collection correction is optional. Classical hypergeometric results do not estimate pathway activity, causality, or statistical independence between overlapping terms.
