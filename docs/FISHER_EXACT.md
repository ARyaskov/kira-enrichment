# Fisher exact test

With fixed row and column margins, the conditional upper Fisher tail equals hypergeometric overrepresentation. The lower tail tests underrepresentation. The two-sided calculation sums all possible tables with probability no greater than the observed probability and uses a 1e-10 absolute log tie tolerance to accommodate rounding.

The sample odds ratio is the cross product of diagonal cell counts divided by the off-diagonal cross product. Infinite and undefined cases are separate output states. Conditional confidence intervals are unavailable. See [validation results](STATISTICAL_VALIDATION.md) for comparison with SciPy.
