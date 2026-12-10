# Normalized enrichment score

For a standard signed score, NES divides ES by the mean absolute null ES of the same sign and effective size. Explicit one-sided scoring uses its directional null. The normalizer and relevant draw count are emitted. A missing or degenerate normalizer yields a missing NES.

Simple and multilevel inference use the same simple-draw NES normalizer. Multilevel sampling targets the extreme nominal p-value instead of estimating a different denominator. NES comparisons require compatible ranking metrics, weighting, score conventions, and nulls.
