# Enrichment score

At each projected hit, add its normalized weight. Each miss subtracts one divided by the number of misses. For weight exponent zero, hits have equal weight. For positive exponents, the implementation rescales magnitudes before exponentiation and falls back to relative log weights when needed. A zero total of hit weights is flagged and uses a uniform walk.

Because miss increments are constant, extrema occur around hit positions. The score algorithm calculates those extrema directly, with independent tests against a full rank walk. Empty and full projected sets are ineligible. The standard score preserves the sign of the larger absolute excursion and treats a tolerance-level tie as zero. Explicit positive and negative scoring use their directional extrema.
