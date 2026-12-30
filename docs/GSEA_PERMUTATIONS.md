# Sparse scores and simple permutations

Sorted hit positions provide the extrema immediately before and after a hit. Miss runs have a fixed decrement, so scanning each intervening rank is unnecessary. Hit weights are proportional to the absolute ranking score raised to the selected exponent. Weighting zero gives the classical unweighted walk. The standard direction takes the extremum of larger absolute magnitude, with balanced extrema recorded as no direction. One-sided scoring modes are available.

A size-conditioned null contains uniform samples without replacement. Floyd sampling and complement sampling avoid shuffling the full universe for small sets. SplitMix64 uses bounded rejection draws and derives streams from the seed, ranking, size, score convention, and algorithm. The sorted per-size null buffer is reused only within an analysis with that exact ranking and scoring setup. Independent size groups can run in parallel. The CLI exposes `--threads`.

Provenance records requested and actual workers. The effective limit is the number of distinct tested set sizes. The workspace limit estimates private sampling scratch and excludes retained results, the ranking and the database.

Standard-mode nominal p-values and NES use the same-sign null. The p-value estimate is (e+1)/(m+1) for e extremes and m relevant draws. Zero exceedances receive a resolution status and a one-sided upper bound. The null does not preserve gene expression correlation; phenotype permutations are not implemented. Positive leading edges are prefixes of ranked hits. Negative leading edges are ordered from the negative end toward the trough.

Adaptive multilevel inference uses an independent screen of equal size for route selection. The displayed tail counts and NES always use the estimation stream. The JSON and TSV fields describe the inference route, computation outcome and reliability of uncertainty separately. The resolution limit is a finite estimate with a dedicated outcome. A direction with no draws has an unresolved estimate and an insufficient-tail-draws outcome. See [Adaptive multilevel inference](GSEA_MULTILEVEL.md) for the experimental route and uncertainty calibration.
