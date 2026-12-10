# Complete rankings

Supply a two-column RNK, TSV, or CSV with one canonical gene and finite statistic per row. An optional header is `gene_id` and `score`. The separately supplied universe anchors completeness. Missing, duplicate, and extra genes are rejected after identifier mapping.

Positive and negative meanings depend on the supplied contrast. A signed Welch statistic or appropriately oriented Wilcoxon z-score can serve as a ranking statistic. A p-value rank, absolute score, or selection priority generally cannot. The CLI does not reconstruct scores from truncated marker output.

Scores sort descending. Ties sort by canonical gene key, which follows lexical canonical names. A tie count is reported, but there is no automatic tie sensitivity sweep. Nonfinite values and degenerate constant rankings fail validation. With a positive exponent and all projected hit scores zero, the native engine uses a flagged uniform hit weight.
