# Algorithms

| Task | Implementation | Cost and tradeoff |
| --- | --- | --- |
| Identifier lookup | Binary search and exact alias postings | Ordered compact keys and explicit ambiguity. |
| Sparse overlap | Ordered intersection with asymmetric binary search | Visits the smaller side and uses monotone searches. |
| Dense overlap | Bitmap AND with AVX2 or NEON population count | Full bitmap width cost. Temporary term bitmap allocation is reused. |
| Exact p-values | Mode-anchored adjacent hypergeometric ratios | Linear in support width. Preserves extreme log probabilities. |
| Correction | Sort, monotone recurrence, restore input order | O(m log m) for sorted procedures. |
| GSEA score | Sparse hit extrema | O(k) for a projected set of k hits. |
| Simple GSEA | Reused size-specific null samples | Sampling uses O(min(k, N-k)) expected random draws. Score construction still visits hits. |
| Multilevel GSEA | Independent pilot and bounded fixed-level SMC replicates | Rare-tail effort depends on levels, particle count, and accepted transitions. |
| Theme reduction | Significance-ordered greedy representatives | Pairwise comparisons can dominate large sets of significant terms. |

See [ORA](ORA.md), [GSEA permutations](GSEA_PERMUTATIONS.md), [multilevel inference](GSEA_MULTILEVEL.md), and [performance](PERFORMANCE.md) for interpretation and limits.
