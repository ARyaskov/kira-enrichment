# Performance characteristics

Canonical dictionary lookup performs binary search over lexical identifiers. Exact alias lookup uses ordered namespace and identifier maps. Term memberships are sorted compact integer arrays. ORA uses binary search for asymmetric intersections and an ordered scan for similarly sized sets. Full-dictionary backgrounds reuse stored cardinalities. For sufficiently dense projected terms it uses bitmap AND with architecture-specific population counting. The density heuristic is provisional.

Hypergeometric terms share a probability cache when their fixed margins and observed overlap agree within one analysis. Computations visit the finite hypergeometric support and normalize probability ratios anchored at the mode. Degenerate or whole-tail probabilities return immediately. For unusually wide supports, dense exact analysis may be expensive.

GSEA scoring visits hit positions instead of scanning the full ranking. Sampling shares one null distribution across matching sizes, and dense random sets use complement sampling. Parallel workers operate over independent size groups. Memory includes the shared ranking, per-size permutation vectors, short-lived particle populations, and retained results. CLI `--memory-limit` bounds the estimate for worker-private GSEA null scratch. It is not a process RSS limit.

The measured scaling table is in [BENCHMARKS.md](BENCHMARKS.md). Likely optimization candidates include shared ORA universe projections across groups, posting-list overlap accumulation, tracked memory limits for result aggregation, measured SIMD crossover points, and selective database opening. These are hypotheses pending comparable workloads and profiling.
