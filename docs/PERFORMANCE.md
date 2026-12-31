# Work, memory and measurement

Let G denote genes, T terms, E unique memberships, U the eligible background, F the foreground, D(X) the sum of posting lengths for X, and W the ceiling of G/64.

| Phase | Work and retained state |
| --- | --- |
| Index build | After canonical sorting, O(G + T + E) transpose work and O(G) temporary degrees and cursors. Both incidence directions use 4E bytes each plus 64-bit offsets. Selected dense terms use 8W bytes each. |
| Open | O(1) fixed directory plus the selected bytes and decoding work. Exhaustive validation touches all sections and compares every posting and stored bitmap. File SHA-256 covers the file stream including padding. The structural identifier covers a different domain. |
| Projection | Full backgrounds reuse term sizes. Partial projections choose included postings, subtraction of excluded postings or forward intersections with dense acceleration. The cache includes the snapshot, normalized identifiers, collection filters and size limits. A hit verifies equality. |
| Foreground | Sparse accumulation uses D(F) postings plus eligible-row initialization. Sorted intersections use ordered keys. Each selected bitmap scan uses W words. Zero-overlap eligible terms remain in the family. Exact Fisher walks the finite support with a bounded worker-local margin cache. |
| GSEA | A forward path gathers and sorts per-term positions. A posting path counts, prefix sums and fills ordered ranks over the ranking. The planner includes selected memberships and scratch limits. Per-size permutation effort depends on set size, draws and method. Independent streams remain intact. |
| Global correction | In-memory ordering costs O(N log N) for N hypotheses. Bounded runs merge in two directions as needed. Replay restores original ordinal order. No additional stochastic sampling occurs. |
| Reports | Streams serialize a row or comparison at a time. Full networks can still have quadratic output. Posting candidates skip disjoint pairs where the threshold permits it. |

The [execution contract](EXECUTION.md) describes limits and failure behavior. Budgets apply to cooperating allocations. Parsing original knowledge sources precedes the builder admission check. A CLI process also has allocator slack, input decoder buffers, stack, executable and mapped pages. Collecting library callers own their result lifetime. No claim of process-wide hard RSS enforcement follows from a successful admission. On a 4 GiB host start with one or two workers and the default 512 MiB managed limit. Supply a private scratch parent with free space. Increase memory only when the phase diagnostic and available RAM justify it.

The [paired measurements](BENCHMARKS.md) separate full evidence, reduced evidence, first process, reused projections and forced external sorting. [Hardware measurements](HARDWARE.md) exercise the dense and sparse strategies independently. [Independent R comparisons](EXTERNAL_PERFORMANCE.md) describe initialization, matched families and algorithm differences. The existing [GSEA acceptance criteria](GSEA_REVALIDATION.md) apply at both budgets.
