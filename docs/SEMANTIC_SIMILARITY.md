# GO semantic similarity

The native Wang score builds semantic contributions from a term and its ancestors, with weights 0.8 for is_a and 0.6 for part_of. For ancestors reachable along several paths, the maximum path contribution is retained. Contributions of ancestors shared by the terms form the numerator, and total contributions of both terms form the denominator.

Cross-aspect comparisons are undefined. Use `semantic-similarity --db go.kenrich GO:0000001 GO:0000002` with actual term IDs. Wang theme reduction skips non-GO comparisons. Annotation-frequency-dependent Resnik, Lin, and related measures are unavailable.
