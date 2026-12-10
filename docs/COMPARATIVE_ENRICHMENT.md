# Comparative enrichment

A group manifest contains `group`, `genes`, and `universe` columns. Paths are relative to the manifest. Group labels must be unique. Each group is tested against its explicitly selected universe on one shared knowledge snapshot. Multiple groups can run concurrently with deterministic output order.

The default uses separate families for each group, with optional collection-level scope. Global scope adjusts the joint family of group and term pairs. The output pathway-by-group table retains the margins, effects, and evidence for each group. The significant occurrence artifact records the groups in which each term crossed the cutoff.

A difference in significance between two groups is not evidence for a statistically significant difference between their effects. Examine background definitions, effect sizes, coverage, and sampling design when comparing groups. For ranked comparisons, select `--method gsea-simple` or `--method gsea-multilevel` and use a manifest with `group`, `ranking`, and `universe`. Each ranking must be complete against its own declared universe. The pathway-by-group table retains signed ES, NES, log probabilities, and numerical status. The requested scope is either joint within each group or global across all term and group pairs. Comparative plots and inference on between-group differences remain pending.
