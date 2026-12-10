# Moving a GSEApy workflow

Export complete signed rankings and exact gene sets used in the original run. Pin the mapping, taxon, set versions, and weight exponent. Run native `gsea-simple` or the experimental multilevel method with explicit bounds and seed.

Inspect the scored universe after mapping and how tied ranks are ordered. Compare ES and normalization under matched nulls. BH-adjusted native output differs from a pooled GSEA FDR calculation. This build does not implement sample-label permutations.
