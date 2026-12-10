# Compatibility scope

The native CLI supports functions analogous to overrepresentation, identifier translation, preranked GSEA, group ORA, redundancy reduction, and dot plots. Names and outputs use familiar concepts. There are no external-tool compatibility profiles yet.

| Reference workflow | Native operation | Validate before comparing |
| --- | --- | --- |
| clusterProfiler enrichGO, enrichKEGG, and enricher | `ora` on compiled collections | Background, projected set sizes, zero-overlap testing family, and adjustment. |
| topGO and GOATOOLS | GO import plus native `ora` | Annotation evidence, propagation, ontology version, and topology-specific method. |
| ReactomePA | `ora` on local Reactome mappings | Species, namespace cross-references, resource release, and family size. |
| fgseaSimple and preranked GSEApy | `gsea-simple` | Ranking, ties, weight, sign convention, permutation resolution, and NES denominator. |
| fgseaMultilevel | `gsea-multilevel` | The native SMC algorithm has different diagnostics and requires independent external calibration. |

The GO and Reactome positive controls use pinned reference data, and small fixtures compare against SciPy, GSEApy, and PyFgsea. Broad biological and package-by-package compatibility remain unverified. The engine does not support phenotype-based GSEA, GO topology-adjusted tests, or pooled empirical GSEA FDR in this build.
