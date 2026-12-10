# Reports and exact overlaps

ORA output directories include JSON and TSV rows preserving statistical evidence, effective universe, provenance, pipeline step, and summary. The self-contained HTML includes a table and inline SVG, all from the same significant results. Dot plot x-position is fold enrichment and circle area is foreground overlap. A maximum of twenty significant rows is shown in the plot.

Greedy simplification assigns each significant term to the first previously selected representative meeting the Jaccard threshold. Representative ordering uses adjusted log p-value, log p-value, then collection and term. Jaccard and GraphML edges use complete database membership. Supporting genes use the projected foreground overlap. GO Wang similarity is available as an ontology query and as an explicit alternative for GO theme reduction.

`report`, `plot`, `interpret`, `network`, and `simplify` accept single-group ORA results JSON with the matching database. The separate `leading-edge` command reads single-ranking GSEA results JSON. Reports describe observed set overlap and statistical significance rather than state, activation, or causality.
