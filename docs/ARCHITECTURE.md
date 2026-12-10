# Architecture

The core library separates upstream parsing, immutable knowledge, statistics, and presentation. `knowledge` reads provider and custom formats and reconstructs validated ontology relationships. `DatabaseBuilder` owns canonicalization and materializes exact namespace and term indexes. `Database` holds a validated snapshot after open. Terms can borrow their aligned membership arrays from an OS-verified immutable mapping. The owned reader handles ordinary writable inputs and legacy unaligned snapshots.

`GeneUniverse` associates one explicit eligible key list with one database. ORA projects each set, computes exact margins, and corrects the family before filtering. GSEA validates its complete ranking against the declared universe, then separates sparse scoring from null inference. The interpretation module consumes enrichment evidence and reference metadata without revising statistical claims.

The CLI coordinates inputs and writes statistical outputs and provenance. Bare library analyses do not read files or fetch resources. KIRA interoperability consumes explicit artifacts to avoid circular dependency or coupling the gene-list engine to single-cell matrix workflows. See [KIRA integration](KIRA_INTEGRATION.md).
