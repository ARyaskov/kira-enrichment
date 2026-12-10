# Gene Ontology

The OBO loader reads term IDs, alternative IDs, labels, definitions, synonyms, namespaces, obsolete and replacement metadata, and typed relationships. It preserves unfamiliar term tags as metadata and preserves quoted definitions as OBO text. Active terms are indexed under canonical and alternative IDs. Compilation validates safe propagation endpoints and rejects cyclic propagation graphs. Biological Process, Molecular Function, and Cellular Component are retained as separate collections.

Use `ancestors` and `descendants` for the validated is_a and part_of graph. The graph can have multiple parents. An obsolete term remains part of the imported metadata. Its annotations are excluded unless an explicit replacement option is selected and the replacement is unique and valid. Other relation types are retained separately from the propagation graph.

Advisory `consider` values remain metadata even if their target token does not resolve to a canonical GO term. The August 5, 2026 GO release contains such an advisory value. Strict validation still applies to canonical term IDs, aliases, replacements, and propagation edges.
