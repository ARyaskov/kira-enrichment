# Gene identities and mapping

A canonical identity is a taxonomy identifier, a namespace label, and an exact identifier. Each KENRICH snapshot contains one taxon. Compact numeric gene keys are local to the snapshot. Exchange canonical strings across applications and database versions.

The engine accepts user-declared namespaces, including Ensembl gene and transcript, Entrez/NCBI Gene, HGNC, MGI, UniProt, RefSeq, KEGG, and local identifiers, when valid species-scoped projections are supplied. Namespaces are labels in an exact mapping dictionary. The engine does not infer biologically equivalent identifiers from their spelling. The mapping table requires a header with `namespace`, `identifier`, `canonical`, and `taxonomy_id`. TSV and CSV are supported. Map canonical namespace rows only to themselves.

Version suffixes, Unicode spelling, capitalization, and aliases are preserved exactly. A mapped display symbol or transcript accession is accepted only if the authoritative table resolves it. One-to-many mappings are reported as ambiguous. Multiple aliases can map to one canonical gene. Analysis rejects any requested identifier that is missing or ambiguous. The `map-ids` command lists candidates, including unmapped and ambiguous records, so callers can audit coverage before analysis.

The importer treats memberships as canonical unless an explicit `--source-id-type` and mapping table are supplied. Mixed collections must share that source namespace in one build. KEGG or Reactome membership identifiers are preserved by their readers. The default GAF identifier is qualified by its provider, with explicit accession or symbol modes. BRCA1 and other symbols have no implicit human or cross-species semantics.
