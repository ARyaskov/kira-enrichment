# Mapping audit

Use `map-ids --db snapshot.kenrich --id-type uniprot --genes accessions.txt` to review exact mappings in input order. Each output row records the supplied string, mapping status, and zero, one, or several canonical candidates. For analysis, resolve any missing or ambiguous genes at the source and document the decision. Include eligible unannotated genes in the reference dictionary where possible.

Canonical lookup uses binary search on the sorted dictionary. Aliases use exact namespace and string keys, with sorted candidate postings. Neither lookup requires a heuristic, prefix search, or version stripping. Mapping accuracy outside the supplied reference is unknown. No independent cross-species mapping benchmark has been run.
