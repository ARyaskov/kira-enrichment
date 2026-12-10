# Gene-set formats

GMT stores one term per tab-delimited row with a term ID, description, and one or more gene identifiers. GMX stores term IDs in the first row, descriptions in the second, and gene memberships in the remaining columns. TERM2GENE stores headerless term/gene pairs, with optional TERM2NAME term/label pairs. Group gene lists use one gene per row with an optional `gene_id` header.

Inputs recognized as gzip by magic bytes are read as concatenated members, including the ordinary data aspect of BGZF. Indexed BGZF random access is unavailable. The CLI accepts one stdin stream where a command can process input sequentially. Database compilation requires regular paths for resource checksums. CSV is selected for tabular list, ranking, map, and group inputs by the filename suffix after a gzip/BGZF suffix is removed.

A unique key is the collection plus a term ID. Duplicate memberships collapse after canonicalization. A duplicate collection/term definition is rejected instead of silently unioned across resources. Matrix Market, H5AD, GPAD/GPI, and arbitrary differential-results tables require conversion before this build can consume them.
