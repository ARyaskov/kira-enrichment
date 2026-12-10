# Public library surfaces

Use `DatabaseBuilder` and `knowledge` format readers to compile a snapshot. `Database` exposes metadata inspection, verified opening, exact resolution, sets, and optional ontology. Callers can keep one immutable database open across repeated analyses.

`Database::open` returns the owned type with `Vec<GeneId>` memberships. `Database::open_prefer_mapped` returns a `MappedDatabase`, where `has_mapped_memberships()` identifies the selected storage path. Its members can be borrowed as a slice, passed directly to ORA and GSEA, and cloned while retaining their backing storage. The CLI uses the safe preferred reader. On ordinary files it decodes owned memberships.

`Database::open_mapped_immutable` can map immutable files even on platforms without a safe OS immutability probe. Its caller must ensure that no actor can write or truncate the opened file for the lifetime of the database and any cloned memberships. Replacing a pathname with a different immutable generation is permitted. Permission bits alone do not establish that contract.

`GeneUniverse` binds sorted canonical keys to one database. `ora` and `ora_batch` return margins, effects, probabilities, family size, and canonical evidence keys. `gsea::gsea` uses an explicit universe and complete ranking and returns scores, inference diagnostics, and leading-edge genes. Avoid mixing integer keys from independent snapshots. For reporting, `interpretation` provides exact Jaccard, deterministic themes, GraphML, HTML, SVG, and evidence text.

`stats::fisher` and `stats::adjust` can be used independently. Hardware errors are typed as `Error::UnsupportedHardware`. Lookup callers can distinguish mapped, ambiguous, and unmapped outcomes through `Mapping`.
