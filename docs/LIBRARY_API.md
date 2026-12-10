# Public library surfaces

Use `DatabaseBuilder` and `knowledge` format readers to compile a snapshot. `Database` exposes metadata inspection, verified opening, exact resolution, sets, and optional ontology. Callers can keep one immutable database open across repeated analyses.

`GeneUniverse` binds sorted canonical keys to one database. `ora` and `ora_batch` return margins, effects, probabilities, family size, and canonical evidence keys. `gsea::gsea` uses an explicit universe and complete ranking and returns scores, inference diagnostics, and leading-edge genes. Avoid mixing integer keys from independent snapshots. For reporting, `interpretation` provides exact Jaccard, deterministic themes, GraphML, HTML, SVG, and evidence text.

`stats::fisher` and `stats::adjust` can be used independently. Hardware errors are typed as `Error::UnsupportedHardware`. Lookup callers can distinguish mapped, ambiguous, and unmapped outcomes through `Mapping`.
