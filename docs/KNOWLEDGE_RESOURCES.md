# Compiling local knowledge resources

Acquire each resource outside the enrichment workflow. Pin the release, verify provider checksums, and preserve each original resource receipt. `db build` records SHA-256 hashes of the files supplied to it. For stdin analysis streams, file-based SHA-256 is unavailable. Keep source files stable throughout the command.

A GO import combines `--go-obo` and `--go-gaf`. Optional evidence include and exclude lists apply before propagation. A Reactome import uses `--reactome` with a six-column mapping chosen by species. A KEGG import uses `--kegg`, `--kegg-organism`, and an explicit `--resource-license`, with optional pathway names. Source-specific namespace resolution uses a user-supplied gene map.

For multiple inputs, `--resource-release` describes the user-selected resource bundle. Keep individual provider version identifiers in the accompanying acquisition manifest. Imports do not generate a resource lock from network state. See [KIRA integration](KIRA_INTEGRATION.md) for the installed resource manager's acquisition boundaries.
