# Architecture

The library separates provider import, immutable knowledge, inference, execution policy and output. The CLI and library share the same scientific kernels. Python and R are confined to development and validation.

## Snapshot boundary

`knowledge` validates provider-specific identifiers, annotations, graphs and propagation rules. `database` canonicalizes gene and term keys and builds an exact transpose by counting degrees, prefix summing offsets and filling in ascending term order. See the [section contract](KENRICH_FORMAT.md). The directory fixes sizes and checksums before any typed view is exposed. A shared owner keeps each validated region alive across clones. Untrusted callers cannot supply an immutability assertion. Auto access falls back to owned sections only when the OS cannot establish safe mapping.

A selective `SnapshotQuery` cannot be passed to an analysis. Inspection reads the structural prefix and summary, dictionary lookup adds the identifier sections, and member lookup uses forward spans. A full handle checks section integrity, incidence equivalence and dense masks. Its graph parses once on demand and caches errors. Full validation and scientific entry points request those checks, even for a selection outside GO. Input hashing uses opened handles for the database, analysis tables, manifest and bundle artifacts. Consecutive references to one universe path in a comparison use one input snapshot.

## Execution

`GeneUniverse` binds a normalized population to its assigning database. ORA eligibility depends on the background, collections and size limits. A request-local cache checks the exact keys after hashing. Counting, fixed-margin testing, family correction and evidence collection are separate. The default includes supporting genes for every row. The report layer can use forward spans or inverse candidates for full-membership Jaccard.

GSEA validates a complete ranking, projects ordered hits and reuses one null per effective size. Size groups are assigned by estimated cost and restored to deterministic order. Each stream keeps its existing seed, draw order, routing and evaluation caps. Pilot and replicate transitions alternate two particle generations. No public estimate depends on the worker that computed it.

`execution` owns managed reservations, replay, occurrence indexing, disk quota and stable log-space correction. `bundle` validates the current SCG contract, then sends one comparison at a time to the caller. Global mode delays delivery until correction is complete. The standalone comparison command uses the same adjustment and replay machinery. Output directories are staged beside the destination. See [execution limits](EXECUTION.md) and the [library API](LIBRARY_API.md).
