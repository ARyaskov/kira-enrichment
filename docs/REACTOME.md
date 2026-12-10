# Reactome pathway interoperability

Import a six-column pathway mapping file carrying external identifier, stable pathway ID, URL, name, evidence, and species. Select the matching Reactome species label with `--reactome-species` when it differs from the database display name. The library also supports exact evidence filtering and direct parsing of species-scoped parent/child relations. The compiler currently persists membership sets. Reactome hierarchies are available through the library reader.

Choose the right mapping source for the input namespace, such as NCBI Gene or UniProt, and project to the canonical namespace if necessary. Keep releases and upstream annotations with the compiled database. [Reactome downloads](https://reactome.org/download/)

The Reactome 98 human NCBI Gene mapping was validated against independent tabular grouping and exact hypergeometric tails. See [the positive-control result](../benchmarks/reactome-98.json).
