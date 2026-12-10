# KEGG pathway interoperability

Pass a local organism-specific gene-to-pathway link file to `--kegg` with its organism code and a declared license. The reader preserves the qualified gene identifier and normalizes an optional `path:` prefix on the pathway. An optional names file supplies labels. Orthology-only links and mismatched organisms are rejected instead of being treated as gene-level membership.

The importer does not acquire KEGG content or perform a gene-to-KO translation. Supply an explicit canonical mapping when building against a different identifier namespace. Check redistribution terms before sharing an index. [KEGG legal terms](https://www.kegg.jp/kegg/legal.html)
