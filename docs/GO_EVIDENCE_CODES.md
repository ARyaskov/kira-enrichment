# GO evidence filters

Use `--go-evidence EXP,IDA` for an explicit include list and `--go-exclude-evidence IEA` for exclusions. Include lists apply first. The GAF 2.2 reader checks evidence codes, aspect, qualifier, and the primary taxon before propagation. ND and NOT records do not contribute to positive membership. A GAF import reports row counts by exclusion and synonym or obsolete-ID handling. The public reader can retain complete input annotation rows when requested.

Evidence codes express how a GO assertion was established. Filtering them changes the annotation coverage and the effective term memberships. Record the include and exclude settings alongside the resource release. See [GO evidence codes](https://geneontology.org/docs/guide-go-evidence-codes/).

The August 5, 2026 GO yeast export uses both `taxon:` and `NCBITaxon:` prefixes in its GAF taxonomy column. Both are interpreted as explicit numeric NCBI taxonomy identifiers and must match the same declared primary taxon.
