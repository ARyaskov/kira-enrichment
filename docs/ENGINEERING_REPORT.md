# Engineering report

## Status

This repository provides an executable development baseline for offline functional enrichment. It includes a Rust library, CLI, scientific oracles, synthetic benchmarks, and release workflows. Production validation remains open. Current capabilities and gaps are tracked in [features.json](features.json).

## Architecture and commands

The library compiles local knowledge into a single-species immutable KENRICH index. Gene membership uses sorted `u32` keys with explicit lookups. The CLI separates database build and analysis. See [architecture](ARCHITECTURE.md) and [library API](LIBRARY_API.md).

| Surface | Commands |
| --- | --- |
| Knowledge database | `db build`, `db inspect`, `db validate`, `db list`, `db export`, `db compare` |
| Identifiers and ontology | `map-ids`, `resolve`, `universe`, `lookup`, `terms`, `genesets`, `members`, `ancestors`, `descendants`, `semantic-similarity` |
| Statistics and orchestration | `ora`, `enrich`, `gsea`, `prerank`, `gsea-simple`, `gsea-multilevel`, `adjust`, `run`, `compare`, `batch`, `explain` |
| Interpretation and reporting | `simplify`, `collapse`, `overlap`, `network`, `interpret`, `leading-edge`, `plot`, `report` |

## Biological knowledge and mapping

The database accepts local gene catalogs and taxon-scoped exact alias tables. It can represent Ensembl, Entrez, HGNC, MGI, UniProt, RefSeq, KEGG, or another namespace with supplied mappings. The generic model accepts any nonzero taxon. No built-in curated dictionary or empirical mapping-accuracy estimate is available for the requested species. Synthetic tests check exact, ambiguous, and missing outcomes and preservation of unannotated eligible genes. See [identifiers](GENE_IDENTIFIERS.md) and [universe semantics](GENE_UNIVERSE.md).

GO OBO loading validates a directed ontology and supports alternative IDs, ontology aspects, and same-aspect is_a/part_of propagation. GAF 2.2 imports apply taxon, evidence, and polarity filters. A CLI fixture proves that a qualifying annotation reaches its ancestor and that the graph reopens. Reactome and KEGG local memberships and Reactome hierarchy parsing have synthetic unit coverage. The Reactome 98 human mapping also passed direct membership and exact ORA checks. The compiler persists Reactome memberships. The August 5, 2026 GO yeast release was imported and reopened. Three propagated membership sets and two eligible hypergeometric p-values agreed with independent Python graph traversals and integer combination sums. See [GO](GO_ONTOLOGY.md), [Reactome](REACTOME.md), and [KEGG](KEGG.md).

The database stores a checksummed JSON index plus contiguous little-endian membership arrays. It validates structural and integrity invariants and publishes new files atomically to a hard-link-capable filesystem. Owned loading, an OS-verified mmap path, and index-only inspection are implemented. The Linux sealed-file test exercises mmap through the public library and CLI. Persistent inverse postings and metadata-only selective queries within the index remain open. See [format](KENRICH_FORMAT.md).

## Statistical implementation and correctness

ORA uses explicit eligible universes, exact overlap, fixed-margin upper, lower, and probability-ordered two-sided tests, and explicit odds-ratio states. The log-probability calculation walks ratios from a mode. BH, BY, Bonferroni, Holm, Hochberg, and no adjustment are supported. Term eligibility is established after projection. The default family contains all eligible terms, including zero-overlap terms. Conditional confidence intervals, assay bias correction, topGO topology-adjusted tests, Storey q-values, and external compatibility profiles are open. See [ORA](ORA.md) and [testing families](MULTIPLE_TESTING.md).

Preranked GSEA checks the complete finite ranking against the explicit universe. It calculates weighted sparse extrema, leading-edge ranks and contributions, and sign-specific NES. Simple inference uses reproducible uniform size-matched draws. Adaptive multilevel inference uses an independent pilot, bounded particle populations, and independent fixed-level SMC estimates. It emits sample counts, statuses, log p-values, evaluation counts, and approximate Monte Carlo uncertainty. Limited external comparisons with GSEApy and PyFgsea, two ORA FDR simulations, and a seven-setting exact multilevel calibration are recorded. The latter found conditional nominal 95% diagnostic coverage of 84.4% to 95.3% and does not establish interval calibration. The broader production validation remains open. See [permutations](GSEA_PERMUTATIONS.md) and [multilevel](GSEA_MULTILEVEL.md).

| Scenario | Verified observation | Outstanding evidence |
| --- | --- | --- |
| Fixed-margin ORA | 189 public CLI probability and odds-ratio comparisons against integer and SciPy oracles, with maximum absolute SciPy p difference 4.44e-16 | Broader margins, multiple platforms, and R package compatibility |
| Sparse GSEA | Full rank-walk oracle, small exact sign-conditional nulls, signed NES, positive and negative leading edges | Three GSEApy and PyFgsea comparisons pass. Broader comparison and R fgsea remain open. |
| Rare-tail calibration | 32 seeds, −4.12% relative bias for one exact tail, approximate 95% interval coverage 28/32, zero unresolved in this scenario | GSEA-wide FDR, power, and broad interval coverage remain open. |

See [statistical validation](STATISTICAL_VALIDATION.md) and [raw calibration](../benchmarks/linux-x86_64-synthetic.json).

## Interpretation, comparison, and interoperability

ORA evidence reports link adjusted results to matched canonical genes. Jaccard and Wang reduction preserve original p-values. Jaccard networks have exact overlap edge weights. HTML, SVG, GraphML, JSON, and TSV artifacts are self-contained or local. Comparison supports grouped ORA and preranked GSEA with per-group or global correction. A significance difference is not a test of the difference between groups.

The synthetic marker fixture recovered `A` from `T cells` against rest with `g1` and `g2`, and `B` from the compound `Myeloid` group with `g7` and `g8`. These results exercise preserved contrast identity and explicit-universe ORA. The fixture comes from a synthetic GMT, with full mapping for selected identifiers and no biological inference. A genuine KIRA dataset and its provider knowledge set remain unverified.

The adapter matches inspected marker schemas from a local `kira-scg` revision. It reads marker directory summaries and preserves the upstream contrast. It cannot reconstruct complete ranked statistics from top-N output. The resource compiler consumes pinned local files that can be supplied by `kira-biodata-manager` where coverage exists. Cached SIMD, index, and cache crate APIs were reviewed. Core code deliberately has no high-level KIRA dependency. See [KIRA integration](KIRA_INTEGRATION.md) and [marker interoperability](INTEROPERABILITY_WITH_KIRA_SCG.md).

## Hardware, scaling, and memory

AVX2 uses vector AND and byte-nibble population counts. NEON uses vector AND and byte population counts. Runtime detection is checked before dispatch. Linux x86_64 ran a bit-level oracle and synthetic dense ORA fixtures. Linux aarch64, Windows x86_64 MSVC, and macOS aarch64 compiled under their target standard libraries. Native aarch64, Windows, and macOS execution remain unverified.

In release builds on the i7-12700, the synthetic 32-group ORA benchmark measured 128.94 ms median at one worker and 38.35 ms at four. Process peak RSS medians were 41,404 KiB and 71,728 KiB. The 2,000-set simple GSEA benchmark measured 106.78 ms at one and 43.18 ms at four. Per-worker scratch is bounded in GSEA, with a cap on estimated aggregate null workspace. ORA output retention and full snapshot loading remain scaling constraints. The relative scaling numbers compare this program with itself. The yeast GO and human Reactome positive controls exercised real knowledge and measured import and ORA end to end. No large-workload competitor runtime, memory reduction, hardware-counter, or public expression-study benchmark is available. See [benchmarks](BENCHMARKS.md).

## Security, packaging, and release

Cargo-audit 0.23.0 and cargo-deny 0.22.3 passed against refreshed RustSec advisories. Cargo-deny reported that the allowed BSD-3-Clause license was unused by the checked graph. The project uses checked lengths, explicit snapshot checksums, bounded decoding sections, no-clobber database publication, escaped HTML/XML, and a small hardware-gated unsafe kernel. AddressSanitizer and LeakSanitizer passed local coverage-guided parser runs, including one million KENRICH inputs. Miri passed the six pure parser tests. Hosted sanitizer checks and a full security assessment remain open.

CI configuration covers stable cross-platform tests, statistics, dependencies, synthetic benchmarks, packaging, checksums, and a protected crates.io publication path. YAML and fixed action-reference syntax were checked locally, including Actionlint 1.7.12. GitHub-hosted execution and native non-x86 runners were not exercised. Local offline crate packaging built the unpacked crate. The crates.io dry run verified the packaged crate and skipped upload. Publication remains gated by production evidence and repository-owner configuration. See [releasing](RELEASING.md).

Only synthetic fixtures are committed. Keep upstream licenses, releases, checksums, and redistribution terms with any real index. See [data licenses](DATA_LICENSES.md).

## Remaining engineering priorities

1. Run the exact hosted matrix, native NEON, external R and GSEA oracles, real dataset imports, and FDR/uncertainty calibration.
2. Benchmark provider datasets and interoperable reference tools under matched statistical families and uncertainty. Profile memory and identify the bound on large batch result retention.
3. Add persistent inverted postings, selective indexed access, measured dense/sparse selection, and additional resource contract support.
4. Exercise deployment archives, registry checks, advisory refresh, hosted fuzzing, and trusted publisher configuration before release.

The Git history records the implementation, CI configuration, and real-resource validation in local commits. No remote publication occurred during this work.
