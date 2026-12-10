# KIRA integration

This document records evidence from local sibling checkouts, cached releases, and public default branches inspected on December 10, 2026. Local revisions identify code inspected in detail. Live HEADs below distinguish newer public revisions. No upstream repository was modified.

## Inspected local checkouts

| Repository | Local revision | Package version | Local default branch | Evidence and potential use |
| --- | --- | --- | --- | --- |
| `kira-scg` | `3b7c934590958acc74d05f096b292464267be9c5` | 0.2.0 | `main` | Marker output and testing-family contract in `src/commands/markers.rs`, `src/markers.rs`, and `docs/MARKERS.md`. Details are in [INTEROPERABILITY_WITH_KIRA_SCG.md](INTEROPERABILITY_WITH_KIRA_SCG.md). |
| `kira-biodata-manager` | `47c66da226d6c81c33ad04315f6e6ab753b65c9d` | 0.4.0 | `main` | Acquires knowledge files, maintains project and shared caches, records metadata, and checks SHA-256 digests. See `src/app.rs`, `src/knowledge.rs`, `docs/PIPELINE.md`, and `docs/FORMATS.md`. |
| `kira-reference` | `d6bb9eac4d53acdbc2fb74c969ce642fbbca4cb779ae31f5348af040e1b86eb9` | 0.1.0 | `main` | `ReferenceBuilder`, `ReferenceDb`, and `Lookup` expose indexed annotation queries. See `src/lib.rs`, `src/db.rs`, `src/builder.rs`, and `src/main.rs`. |
| `kira-matrix` | `3d02440746f486fc7cf441bbe8ba720617cbf8166f174b10862e12ee2d99d556` | 0.1.0 | `main` | CSR, CSC, and COO matrices, sparse multiplication, and moments are exported by `src/lib.rs`. |
| `kira-scio` | `685992afe445a5a659cb4d3bbfaaa40597adfe5e` | 0.3.0 | `main` | The library's manifest describes 10x, AnnData, BD Rhapsody, and dense-table count-matrix ingestion. |
| `kira-spatial` | `09f6a7070d77a3aa0771bd09de07031b96299247` | 0.4.0 | `main` | Its manifest describes spatial transcriptomics orchestration. |
| `kira-atac` | `c737f45816e643f7a056daf212045b8afa865afa9e192d92cdf2348ff648d98f` | 0.1.0 | `main` | Its manifest describes fragment processing and chromatin accessibility analysis. |
| `kira-junctions` | `83821757045b975e6951508cd9fcdc3ffd33aef6b5a7394c9a2343c0d52e22df` | 0.1.0 | `main` | Its manifest describes RNA-seq splice-junction extraction and analysis. |
| `kira-bio-tools` | `321fe98508231d976c75e0c7cf72386fc40479e8` | 0.10.1 | `dev` | Its manifest describes VCF indexing and declares `kira_kv_engine` 0.12.0. |

The following published crate sources were inspected from the local Cargo registry cache. Their revisions come from the crates' VCS metadata. They are separate from live default branch revisions.

| Crate | Cached version | Published revision | Relevant API |
| --- | --- | --- | --- |
| `kira-simd` | 0.1.0 | `abc71ac637f9145eecba001db751d8dd6cf80e05` | Its public modules expose byte scanning, byte comparisons, and numeric reductions. The reviewed public API lacks the required bitmap AND population count and sorted membership intersections. |
| `kira_kv_engine` | 0.12.0 | `7b9b906b3f3fc62a2c6868385033ceb96ec04375` | Exposes indexed storage, hashed backends, exact membership mode, PGM indexes, Elias-Fano, and hybrid indexes. The enrichment dictionary uses a sorted canonical index and exact string postings until a comparable open-world workload demonstrates a benefit. |
| `kira-shared-sc-cache` | 0.2.1 | `73250fa9fca3d0b5fc383035f55dd342497ff676` | Exposes expression and organelle cache formats. Gene-list enrichment has no expression cache dependency. |

## Live upstream revisions

Public HEAD matched the local revision for kira-scg, kira-biodata-manager, kira-reference, kira-scio, kira-spatial, kira-atac, and kira-junctions. The public kira-simd HEAD matched the cached 0.1.0 crate revision. Public queries for kira-de and kira-genesets did not find repositories.

| Repository | Current branch and revision | Manifest and API evidence |
| --- | --- | --- |
| kira_kv_engine | `dev`, `0b27a4cbcd716c4805af39e609f0a3f86c10267b` | 0.13.2. Public modules include `ExactU64Index`, PhastR, PGM, and hybrid and membership policies. Test exact canonical string membership before reuse. |
| kira-matrix | `main`, `45e042d3ad4c77ac1c845b5445f2a99d53de6e3d9736801b3f4d086edc74e75f` | The current public checkout contains README and license only. CSR and sparse operations in the local revision are unverified as public upstream dependencies. |
| kira-shared-sc-cache | `main`, `e2ad2d043438e695484c3626bd2311f9c7fc5230` | 0.3.0. Public cache APIs include expression, organelle, block, CRC64, and string-table views. |
| kira-organelle | `main`, `64a6e4ad96e0ab6e929c1a9eef21dc71840fcb27` | 0.3.0. Documents normalized organelle values and per-cell reports. An enrichment input needs eligible genes and an explicit selection or contrast. |
| kira-microenvironment | `main`, `1ccb40c6a910bb8e3b1155d0609f96cb1d943d1a` | 0.2.0. Documents edges, group strengths, and leading ligand-receptor pairs. Derived gene lists need an explicit entity-to-gene extraction and background. |
| kira-spliceqc | `main`, `8fc91bcb9cbba8508ab009edb677b1df7aaec9a4` | 0.5.0. Exports per-cell QC, panel coverage, and summary reports. Junction-level use needs explicit feature-to-gene resolution. |
| kira-count | `main`, `f2dbd58c42c7018c88ea52273b2882c0e44c48e47029bbe9ad436efba3ebba1c` | 0.1.0. Its public modules include feature counting, annotation, and compatibility outputs. It can supply counts to an upstream contrast workflow rather than infer enrichment eligibility by itself. |
| kira-bio-tools | `dev`, `5726aa313d1027cbb3afa4eac267b69b87a74f49` | 0.11.0. Publishes variant, alignment, annotation, and BGZF modules and declares kira_kv_engine 0.12.0. Variant-to-gene correspondence requires a separately defined mapping. |

Live inspection of nonlocal sources was scoped to manifests, public entry points, and documented outputs. Their test suites and benchmarks were not run.

## Resource acquisition and provenance

The intended data flow uses `kira-biodata-manager` to acquire resources into its project store or shared cache, followed by offline compilation and analysis with explicitly selected resources. Its documented `kira-bm.lock` records SHA-256 digests and upstream releases when known. Its knowledge-resource metadata records source URLs, release information when available, acquisition time, and applicable license notes. Preserve these records with the analysis and follow each resource's licensing terms.

At the inspected revision, the knowledge fetch path in `kira-biodata-manager/src/app.rs` obtains the following files.

| Resource | Acquired artifacts | Additional requirements for enrichment |
| --- | --- | --- |
| GO | `go-basic.obo` | Gene-to-GO annotations with species and evidence information must be supplied separately. |
| KEGG | `pathway_list.txt`, `pathway_ko.txt` | The latter links pathways to KEGG Orthology identifiers. Organism-specific gene-to-KO mappings and applicable rights are needed for gene-level analysis. |
| Reactome | `ReactomePathways.txt`, `UniProt2Reactome.txt` | UniProt-to-canonical-gene resolution and, for hierarchy operations, pathway relationships require appropriate additional data. |

The inspected fetch path does not establish complete species-specific cross-references. A compiler must verify input identity, versions, namespaces, species, checksums, and licenses. Missing acquisition support should be addressed in the resource manager or through explicit user-provided files.

## Reference and identifier boundaries

`kira-reference` supports exact ID, type, attribute, and alias queries, assembly access, explicit versionless lookup, parent and child traversal, and transcript-to-gene export. Its builder indexes `Alias`, `Name`, `Dbxref`, `gene_name`, `transcript_name`, and `protein_id` attributes when present. These attributes reflect the loaded annotation and are not evidence of complete species-wide namespace mapping. Its `FeatureId` is a physical row identifier scoped to one immutable generation, so stable biological identity must carry an explicit species, namespace, and source identifier. Exact alias matches can return multiple features and require an explicit ambiguity policy.

Feature-to-gene mappings for peaks, junctions, and variants must be provided with their provenance and assignment method. Coordinates are not gene identifiers, and proximity alone does not establish causality.

## Dependency direction and reuse candidates

Keep basic gene-list enrichment usable without loading a single-cell matrix stack. `kira-matrix` is a candidate for optional batch workloads where its sparse contracts and resource limits suit the data. `kira-scio` can supply matrix ingestion to upstream workflows. Reference and resource-manager adapters should consume explicit artifacts and documented APIs without introducing a dependency from those foundational projects back to enrichment.

`kira-scg::markers::adjust_p_values` implements BH, Bonferroni, and no adjustment over defined p-values per family. Depending on the full single-cell application solely for adjustment would couple enrichment to a high-level workflow. A future shared low-level statistics crate could own a common correction implementation after comparing supported methods, missing-value rules, numerical behavior, and versioning. Until then, correction behavior and testing-family definitions must be documented and cross-checked.

The public APIs, integration tests, benchmark behavior, and compatibility of absent repositories remain unverified. Potential reuse of perfect-hash indexes must include exact key verification for queries outside the indexed set. No upstream implementation or compatibility is implied by listing a candidate.
