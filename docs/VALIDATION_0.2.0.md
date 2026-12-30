# Validation of kira-enrichment 0.2.0 and SCG bundle export

This report records the original measurements at `33b723d`. See the [multilevel revalidation](GSEA_REVALIDATION.md) for the current PBMC3k comparisons and calibration.

The paired changes implement the [current bundle](INTEROPERABILITY_WITH_KIRA_SCG.md). Native integration passed. Two PBMC3k reference comparisons failed and no interval procedure met every held-out criterion. Simple GSEA remains the default. Multilevel is experimental. Public release remains blocked.

## Local checks

The starting trees were clean on main at enrichment `6903076` (0.1.0) and SCG `42dca09` (0.6.1). SCG keeps its version with the change under Unreleased in local commit `1f6de17b9ee9b3ee49b2a7b278e186a2cded0868`. Measurements used Rust 1.100.1, Edition 2024, macOS 27.0.1 arm64 with native NEON. SCG release builds used a separate target and a matching source copy. The changed files were checked byte for byte. Commands below run in each repository. The [runner guide](../validation/README.md) gives setup, paths, cached execution and full statistical commands.

| Command | Enrichment | SCG |
| --- | ---: | ---: |
| Baseline test suite | 30 passed | 118 passed |
| `cargo fmt --all -- --check` | passed | passed |
| `cargo check --workspace --all-targets --locked` | passed | passed |
| `cargo clippy --workspace --all-targets --all-features --locked -- -D warnings` | passed | passed |
| `cargo test --workspace --all-features --locked` | 44 passed | 123 passed |
| `cargo test --workspace --no-default-features --locked` | 44 passed | 112 passed |
| `cargo test --workspace --all-features --release --locked` | 44 passed | 123 passed |
| `cargo test --workspace --doc --all-features --locked` | 1 passed | 0 present |
| `cargo build --release --locked` | passed | passed |
| `cargo doc --workspace --all-features --no-deps --locked` | passed | passed |
| `git diff --check` | passed | passed |

Final Cargo test totals include doc tests. There were zero failed and zero ignored tests in each listed suite. Minimal-feature Clippy also passed in enrichment. A producer test initially requested explicit threads with threading disabled. Correcting that test setup restored the minimal-feature suite. SCG passed all five `KIRA_SCG_BIN="$SCG" bash scripts/verify-golden.sh` cases and `cargo package --package kira-scg --locked --offline --allow-dirty` verified the packaged source. Enrichment passed `cargo package --locked --allow-dirty --list`, `cargo package --locked --allow-dirty --offline` and `cargo publish --dry-run --locked --allow-dirty`. Cargo aborted upload at the dry-run boundary.

The [live command log and resource measurements](../benchmarks/scg-checks.json) cover 26 successful subprocesses including both SCG commands, independent file-mode controls, different display limits, golden drift, contrast selection and independent log-space BH over three contrasts per method. All 10 fixture-only commands passed separately. The eight individual producer, validator and execution examples in the contract were also run. The standalone SCG guide examples and the README bundle commands passed on fresh paths. The [producer checks](../validation/scg_scipy.py) found maximum absolute errors in signed statistics of 1.42e-14 for Welch and zero for Wilcoxon against SciPy. Maximum absolute negative log10 probability errors were 2.49e-14 and 3.56e-15 respectively. From the SCG root, `Rscript --vanilla tests/markers_interop.R "$SCG"` passed base R, Presto 1.1.0 and Seurat 6.0.1 checks. The full R run includes signed ranks, marker probabilities, AUROC, fold change, BH and Bonferroni. SCG's separate Python environment used `tests/requirements-interop.txt` with Scanpy 1.12.6, AnnData 0.13.5, NumPy 2.5.5 and SciPy 1.18.1. From that checkout, `python3 -B tests/markers_interop.py "$SCG"` passed. Scanpy emitted an invalid division warning on the fixture with a constant feature. The test explicitly checks the SCG zero-variance status and absent probability.

The [resource probe](../validation/scg_resources.py) evaluated 130 contrasts × 256 genes with a descriptor limit of 32. With export disabled it measured 0.079 s and 8,257,536 bytes peak RSS. Export took 3.398 s and 9,748,480 bytes peak RSS, with a sampled maximum of 5,615,620 spool bytes and 11,288,951 output bytes. The spool measurement is a lower bound from polling. Forced termination during capture left private staging and no published bundle. The harness removed its private scratch directory. Handled failures remove staging. The GSEA memory limit covers estimated null workspace only. Retained results, global adjustment, database and rankings contribute to total RSS. These single-host timings include file I/O and varying background workloads.

## Independent statistical checks

The [reference evidence](../validation/references/evidence-macos-arm64.json) and [comparison rules](../validation/references/README.md) cover R 4.6.2, Bioconductor 3.24, fgsea 1.40.0, clusterProfiler 4.22.1, DOSE 4.8.0, topGO 2.66.0, GO.db 3.24.0, SciPy 1.18.1, GSEApy 1.3.2 and PyFgsea 0.2.0. The candidate snapshot records its executable digest. The strict synthetic driver ran in 73.6 s with 726,466,560 bytes peak RSS. It reported 60 passes, zero failures, seven non-comparable comparisons and zero unavailable. Two native clusterProfiler projections change the family or universe, one topGO input has no GO annotations, and four fgsea comparisons include unavailable directions or differing sign denominators. Harmonized results are separate. The final executable repeated the same totals in 29.58 s with 718,258,176 bytes peak RSS. The deliberate corruption control detected 18 altered groups and exited 1.

* Base R covered 126 ORA rows with maximum adjusted log error 2.96e-12. Matched projections agreed for four clusterProfiler terms and 21 topGO classic Fisher terms. SciPy agreed on 189 rows to 4.45e-16 absolute probability error. Four underflow cases retained finite logs.
* The [ORA study](STATISTICAL_VALIDATION.md) found zero numerical failures in 16,640 rows. Null FDR was 0.015625 and planted power was 1. The weighted R comparisons agreed on 18 significance decisions with maximum ES error 3.89e-16. Both Python packages agreed on the three weighted ES values and GSEApy matched ordered leading edges.
* The original 128-seed results were identical between the baseline and candidate runs (24.42 s and 28,524,544 bytes versus 22.55 s and 28,344,320 bytes). Conditional 95% diagnostic coverage was 84.4–95.3%. In the [disjoint holdout](../benchmarks/gsea-multilevel-holdout.json), 1,943 of 1,944 adaptive multilevel attempts resolved. Normal intervals covered 85.2–94.5% and experimental log Student t intervals covered 92.2–96.9% on well-sampled adaptive terms. Forced inference reached only 86.7% on a weak tail. The improved intervals were wider and failed on other routes. No confidence bounds are promoted.
* The [512 family trials](../benchmarks/gsea-family-simulations.json) measured mixed tied multilevel FDR of 5.10% (Monte Carlo SE 0.95 percentage points) and power of 63.02%, versus 98.70% simple power. The multilevel run had 274 unresolved rows, including 273 level limits. The [calibration analysis](GSEA_MULTILEVEL.md) reports bias, uncertainty, costs, budget failures and the exact criteria.

## PBMC3k

The [measured stages, checksums, commands and per-contrast results](../benchmarks/pbmc3k.json) use the pinned 10x hg19 archive, human taxon 9606 and the MIT-licensed positive-weight SCG PBMC signatures at `42dca09`. Only unique symbol-to-Ensembl matches enter the GMT. There were no missing or ambiguous signature symbols. The full 32,738-gene catalog supports nine small signatures containing 19 distinct genes. Size bounds were 1 to 500 for this small resource. This is an exploratory integration check with limited annotation coverage. Cluster labels were never used as acceptance criteria.

All nine contrasts attempted 13,714 tests with an all-genes Bonferroni family of 13,714. Each excluded one zero-variance row and mapped all 13,713 eligible genes for both methods, including 13,694 unannotated genes. Twenty display markers per contrast were retained. Adjacent score ties ranged from 3,156 to 8,706. ORA used positive effects, adjusted marker probability at most 0.05 and absolute log2 fold change at least 0.25. Simple GSEA used 1,000 permutations and seed 42. Both methods applied BH within each contrast. Scientific rows agreed exactly with one and four requested threads.

| Stage | Seconds | Peak RSS in bytes |
| --- | ---: | ---: |
| Database build | 0.035 | 7,700,480 |
| SCG analyze with export | 5.716 | 150,552,576 |
| Strict validation | 0.288 | 9,125,888 |
| Combined analysis, four requested threads | 0.352 | 10,371,072 |
| Repeat, one thread | 0.347 | 10,747,904 |
| Independent references per contrast | 4.352–7.182 | up to 692,469,760 |

For the first contrast the runner traces the largest overlap, breaking ties by ID. The Platelets signature contained ENSG00000163736 and ENSG00000163737. Both were among 352 foreground genes in a background of 13,713. The upper hypergeometric tail equals 352 × 351 / (13,713 × 13,712) = 0.00065707735. Across all nine eligible terms including zero overlaps, BH gave 0.00591369618. This example makes no cell identity or between-group claim.

The strict R comparisons returned exit 1 twice on separate full runs with the same scientific results. There were 232 passes, two failures, 18 non-comparable checks and zero unavailable. Native clusterProfiler projection and absent GO input account for the non-comparable checks. Simple significance decisions agreed in 158/159 comparable rows and multilevel in 145/147, with 12 unresolved multilevel rows. The two multilevel probability comparisons below exceeded the prespecified factor of three at R seed 104760. Seeds 104802 and 104878 passed for both terms. Native inference can take the permutation route under the multilevel option.

| Contrast and term | Native route | Native p | fgsea p | Independent signed tail |
| --- | --- | ---: | ---: | ---: |
| c000001 Naive_CD4_T_cells | permutation | 0.03652174 | 0.01072530 | 310515 / 11474842 = 0.02706050 |
| c000002 CD8_T_cells | multilevel | 5.19651e-6 | 1.58056e-6 | 56 / 9007010 = 6.21738e-6 |

The [independent NumPy audit](../benchmarks/pbmc3k-tail-audit.json) used 20 million draws per case and seed 77839. Its Wilson limits describe that simulation alone. In particular, only 56 extreme observations support the second estimate. These diagnostics preserve both failures and do not identify a unique cause.

## Limits and release gate

Run `python3 scripts/check-release-readiness.py` in the enrichment root. The [inventory](features.json) leaves eight requirements open. They cover adaptive interval calibration, external statistical compatibility, FDR, comparative biological benchmarks, native Linux arm64, Windows, hosted release evidence and security or fuzz validation. Run the above Rust matrix on each missing native host, including x86_64 with OS-enabled AVX2. No fresh native AVX2, Linux, Windows, hosted CI, release workflow or full security campaign ran here. The [release guide](RELEASING.md) describes the remaining infrastructure. No matching Broad export was provided. For this optional check add `--broad-export "$BROAD_TSV"` to the [matched-input command](../validation/references/README.md). No release was published.
