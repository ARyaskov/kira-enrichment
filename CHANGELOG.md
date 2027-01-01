# Changelog

## 0.2.2

- Keep release archives, checksums and the SBOM out of the crates.io package. GitHub Releases still provides all platform downloads.
- Test the contents of the packaged crate with generated files present. The minimum supported Rust version remains 1.100.1.

## 0.2.1

- Update flate2 to 1.2.0, serde_json to 1.0.158 and the Linux test dependency libc to 0.2.192. Refresh the main and fuzz lockfiles.
- Build with Rust 1.101.0 while retaining the 1.100.1 minimum. Update setup-r to 2.14.1 and align the statistics workflow with NumPy 2.6.0.
- Make sample odds ratio handling explicit and test undefined, zero, finite and infinite results. The GSEA calibration criteria and [known limitations](docs/GSEA_CALIBRATION_AUDIT.md) remain unchanged.

## 0.2.0

- Separate multilevel screening from estimation, improve movement in narrow weighted tails and expose experimental Monte Carlo intervals. Add independent PBMC3k tail counts, precision comparisons and strict calibration checks.
- Accept a single complete SCG enrichment bundle with strict validation, explicit ORA selection, signed GSEA, split and combined output, and independent correction families. Add joint CLI, PBMC3k, R reference, held-out calibration and GSEA simulation suites. Separate inference outcomes from uncertainty diagnostics.

- Add an offline Rust library and CLI for species-scoped mapping, knowledge compilation, ORA, and preranked GSEA.
- Import custom collections, GO OBO and GAF, and local Reactome and KEGG membership files.
- Compare ORA across groups with explicit experimental universes.
- Generate evidence reports, plot and network exports, and reproducible statistical fixtures.
- Add development CI and gated release workflows.
- Validate pinned yeast GO and human Reactome imports and record limited GSEA reference comparisons.
