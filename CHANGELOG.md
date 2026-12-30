# Changelog

## Unreleased

- Separate multilevel screening from estimation, improve movement in narrow weighted tails and expose experimental Monte Carlo intervals. Add independent PBMC3k tail counts, precision comparisons and strict calibration checks.

## 0.2.0

- Accept a single complete SCG enrichment bundle with strict validation, explicit ORA selection, signed GSEA, split and combined output, and independent correction families. Add joint CLI, PBMC3k, R reference, held-out calibration and GSEA simulation suites. Separate inference outcomes from uncertainty diagnostics.

- Add an offline Rust library and CLI for species-scoped mapping, knowledge compilation, ORA, and preranked GSEA.
- Import custom collections, GO OBO and GAF, and local Reactome and KEGG membership files.
- Compare ORA across groups with explicit experimental universes.
- Generate evidence reports, plot and network exports, and reproducible statistical fixtures.
- Add development CI and gated release workflows.
- Validate pinned yeast GO and human Reactome imports and record limited GSEA reference comparisons.
