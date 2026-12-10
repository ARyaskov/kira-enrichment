# Release procedure

The release workflow is gated by the production validation inventory. The readiness job reports the individual unverified requirements listed in `docs/features.json` and fails while any remain open. The workflow can exercise pre-publication stages with an existing tag in a manual dispatch.

## Continuous integration

`.github/workflows/ci.yml` runs formatting, Clippy, documentation, a crates.io dry run, debug and release tests, and minimal-feature tests on GitHub-hosted Linux x86_64, Linux aarch64, Windows x86_64, and macOS aarch64 runners. Runner availability and CPU feature support must be verified by actual runs. A successful cross-platform workflow is not evidence for untested hosts. `security.yml` installs pinned `cargo-audit` 0.23.0 and `cargo-deny` 0.22.3 and checks current RustSec advisories and project dependency policy. The checked-in `deny.toml` defines the project license and source policy.

Third-party Actions are pinned to immutable commits. At authoring time the upstream releases were checkout v7.0.1, upload-artifact v7.0.2, download-artifact v8.0.2, and crates-io-auth-action v1.0.6. Check their upstream release notes and commit identities before changing pins.

`statistics.yml` runs the SciPy and integer CLI oracle, GSEA comparators and seeded multilevel calibration. `fuzz.yml` runs Linux AddressSanitizer parser checks on pull requests and release builds, with larger manual and scheduled campaigns and a scoped Miri job. `benchmarks.yml` captures repeat synthetic workloads. The workflows have not run on GitHub in this checkout. Actionlint 1.7.12 passed locally using the verified upstream archive. No local or hosted runner execution of these workflows was completed.

## Release prerequisites

1. Finish scientific correctness, calibration, compatibility, security, and hardware validation for the release, including the mandatory checks in the implementation brief. Verify legally distributable test data and independent oracles.
2. Review the evidence for every production check in `scripts/check-release-readiness.py` before updating its corresponding inventory entry. Ensure the SBOM is generated, retained, and attached to the release. Review the Rust toolchain and dependency advisories, and record any narrowly scoped exceptions.
3. Configure GitHub branch and tag protection and a `crates-io` environment with required reviewers and tag restrictions. Verify runner capabilities and exercise the complete workflows on the exact intended revision. Check the archive contents, executable behavior, checksums, and crate package.
4. Register the crate and configure a crates.io Trusted Publisher for this repository, the `release.yml` workflow, and the protected `crates-io` environment. Initial registration and ownership are repository-owner actions. Refer to [crates.io trusted publishing](https://crates.io/docs/trusted-publishing) and the [official authentication action](https://github.com/rust-lang/crates-io-auth-action).
5. Confirm that the stable semantic version tag matches `Cargo.toml` and Rust 1.100.1, then authorize creation and pushing of the tag. Tag creation and publication are separate external actions and are not performed during ordinary development.

The current release workflow builds native GNU Linux x86_64 and aarch64, Windows x86_64 MSVC, and macOS aarch64 archives. Each build runs the binary's help command and emits a SHA-256 checksum. Linux musl and Intel macOS builds, package-installation tests, full feature compatibility, and runtime CPU validation remain release gaps. The workflow generates a CycloneDX dependency SBOM and stages it with the archives. Its generation and attachment have not been verified by an actual workflow run. The crates.io dry run verified the packaged crate and aborted upload as requested. Provenance attestations are not implemented.

The tag-triggered publishing job requests a short-lived crates.io credential through OIDC only after readiness and a protected environment. It publishes the crate and then creates the GitHub Release from uploaded archives without overwriting existing assets. Configure the environment before use. A manual workflow dispatch does not publish, and its metadata check requires a stable tag ref.

## Recovery

Crates.io versions are immutable. If publishing succeeds but GitHub Release creation fails, inspect the existing crate version, workflow artifacts, tag, and any existing release. Verify checksums before attaching missing assets manually. Do not rerun a publish step for an already published version or replace an existing artifact with different bytes. If a published package is defective, evaluate yanking it and release a new version through the normal approval process.
