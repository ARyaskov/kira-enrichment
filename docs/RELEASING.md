# Release procedure

Run `python3 scripts/check-release-readiness.py` for the strict production audit. It returns 1 for every inventory with outstanding requirements. Publishing an experimental version does not certify production readiness.

The release workflow requires successful CI, security, statistics, parser fuzzing, metadata, native builds and SBOM jobs for this ref. The readiness job passes their results to `scripts/check-release-readiness.py --workflow`. Failed, missing, cancelled or skipped prerequisites block publication. The script reports the following exact recorded gaps in the Actions log and job summary.

* The [GSEA calibration audit](GSEA_CALIBRATION_AUDIT.md), [external reference discrepancies](GSEA_TAIL_BOUNDS.md), FDR simulations and unmeasured biological benchmarks remain open. The workflow preserves their original scientific criteria.
* The historical hosted release, native platform and security inventory records describe previous coverage. Current job results control the corresponding workflow prerequisites. A successful run does not update the inventory.

An unrecognized state for a required check, a missing entry, or an unverified crates.io dry run blocks publication. The approved states are explicit in the script. Review changes to them separately. Run `python3 -B scripts/test_release.py` for offline regression checks.

## Continuous integration

`.github/workflows/ci.yml` runs formatting, Clippy, documentation, a crates.io dry run, debug and release tests, and minimal-feature tests on GitHub-hosted Linux x86_64, Linux aarch64, Windows x86_64, and macOS aarch64 runners. Runner availability and CPU feature support must be verified by actual runs. A successful cross-platform workflow is not evidence for untested hosts. `security.yml` installs pinned `cargo-audit` 0.23.0 and `cargo-deny` 0.22.3 and checks current RustSec advisories and project dependency policy. The checked-in `deny.toml` defines the project license and source policy.

Third-party Actions are pinned to immutable commits. At authoring time the upstream releases were checkout v7.0.1, upload-artifact v7.0.2, download-artifact v8.0.2, and crates-io-auth-action v1.0.6. Check their upstream release notes and commit identities before changing pins.

`statistics.yml` runs the SciPy and integer CLI oracle, GSEA comparators and seeded multilevel calibration. `fuzz.yml` runs Linux AddressSanitizer parser checks on pull requests and release builds, with larger manual and scheduled campaigns and a scoped Miri job. `benchmarks.yml` captures repeat synthetic workloads. The workflows have not run on GitHub in this checkout. Actionlint 1.7.12 passed locally using the verified upstream archive. No local or hosted runner execution of these workflows was completed.

## Release prerequisites

1. Review scientific correctness, calibration, compatibility, security and hardware evidence. Document outstanding limitations in the release notes. Complete every requirement before claiming production readiness. Verify legally distributable test data and independent oracles.
2. Review the evidence for every production check in `scripts/check-release-readiness.py` before updating its corresponding inventory entry. Ensure the SBOM is generated, retained, and attached to the release. Review the Rust toolchain and dependency advisories, and record any narrowly scoped exceptions.
3. Configure GitHub branch and tag protection and a `crates-io` environment with required reviewers and tag restrictions. Verify runner capabilities and exercise the complete workflows on the exact intended revision. Check the archive contents, executable behavior, checksums, and crate package.
4. Register the crate and configure a crates.io Trusted Publisher for this repository, the `release.yml` workflow, and the protected `crates-io` environment. Initial registration and ownership are repository-owner actions. Refer to [crates.io trusted publishing](https://crates.io/docs/trusted-publishing) and the [official authentication action](https://github.com/rust-lang/crates-io-auth-action).
5. Confirm that the stable semantic version tag matches `Cargo.toml` and Rust 1.100.1, then authorize creation and pushing of the tag. Tag creation and publication are separate external actions and are not performed during ordinary development.

The current release workflow builds native GNU Linux x86_64 and aarch64, Windows x86_64 MSVC, and macOS aarch64 archives. Each build runs the binary's help command and emits a SHA-256 checksum. Linux musl and Intel macOS builds, package-installation tests, full feature compatibility, and runtime CPU validation remain release gaps. The workflow generates a CycloneDX dependency SBOM and stages it with the archives. Its generation and attachment have not been verified by an actual workflow run. The crates.io dry run verified the packaged crate and aborted upload as requested. Provenance attestations are not implemented.

Only a push of a stable `vX.Y.Z` tag matching `Cargo.toml` can publish. Manual dispatch on an existing tag runs the checks without publishing.

The protected `crates-io` job reads the crates.io sparse index for the exact package name and version. An existing non-yanked version skips both OIDC authentication and Cargo upload. Version matching alone does not prove that a manually uploaded crate was built from the tag. Verify the original source revision before pushing its tag. A yanked version or malformed index stops the job. HTTP 404 means the crate is absent. The first publication requires its owner.

For a missing version the job obtains a short-lived OIDC token, checks again for a concurrent upload, runs `cargo publish --locked --registry crates-io` if still needed and waits for index visibility. The GitHub Release step also runs when the crate already exists. It creates the release with the archives, checksums and SBOM, or preserves an existing published release with all expected asset names.

## Recovery

Crates.io versions are immutable. If publishing succeeds but GitHub Release creation fails, inspect the existing crate version, workflow artifacts, tag, and any existing release. Verify checksums before attaching missing assets manually. A rerun checks the registry again and skips existing versions. An existing draft or missing asset requires manual review. The workflow never replaces an existing asset and does not compare the contents of same-named files. If a published package is defective, evaluate yanking it and release a new version through the normal approval process.
