# Contributing

Use the Rust version in `rust-toolchain.toml`. Changes to a biological or statistical method should state the null model, eligible universe, correction family, and expected behavior for undefined values. Add a test with an independent oracle where practical. Use synthetic fixtures or verify redistribution rights before committing any resource.

```sh
cargo fmt --all -- --check
cargo clippy --locked --all-targets -- -D warnings
cargo test --locked --all-targets
```

For probability changes, run the SciPy comparison in [statistical validation](docs/STATISTICAL_VALIDATION.md). For performance changes, report the workload, hardware, thread count, runtime, peak RSS, and agreement with the baseline. Update `docs/features.json` when public functionality or its verification changes.
