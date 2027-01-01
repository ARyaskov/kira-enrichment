# Parser fuzzing

Use the pinned nightly and cargo-fuzz to run the Linux x86_64 AddressSanitizer suite. The seed generator uses the production Rust 1.101.0 CLI and the checked-in synthetic fixtures.

```sh
rustup toolchain install nightly-2026-10-13 --profile minimal
cargo +1.101.0 install --locked cargo-fuzz --version 0.13.2
cargo +nightly-2026-10-13 metadata --locked --manifest-path fuzz/Cargo.toml --format-version 1
cargo +1.101.0 build --locked --bin kira-enrichment
python3 -B fuzz/run.py --binary target/debug/kira-enrichment
```

The five targets exercise the public OBO, GAF, GMT, GMX, TERM2GENE, KEGG, Reactome mapping and hierarchy, and owned KENRICH readers. They check structural invariants on accepted data. The KENRICH seed uses the current public database compiler. A second pass recomputes the structural digest and section digests for bounded mutations to exercise packed strings, both incidence directions and GO structural validation. The historical sanitizer measurements below predate the current layout. Invalid inputs may return controlled parser errors. A passing campaign only covers the executed inputs.

Smoke runs request 4,096 executions per target. Scheduled and manual campaigns allow up to 90 seconds or one million executions per target. Each input is limited to 64 KiB and five seconds. AddressSanitizer instruments the Rust parser code, and libFuzzer bounds process memory. The script supervises the entire invocation, including Cargo's build, with a six-minute limit per target.

Corpora and generated inputs stay in temporary storage and are removed when the script exits. A failing fuzz process fails the workflow. The workflow does not publish generated inputs or crash artifacts.

## Local evidence

The Linux x86_64 ASan and LeakSanitizer smoke run completed 4,096 executions for each of the five targets. A larger KENRICH campaign with the checked-in framed and raw input paths completed 1,000,000 executions in 14 seconds, reported 2,027 instrumented edges, and peaked at 525 MiB RSS. Neither run found a sanitizer error. The checked-in workflow has been linted locally. Its hosted execution remains unverified.

The pinned Miri toolchain also passed all six pure parser unit tests locally. Miri does not cover native memory mappings in this suite. Use `cargo +nightly-2026-10-13 miri test --locked --lib knowledge::tests` to reproduce. The scheduled workflow runs this check alongside the longer fuzz campaign.

For the current layout, run `cargo +nightly-2026-10-13 miri test --locked --lib database::layout::tests` alongside the knowledge parser tests. The performance pass verified generation and exhaustive CLI validation of both the ordinary and the dense KENRCH02 seeds. The sanitizer and Miri results above belong to earlier runs. They do not certify the current parser.
