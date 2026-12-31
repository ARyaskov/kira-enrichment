# Performance pass validation, 0.2.0

This is a comparison with the clean 569a2513 revision. All production changes are in kira-enrichment. The SCG binary and species-specific signature inputs were held fixed. The [scientific comparison](../benchmarks/performance-equivalence.json) records exact release binary digests, pinned input hashes, canonical row fingerprints and each failed coverage check. The [performance data](BENCHMARKS.md) uses separate measurements. No acceptance threshold, seed, evaluation limit, routing rule or estimator changed.

| Check | Baseline | Candidate | Disposition |
| --- | --- | --- | --- |
| PBMC3k standard, nine contrasts | 232 pass, 2 fail, 18 non-comparable | 232 pass, 2 fail, 18 non-comparable | Existing failures, CD8_T_cells and B_cells at R seed 104760 |
| PBMC3k high precision | 234 pass, 0 fail, 18 non-comparable | 234 pass, 0 fail, 18 non-comparable | Additional experiment |
| Multilevel holdout starting 100000 | 72/78 | 72/78 | Coverage gate failed |
| Multilevel holdout starting 200000 | 76/78 | 76/78 | Coverage gate failed |
| Follow-up, 2,048 seeds per case | 6/8 | 6/8 | Coverage gate failed |
| Full family simulations | 512 trials | 512 trials | Identical scientific fields, experimental diagnostics |
| Synthetic strict R | 60 pass, 7 non-comparable | 60 pass, 7 non-comparable | No failures or unavailable comparisons |
| Corrupted R expectations | 18 failures | 18 failures | Negative control correctly exits 1 |

Both sets of eighteen full PBMC result arrays match after JSON parsing. The exact oracle with five million independent triples and the existing rare-tail strata reproduced the archived [tail audit](../benchmarks/pbmc-tail-oracle.json). The two extra sensitivity ranges starting at 400000 and 500000 reproduced the baseline trials exactly. The [previous diagnosis](GSEA_REVALIDATION.md) and the original failures remain applicable. The high-precision result never replaces the standard one. The baseline 128-seed diagnostic suite, two full holdouts, follow-up and FDR simulations match after removing executable checksums and elapsed times. No missing prior coverage check was accepted. The PBMC global replay additionally forced 64-byte adjustment buffers. Both ORA and GSEA spilled. Each run retained all eighteen arrays and matched its in-memory global counterpart.

The independent [controls and execution profiles](../benchmarks/performance-controls.json) include SciPy Fisher and hypergeometric tests on 189 rows, GSEApy and PyFgsea, ORA simulations, GO and Reactome checks and replay. The largest absolute SciPy Fisher error was 4.45e-16 or less. The release-pinned yeast run tested 2,609 terms with 50 discoveries. The human Reactome control tested 1,226 pathways with 30 discoveries. Membership, canonical identifiers and exact tails were checked against independently constructed maps. The signature and pathway positive controls assess implementation behavior only.

## Reproduction

Use [the validation commands](../validation/README.md) for Python, R, live SCG, both PBMC budgets, the exact oracle and the calibration checks. The ordinary PBMC and the two full coverage commands intentionally retain their nonzero exits. For the real resource checks set `RESOURCES` to the directory in [the benchmark instructions](BENCHMARKS.md).

```bash
cargo fmt --all -- --check
cargo check --workspace --all-targets --locked
cargo clippy --workspace --all-targets --all-features --locked -- -D warnings
cargo clippy --workspace --all-targets --no-default-features --locked -- -D warnings
cargo test --workspace --all-features --locked
cargo test --workspace --no-default-features --locked
cargo test --workspace --all-features --release --locked
cargo test --workspace --doc --all-features --locked
cargo build --release --locked --examples --bins
cargo doc --workspace --all-features --no-deps --locked
git diff --check
ENRICH="$PWD/target/release/kira-enrichment"
python3 -B tools/validate_go_release.py "$ENRICH" "$RESOURCES/go-basic.obo" "$RESOURCES/YEAST-mod.gaf.gz" --release 2026-08-05
python3 -B tools/validate_reactome_release.py "$ENRICH" "$RESOURCES/NCBI2Reactome.txt" --release 98
python3 -B scripts/check-release-readiness.py
```

The first eleven commands passed on macOS arm64 using cached dependencies with Cargo offline. The three test configurations passed 79 tests each including one doctest. The SCG fixture and live runs completed 10 and 26 commands. A Linux arm64 OrbStack guest passed all eight storage integration tests using the real sealed mapping and ordinary-file fallback. The [storage report](KENRICH_FORMAT.md) includes the exact setup. The release check separately returned 1 with eight open criteria. No release action was taken.

## Scope and remaining checks

The native M1 run covered NEON. No current native AVX2, Windows, hosted CI, physical 4 GiB host or controlled cold-cache timings were available. The [fuzz procedure](../fuzz/README.md) requires the pinned nightly, Miri and cargo-fuzz. Those tools were absent locally and the Linux x86_64 sanitizer environment was unavailable. Both current corpus seeds were generated through the production CLI and validated, including a 513-member bitmap. The parser tests in normal Cargo suites include malformed boundaries and rehashed invalid relations. This evidence does not substitute for sanitizer or Miri runs.

The managed limit covers cooperating allocations and workspace admission. It excludes the OS, allocator and caller-owned data as described in [execution](EXECUTION.md). Source parsing precedes build admission. One complete comparison must fit. Output to stdout is incremental and cannot be rolled back. A failed command must not be consumed as a complete stream. An abrupt kill can leave private scratch files. The profile's standalone `hash_seconds` measures provenance assembly and digest finalization. File hashing occurs within validated reads and input parsing, so the field does not isolate all SHA-256 work.
