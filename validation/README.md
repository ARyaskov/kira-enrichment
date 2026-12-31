# Reproducing the two-repository checks

Run from the enrichment repository in Bash. Use independent checkouts containing the bundle changes, Rust 1.100.1, Python 3.14 and fresh directories. The live test uses only the Python standard library. With cached Cargo dependencies, set `export CARGO_NET_OFFLINE=true` before building. For an offline run, also reuse the installed Python environment, R library and local archive described below. The production binaries need no network, Python or R installation.

```bash
SCG_DIR="$(cd "${KIRA_SCG_DIR:-../kira-scg}" && pwd)"
(cd "$SCG_DIR" && cargo build --release --locked)
cargo build --release --locked --examples --bins
SCG="$SCG_DIR/target/release/kira-scg"
ENRICH="$PWD/target/release/kira-enrichment"
WORK="$(mktemp -d)"
python3 -B validation/run_scg_e2e.py --scg "$SCG" --enrich "$ENRICH" --work "$WORK/live"
python3 -B validation/run_scg_e2e.py --fixture-only --enrich "$ENRICH" --work "$WORK/fixture"
```

Set the two binary paths explicitly if using separate target directories. The live command creates synthetic MEX matrices, metadata, databases, bundles and native controls. Read `$WORK/live/run.json` for the executed commands. The pairwise bundle is under `pair/enrichment`, the integrated bundle under `integrated/enrichment`, and the method outputs under `ora`, `gsea`, `ml`, `combined`, `subset` and `global`. See the [contract and individual commands](../docs/INTEROPERABILITY_WITH_KIRA_SCG.md). The fixture check alone never executes SCG. To deliberately replace the checked-in example after reviewing a producer change, use a clean checkout and run the live command with `--regenerate --work "$WORK/regenerated"` in place of its work argument. Rerun the ordinary live test with a fresh work directory to check drift.

## Independent tests

Install the [pinned R and Python environments](references/README.md) once. Activate the Python environment and export `R_LIBS_USER` for subsequent commands. See that guide for the SciPy, GSEApy, PyFgsea and ORA calibration commands and optional Broad input. Run the following checks independently. The negative control must return 1 with deliberate numerical failures. The resource probe requires macOS and uses a soft descriptor limit of 32 in the probe process.

```bash
python3 -B validation/references/run.py --binary "$ENRICH" --work "$WORK/references" --strict
python3 -B validation/references/run.py --binary "$ENRICH" --work "$WORK/negative" --strict --corrupt-expected
(cd "$SCG_DIR" && Rscript --vanilla tests/markers_interop.R "$SCG" --base-only)
python3 -B validation/scg_scipy.py "$SCG" "$WORK/scipy" > "$WORK/scipy.json"
python3 -B validation/scg_resources.py "$SCG" "$WORK/resources" > "$WORK/resources.json"
python3 -B tools/calibrate_gsea_multilevel.py "$ENRICH" --suite baseline --seeds 128 > "$WORK/baseline.json"
DIAGNOSTIC="$PWD/target/release/examples/gsea_multilevel_diagnostic"
for suite in smoke full; do
  python3 -B tools/calibrate_gsea_multilevel.py "$ENRICH" --suite "$suite" \
    --diagnostic-binary "$DIAGNOSTIC" > "$WORK/holdout-$suite.json"
  python3 -B tools/simulate_gsea_fdr.py "$ENRICH" --suite "$suite" > "$WORK/families-$suite.json"
done
```

The [multilevel study](../docs/GSEA_MULTILEVEL.md) defines the intervals, routes, seed ranges, simulated truth and acceptance rules. Review the actual coverage and unresolved counts even when the driver completes successfully.

## Opt-in PBMC3k

Use the 10x Genomics filtered hg19 MEX archive specified in SCG's analysis guide. Obtain it once if needed, or set `ARCHIVE` to a cached copy. Keep the archive, annotations and raw outputs outside both checkouts. The runner verifies the archive SHA-256 `847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5` and the pinned SCG signature and license hashes before extraction. Resource and generated file hashes are in the [recorded report](../benchmarks/pbmc3k.json).

```bash
ARCHIVE="${ARCHIVE:-$WORK/pbmc3k.tar.gz}"
if [[ ! -f "$ARCHIVE" ]]; then
  curl -fL https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz -o "$ARCHIVE"
fi
python3 -B validation/pbmc3k.py --scg "$SCG" --enrich "$ENRICH" \
  --archive "$ARCHIVE" --signatures "$SCG_DIR/signatures/human_pbmc.tsv" \
  --license "$SCG_DIR/LICENSE" --work "$WORK/pbmc" --references
python3 -B validation/inspect_pbmc_tails.py "$WORK/pbmc" > "$WORK/tail-audit.json"
```

The PBMC runner uses Unix wait4 to measure individual subprocesses. It writes `pbmc3k.json`, stage logs, `scg/enrichment`, `human.kenrich`, `combined`, `repeat` and one `ref-<contrast>/comparison.json` per contrast. The strict run preserves failures and exits nonzero after collecting all contrasts. Run the independent tail audit separately even after that exit. The latest standard-budget recheck has three failed comparisons. See [independent tail counts and coverage](../docs/GSEA_TAIL_BOUNDS.md). Omitting `--references` runs the native checks alone. See the [validation report](../docs/VALIDATION_0.2.0.md) for coverage and interpretation.

## Recheck both budgets and the coverage criteria

Keep the ordinary PBMC run above in `$WORK/pbmc`. Run the following commands from the same checkout with NumPy and R configured. Each command is independent. The first two full calibration commands, the 2,048-seed diagnostic and the original PBMC run returned 1 in the recorded study. Preserve their JSON and exit codes. The higher-precision run is an additional experiment.

```bash
python3 -B validation/pbmc3k.py --scg "$SCG" --enrich "$ENRICH" \
  --archive "$ARCHIVE" --signatures "$SCG_DIR/signatures/human_pbmc.tsv" \
  --license "$SCG_DIR/LICENSE" --work "$WORK/pbmc-precise" --references --high-precision
python3 -B validation/pbmc_gate_bounds.py "$WORK/pbmc" > "$WORK/gate-bounds.json"
python3 -B validation/pbmc_tail_oracle.py --reviewed "$WORK/pbmc" --draws 5000000 \
  --output "$WORK/pbmc-tail-oracle.json"
for n in 400000 500000; do
  python3 -B validation/pbmc_sensitivity.py --reviewed "$WORK/pbmc" \
    --binary "$ENRICH" --oracle "$WORK/pbmc-tail-oracle.json" --start "$n" \
    > "$WORK/sensitivity-$n.json"
done
for n in 100000 200000 600000; do
  python3 -B tools/calibrate_gsea_multilevel.py "$ENRICH" --suite full --require-coverage \
    --holdout-start "$n" --diagnostic-binary "$DIAGNOSTIC" > "$WORK/holdout-$n.json"
  echo "Coverage for $n exited with $?"
done
python3 -B tools/check_gsea_coverage.py "$ENRICH" --diagnostic-binary "$DIAGNOSTIC" > "$WORK/followup.json"
cp "$WORK/families-full.json" "$WORK/fdr.json"
python3 -B validation/summarize_gsea_recheck.py "$WORK" "$WORK"
```

The [stratified study](../docs/GSEA_TAIL_BOUNDS.md) adds a third disjoint full range. It retains the first two ranges regardless of the third result. The deterministic gate audit uses the standard run only. It verifies the matched inputs and budgets, counts extreme subsets and conservatively bounds the sign denominator without Monte Carlo. Its JSON records whether the reference and exact target can agree. Its exit code indicates successful computation. The strict PBMC runner owns the pass or fail decision.

If present, the reduction includes optional driver exit codes, elapsed times and peak RSS from `$WORK/measurements.json`. The last command also reads `baseline.json` from the independent tests above. It writes two reduced reports with every coverage decision and every failed reference comparison. It preserves the distinction between a completed study and a passed criterion. The input files contain the complete per-term metrics. The pair audit visits all pairs in bounded batches. The triple audit independently counts inclusive extremes on the decimal weights and the integer-rescaled weights. Run `validation/pbmc_tail_oracle.py --self-test` with Python for its small exact controls alone.

## Paired interval calibration

Use the release binaries and a fresh work directory as above. The [paired study](../docs/GSEA_INTERVAL_CALIBRATION.md) can run independently of PBMC3k. Run commands independently and preserve output when a gate returns 1. The aggregate audit checks the exact set of previous eligible rows, previous interval counts on the same draws, point summaries, budgets, resolution and family simulations. It retains every failed gate and exits 1 for any miss. Run Python with assertions enabled.

```bash
DIAGNOSTIC="$PWD/target/release/examples/gsea_multilevel_diagnostic"
python3 -B validation/check_interval_oracle.py
python3 -B tools/calibrate_gsea_multilevel.py "$ENRICH" --suite baseline --seeds 128 > "$WORK/baseline.json"
python3 -B tools/simulate_gsea_fdr.py "$ENRICH" --suite full > "$WORK/fdr.json"
for n in 100000 200000 600000 700000; do
  python3 -B tools/calibrate_gsea_multilevel.py "$ENRICH" --suite full --require-coverage \
    --holdout-start "$n" --diagnostic-binary "$DIAGNOSTIC" > "$WORK/holdout-$n.json"
  echo "Coverage for $n exited with $?"
done
python3 -B tools/check_gsea_coverage.py "$ENRICH" --diagnostic-binary "$DIAGNOSTIC" > "$WORK/followup.json"
python3 -B tools/check_gsea_directions.py "$WORK" "$ENRICH" \
  --diagnostic-binary "$DIAGNOSTIC" > "$WORK/directions.json"
python3 -B validation/summarize_gsea_intervals.py "$WORK" > "$WORK/gsea-conditional-intervals.json"
```

The directions study keeps all seven historical cases, adds every new miss and uses a separate 4,096-seed range beginning at 900000. Its result cannot replace the original or extended checks. The reference for unchanged outputs and the paired Cox comparison is the archived `benchmarks/gsea-stratified.json`.

## Calibration audit and independent confirmation

Use the pinned SciPy environment, base R and two separate release builds. The [discovery plan](gsea_calibration_plan.json) names the baseline revision. Run the paired interval commands above from each corresponding checkout, setting `WORK` to `$AUDIT` for that baseline and `$AUDIT/post` for the new version. Save the two aggregate JSON outputs as `$AUDIT/paired.json` and `$AUDIT/post/paired.json`. Use an empty directory for each collection. Set `OLD` and `NEW` to the absolute release directories. Run the following from the new checkout, with both builds unchanged. A complete report with exit code 1 records failed gates. An assertion failure, a missing report or a truncated stream invalidates the run.

```bash
python3 -B validation/test_gsea_calibration.py
python3 -B validation/check_interval_oracle.py
python3 -B validation/replicate_gsea.py "$AUDIT/data" "$OLD/kira-enrichment" \
  --diagnostic-binary "$OLD/examples/gsea_multilevel_diagnostic"
python3 -B validation/audit_gsea_calibration.py "$AUDIT/data" "$OLD/kira-enrichment" \
  --legacy > "$AUDIT/legacy.json"
python3 -B validation/replicate_gsea.py "$AUDIT/replay" "$NEW/kira-enrichment" \
  --diagnostic-binary "$NEW/examples/gsea_multilevel_diagnostic"
python3 -B validation/audit_gsea_calibration.py "$AUDIT/replay" "$NEW/kira-enrichment" \
  > "$AUDIT/replay.json"
python3 -B validation/replicate_gsea.py "$AUDIT/confirm" "$NEW/kira-enrichment" \
  --diagnostic-binary "$NEW/examples/gsea_multilevel_diagnostic" --confirmation
python3 -B validation/audit_gsea_calibration.py "$AUDIT/confirm" "$NEW/kira-enrichment" \
  --confirmation > "$AUDIT/confirm.json"
python3 -B validation/replicate_gsea.py "$AUDIT/residual" "$NEW/kira-enrichment" \
  --diagnostic-binary "$NEW/examples/gsea_multilevel_diagnostic" --residual
python3 -B validation/audit_gsea_calibration.py "$AUDIT/residual" "$NEW/kira-enrichment" \
  --residual > "$AUDIT/residual.json"
python3 -B validation/audit_gsea_followup.py "$AUDIT/post/directions.json" "$NEW/kira-enrichment" \
  --diagnostic-binary "$NEW/examples/gsea_multilevel_diagnostic" > "$AUDIT/new.json"
python3 -B validation/summarize_gsea_audit.py "$AUDIT" > "$AUDIT/report.json"
```

The [confirmation plan](gsea_confirmation_plan.json) reserves different streams for the paired comparison. A subsequent [residual test](gsea_residual_plan.json) uses two more disjoint ranges to test the remaining directional contrast with the same binaries. Each manifest hashes the executable pair, plan and compressed files. The [report](../benchmarks/gsea-calibration-audit.json) records uncompressed row hashes, point-only hashes, independent exact targets, per-block and pooled gates and diagnostics. The two builds must agree on all non-interval fields on replay. Read the [interpretation](../docs/GSEA_CALIBRATION_AUDIT.md) before using aggregate results.

## Performance regression checks

Use [the paired driver](../docs/BENCHMARKS.md) to compare isolated release builds, including full JSON rows. Run the independent checks above with the same seed ranges, source checksums and settings for both builds. Preserve the two PBMC work directories, `baseline.json`, `holdout-100000.json`, `holdout-200000.json`, `followup.json` and `fdr.json` under each root.

```bash
python3 -B validation/performance_equivalence.py "$BEFORE" "$AFTER" > "$WORK/equivalence.json"
cargo test --locked --test mapped_database --test execution_budget --test performance_cli
(ulimit -n 16 && cargo test --locked --test execution_budget)
```

The verifier requires the two complete sets of eighteen PBMC outputs and compares every parsed field, including support and leading-edge order. It excludes only the execution-stage log and binary fingerprints from PBMC summaries. For calibration it removes timing and executable digest fields recursively. A successful equality check can preserve failed statistical criteria. See [the acceptance report](../docs/PERFORMANCE_VALIDATION.md).
