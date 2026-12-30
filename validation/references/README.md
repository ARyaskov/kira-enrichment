# Independent statistical references

These development tools run the native CLI and separate R processes on identical,
explicit inputs. The Rust binary requires none of the reference dependencies.
The synthetic fixture uses artificial gene IDs, including unannotated genes and
an annotation outside the assay universe.

## Environment and commands

The pinned R environment uses R 4.6.2 and Bioconductor 3.24. Install the reference
packages into a separate library. The installer verifies direct package versions
after installation and fails on a registry version mismatch. The result JSON
records loaded transitive package versions through R's session information.

```sh
cargo build --release --locked
work="$(mktemp -d)"
export R_LIBS_USER="$work/r"
mkdir -p "$R_LIBS_USER"
Rscript --vanilla validation/references/install.R
python3 validation/references/run.py --binary target/release/kira-enrichment \
  --work "$work/reference" --strict
```

Keep the R library outside Git, or set `R_LIBS_USER` to any installed private
library and run the final command offline. A clean room with the libraries
already installed does not require a connection. The package pins are from
[Bioconductor 3.24](https://bioconductor.org/about/release-announcements/),
[fgsea](https://bioconductor.org/packages/fgsea),
[clusterProfiler](https://bioconductor.org/packages/clusterProfiler),
[DOSE](https://bioconductor.org/packages/DOSE),
[topGO](https://bioconductor.org/packages/topGO), and
[GO.db](https://bioconductor.org/packages/GO.db).

Run the existing SciPy, GSEApy, PyFgsea, and ORA calibration tools on the same binary.
The [Python constraints](requirements.txt) record the measured macOS arm64
environment using releases from the [SciPy](https://pypi.org/project/scipy/),
[GSEApy](https://pypi.org/project/gseapy/) and [PyFgsea](https://pypi.org/project/pyfgsea/)
registries.

```sh
python3.14 -m venv "$work/python"
"$work/python/bin/python" -m pip install -r validation/references/requirements.txt
"$work/python/bin/python" tools/validate_fisher.py target/release/kira-enrichment
"$work/python/bin/python" tools/validate_gsea_comparators.py target/release/kira-enrichment
python3 tools/calibrate_ora.py target/release/kira-enrichment --replications 128
```

Run the negative control with `--corrupt-expected --work "$work/negative"`.
It perturbs an independently computed expected log probability by 0.01 and must
exit 1. `--strict` fails on a missing required comparator. A non-comparable
diagnostic is retained separately from numerical failures.

## Reference semantics

- Base R uses `phyper` for both one-sided tails and `fisher.test` on each
  matched 2-by-2 table. The two-sided log reference independently sums
  hypergeometric masses at or below the observed mass using the relative
  mass comparison tolerance from R. The full family includes zero-overlap
  terms. R's `p.adjust` evaluates all six supported corrections. For
  extreme tails, a rescaled family supplies an independent log-adjusted
  reference. Clipping scaled entries at 1 leaves the adjusted probability
  of the far smaller target unchanged. Ordinary absolute tolerance is
  `1e-12`, finite log tolerance is `1e-9`, and probabilities with a
  nonzero reference are also checked with `1e-8` relative tolerance where
  a direct fixed-margin oracle is available.
- `clusterProfiler::enricher` receives TERM2GENE, the foreground, an explicit
  universe, the same size limits and cutoff 1. The harness compares the
  returned memberships, foreground, universe and tested terms first.
  The harmonized diagnostic checks the package's actual reported margins
  and returned family against exact integer upper tails and BH. A native
  rerun uses the same package-projected membership, explicit universe,
  foreground and returned testing family.
- `topGO` uses the classic Fisher test on synthetic GO BP annotations. The
  diagnostic uses the exact feasible genes and propagated ontology
  membership returned by topGO. The driver creates the BP term lookup from
  the installed GO.db annotation table for topGO's lookup by name. The classic
  test uses the topology to project membership and applies the ordinary fixed
  margin calculation with local data. The native rerun uses that same
  projected membership and feasible universe.
- The independent R score walk runs over every rank and matches canonical
  deterministic tie ordering. It checks ES to `1e-12` and compares ordered
  leading edges from the enriched end. `fgseaSimple` and `fgseaMultilevel`
  receive the same projected hypotheses. Their native behavior for tied
  ranks is inspected separately. Differences attributable to input ties
  are reported as non-comparable. The database export independently audits
  the projected GMT memberships and tested family before comparing statistics.
- Small finite nulls are also enumerated using integer walks for weight zero
  or one. A balanced walk with equal positive and negative excursions has ES
  zero. Native inference conditions on strictly signed scores, while fgsea
  uses inclusive sign denominators. In these cases the report preserves the
  direct discrepancies and checks each engine against the exact denominator
  for its own convention. The scenario with 24 ranks and four hits has 638
  balanced scores among 10,626 draws.
- R uses serial BiocParallel execution, Mersenne-Twister and independent seeds. The Rust native run uses
  seed 42 and its own RNG. Simple p-value agreement is assessed within
  four pooled binomial standard errors with a finite resolution allowance.
  The illustrative NES tolerance is `0.08 * sqrt(20000 / permutations)`.
  Multilevel nominal p agreement uses a factor of three diagnostic.
  R's `log2err` is recorded as a package-specific metric. The unweighted rare
  case has an exact enumerated positive tail and a factor of three bound
  on the independent multilevel estimates. These finite benchmark conditions
  apply to the specified inputs and draws.

For a separate sensitivity run, pass `--high-precision` with a fresh work directory. The driver keeps the seeds, score checks and factor of three bound. It raises multilevel initial draws to at least 20,000 in both engines, fgsea sample size from 101 to 1,001 and native particles, replicates and maximum evaluations to 1,024, 16 and 10,000,000. The NES tolerance tightens with the number of initial draws. Simple GSEA is unchanged. Keep the original strict result even when this run passes.

## Matched external input

Submit a GMT using canonical IDs, an explicit one-column ORA universe and
foreground and a full two-column signed ranking. The GSEA universe is the full
ranking. The optional KENRICH database must agree with the projected GMT after
mapping. If absent, the driver builds a temporary database with the full catalog.
Supply a valid subset of options for ORA alone, GSEA alone or both. Raw evidence
and large outputs stay in the fresh work directory.

```sh
python3 validation/references/run.py --binary target/release/kira-enrichment \
  --db "$DB" --gmt "$GMT" --foreground "$FOREGROUND" --universe "$ORA_BACKGROUND" \
  --ranking "$RNK" --min-size 10 --max-size 500 --permutations 10000 \
  --work "$work/matched"
```

An optional locally generated Broad GSEAPreranked export can be supplied as
`--broad-export`. Normalize the table to tab-delimited columns `id`, `es` and
`nes`. Match the rank input, exponent, size limits and term IDs in the external
run. The importer reports score discrepancies on shared IDs. It cannot establish
the tested family or null distribution from this export. Software and data are
supplied separately.

## Output

`comparison.json` uses schema `kira.enrichment.references/1` with summaries in
`totals` and per-scenario records in `scenario_results`. Each comparison records
`comparison`, a `status` of `pass`, `fail`, `non-comparable` or `unavailable`,
and the applicable counts, numerical errors and reasons. The report also
records command arguments, return codes, elapsed seconds, environment versions
and content digests. Scenario directories contain the exact normalized request,
complete R reference, method membership projections, captured CLI outputs and
diagnostic streams. The [recorded macOS arm64 summary](evidence-macos-arm64.json)
provides a snapshot. The commands above execute independent comparators.
