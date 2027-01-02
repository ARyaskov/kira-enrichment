# kira-enrichment

`kira-enrichment` is an offline CLI and Rust library for interpreting gene
expression results. Test a gene list for overrepresented pathways (ORA) or a
complete signed ranking for gene set enrichment (preranked GSEA) using a
species-specific database.

## Build and install

Install from [crates.io](https://crates.io/crates/kira-enrichment) with Rust 1.100.1 or newer.

```sh
cargo install kira-enrichment --locked
kira-enrichment --help
```

For ORA, supply the genes eligible for selection as the background universe.

Build on a 64-bit host with the pinned Rust **1.101.0** toolchain. The minimum supported version is **1.100.1**. The analysis engines require AVX2 with OS register support on x86_64 or NEON on aarch64. The hardware design baseline is 4 GiB installed RAM. Measurements include Linux x86_64 and native Apple Silicon. See [hardware support](docs/HARDWARE.md).

Cargo dependencies must be available during installation. The resulting application runs without network access and without Python or R. R and Python are used in the development-only validation suites.

## Compile a knowledge database

This example uses synthetic fixtures. For real analyses, supply pinned and licensed resources and a taxon-specific gene catalog or mapping. The catalog should include eligible genes that occur in none of the sets.

```sh
kira-enrichment db build --species "Homo sapiens" --taxonomy-id 9606 \
  --id-type fixture --genes tests/fixtures/universe.tsv \
  --gmt tests/fixtures/sets.gmt --resource-release synthetic-v1 \
  --output fixture.kenrich

kira-enrichment db inspect fixture.kenrich
kira-enrichment db validate fixture.kenrich
```

Imports include GMT, GMX, TERM2GENE/TERM2NAME, GO OBO with GAF 2.2, organism-specific KEGG gene links, and Reactome pathway mapping TSVs. The CLI maps aligned memberships when the operating system can verify file immutability and otherwise uses the owned reader. Build against locally acquired resources. See [knowledge resources](docs/KNOWLEDGE_RESOURCES.md), [identifiers](docs/GENE_IDENTIFIERS.md), and [licensing](docs/DATA_LICENSES.md).

Version 0.2.2 uses only [KENRCH02](docs/KENRICH_FORMAT.md). Rebuild unsupported snapshots from their original resources. Inspection verifies the directory and summary. Use `db validate` to check the full payload and graph. Use `--db-access auto` for normal operation. Explicit `mapped` requires OS-verified immutability.

## Run ORA

```sh
printf '%s\n' g1 g2 > foreground.txt
kira-enrichment ora --db fixture.kenrich --genes foreground.txt \
  --universe tests/fixtures/universe.tsv --adjust bh --out ora-results
```

The default tail is hypergeometric overrepresentation. Less and probability-ordered two-sided alternatives are available. Projection into the universe precedes size filtering. The adjustment family includes eligible zero-overlap terms. ORA reports effect sizes, log p-values, adjusted p-values, and supporting genes. The output directory includes all tested terms, significant terms, an evidence report, an SVG dot plot, and a GraphML network. See [ORA](docs/ORA.md) and [reporting](docs/REPORTING.md).

## Run preranked GSEA

```sh
kira-enrichment gsea --db fixture.kenrich --ranking complete.rnk \
  --universe tests/fixtures/universe.tsv --min-size 2 \
  --method simple --seed 42 --threads 2 --out gsea-results
```

Supply a two-column RNK or TSV with one explicit signed score for every eligible canonical gene. The engine checks equality with the declared universe and rejects duplicate canonical entries. Simple GSEA uses size-matched gene-set permutations with sign-specific normalization. The experimental multilevel method estimates rare tails and reports unresolved cases and Monte Carlo uncertainty. See [ranking](docs/GSEA_RANKING.md), [permutations](docs/GSEA_PERMUTATIONS.md), and [multilevel inference](docs/GSEA_MULTILEVEL.md).

## Compare groups and use KIRA outputs

```sh
kira-enrichment validate-bundle --bundle tests/fixtures/scg --db fixture.kenrich --strict-universe
kira-enrichment run --bundle tests/fixtures/scg --db fixture.kenrich \
  --method both --max-marker-padj 0.05 --direction split --min-size 1 \
  --seed 42 --strict-universe --out marker-enrichment

printf 'group\tgenes\tuniverse\nA\tforeground.txt\ttests/fixtures/universe.tsv\nB\tforeground.txt\ttests/fixtures/universe.tsv\n' > groups.tsv
kira-enrichment compare --manifest groups.tsv --db fixture.kenrich \
  --scope global --threads 4 --memory-limit 512 --scratch-limit 4096 \
  --profile-json compare-profile.json --out comparison
```

For `compare`, use a TSV with `group`, `genes`, and `universe` columns. Paths are relative to the manifest. ORA can run each group separately or adjust one joint family across all groups. Use `kira-scg markers` or `kira-scg analyze` with `--export-enrichment`, `--taxonomy-id` and `--gene-id-namespace` to generate the complete bundle. ORA requires a marker probability cutoff. GSEA uses the full signed ranking independently of that cutoff. See [kira-scg interoperability](docs/INTEROPERABILITY_WITH_KIRA_SCG.md) and [comparative enrichment](docs/COMPARATIVE_ENRICHMENT.md).

Use a fresh output directory. Full evidence is the default. `--evidence significant` retains support only after final adjustment and `--evidence none` marks it omitted. A reduced file cannot reconstruct missing support. Profiles report actual workers, backing and managed execution statistics separately from scientific output. See [execution limits](docs/EXECUTION.md), [the API](docs/LIBRARY_API.md) and [paired benchmark commands](docs/BENCHMARKS.md).

## Library

```rust,no_run
use kira_enrichment::{Database, GeneUniverse, OraOptions, ora};

fn run() -> kira_enrichment::Result<()> {
    let db = Database::open("fixture.kenrich")?;
    let namespace = &db.species().canonical_namespace;
    let universe = GeneUniverse::new(&db, (0..db.gene_count() as u32).collect())?;
    let foreground = [db.resolve_required(namespace, "g1")?];
    for result in ora(&universe, &foreground, &OraOptions::default())? {
        println!("{}\t{}\t{}", result.collection, result.id, result.adjusted_p);
    }
    Ok(())
}
```

The example explicitly chooses the entire fixture catalog as background. Production clients should construct the background from the experiment. See [library API](docs/LIBRARY_API.md).

## Validation and status

See [benchmark measurements](docs/BENCHMARKS.md), [statistical validation](docs/STATISTICAL_VALIDATION.md), and the [engineering report](docs/ENGINEERING_REPORT.md). The [0.2.0 validation report](docs/VALIDATION_0.2.0.md) records PBMC3k, R and Python comparisons and release gaps, including the initial stochastic discrepancies. The [PBMC3k study](docs/GSEA_TAIL_BOUNDS.md) gives deterministic bounds for the three standard-budget fgsea discrepancies. The [calibration audit](docs/GSEA_CALIBRATION_AUDIT.md) separates sampling fluctuations from systematic tail imbalance and records the outstanding coverage failures. See the [reproduction commands](validation/README.md).

The project source is MIT-licensed. Third-party knowledge remains subject to provider terms even when encoded into a compiled database.
