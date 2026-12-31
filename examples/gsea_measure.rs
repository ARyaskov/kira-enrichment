//! Reproducible synthetic preranked GSEA measurement and rare-tail calibration.

use std::time::Instant;

use clap::{Parser, ValueEnum};
use kira_enrichment::{
    Database, DatabaseBuilder, GeneId, Result, Species,
    gsea::{GseaMethod, GseaOptions, ScoreType, gsea},
};
use serde_json::{Value, json};

#[derive(Clone, Copy, ValueEnum)]
enum Workload {
    Simple,
    Calibration,
}

#[derive(Parser)]
struct Options {
    #[arg(value_enum, default_value = "simple")]
    workload: Workload,
    #[arg(long, default_value_t = 1)]
    threads: usize,
}

fn fixture(size: usize, sets: usize, calibration: bool) -> Result<Database> {
    let genes: Vec<_> = (0..size).map(|i| format!("GENE{i:05}")).collect();
    let mut builder = DatabaseBuilder::new(Species {
        taxonomy_id: 9606,
        name: "synthetic fixture".into(),
        canonical_namespace: "custom".into(),
    });
    for gene in &genes {
        builder.add_gene(gene.clone());
    }
    for set in 0..sets {
        let members = if calibration { 4 } else { 16 + set % 80 };
        let indices = (0..members).map(|member| {
            if calibration {
                member
            } else {
                (set * 97 + member * 193) % size
            }
        });
        builder.add_set(
            "synthetic",
            &format!("SET{set:05}"),
            "synthetic",
            "",
            indices.map(|index| &genes[index]),
        );
    }
    builder.build()
}

fn simple_run(
    db: &Database,
    ranking: &[(GeneId, f64)],
    universe: &[GeneId],
    threads: usize,
) -> Result<Value> {
    let options = GseaOptions {
        threads,
        ..GseaOptions::default()
    };
    let start = Instant::now();
    let (results, profile) = kira_enrichment::gsea::gsea_profiled(
        db,
        ranking,
        universe,
        &options,
        kira_enrichment::gsea::Projection::Auto,
        kira_enrichment::gsea::EdgePolicy::All,
    )?;
    let elapsed_ms = start.elapsed().as_secs_f64() * 1_000.0;
    Ok(json!({
        "workload":"simple","profile":profile,
        "analysis_ms": elapsed_ms,
        "universe_size": universe.len(),
        "groups": 1,
        "gene_set_count": results.len(),
        "minimum_effective_gene_set_size": results.iter().map(|r| r.effective_size).min(),
        "maximum_effective_gene_set_size": results.iter().map(|r| r.effective_size).max(),
        "weight": options.weight,
        "permutations_per_size": options.permutations,
        "seed": options.seed,
        "unresolved": results.iter().filter(|r| r.p_value.is_none()).count(),
        "threads": threads,
    }))
}

fn calibration_run(db: &Database, ranking: &[(GeneId, f64)], universe: &[GeneId]) -> Result<Value> {
    let options = GseaOptions {
        method: GseaMethod::Multilevel,
        score_type: ScoreType::Positive,
        weight: 0.0,
        ..GseaOptions::default()
    };
    // Only the set of the first four genes has positive ES of exactly one.
    // The probability of drawing that set uniformly is 1 / choose(24, 4).
    let exact: f64 = 1.0 / 10_626.0;
    let start = Instant::now();
    let trials = 32;
    let mut estimated = Vec::new();
    let mut coverage = 0;
    let mut evaluations = Vec::new();
    for seed in 0..trials {
        let result = &gsea(
            db,
            ranking,
            universe,
            &GseaOptions {
                seed,
                ..options.clone()
            },
        )?[0];
        evaluations.push(result.evaluations);
        if let (Some(p), Some(se)) = (result.p_value, result.log_monte_carlo_se) {
            estimated.push(p);
            coverage += usize::from((p.ln() - exact.ln()).abs() <= 1.96 * se);
        }
    }
    let elapsed_ms = start.elapsed().as_secs_f64() * 1_000.0;
    let average =
        (!estimated.is_empty()).then(|| estimated.iter().sum::<f64>() / estimated.len() as f64);
    Ok(json!({
        "workload": "calibration",
        "analysis_ms": elapsed_ms,
        "universe_size": universe.len(),
        "groups": 1,
        "gene_set_count": 1,
        "effective_gene_set_size": 4,
        "weight": options.weight,
        "permutations_per_seed": options.permutations,
        "multilevel_particles": options.multilevel.particles,
        "multilevel_replicates": options.multilevel.replicates,
        "multilevel_moves": options.multilevel.moves,
        "expected_p": exact,
        "mean_estimated_p": average,
        "relative_bias": average.map(|mean| mean / exact - 1.0),
        "approximate_log_interval_nominal_coverage": 0.95,
        "approximate_log_intervals_covering_exact": coverage,
        "resolved": estimated.len(),
        "unresolved": trials as usize - estimated.len(),
        "minimum_multilevel_evaluations": evaluations.iter().min(),
        "maximum_multilevel_evaluations": evaluations.iter().max(),
        "first_seed": 0,
        "last_seed": trials - 1,
        "threads": 1,
    }))
}

fn main() -> Result<()> {
    let options = Options::parse();
    let calibration = matches!(options.workload, Workload::Calibration);
    let (size, sets) = if calibration {
        (24, 1)
    } else {
        (20_000, 2_000)
    };
    let database = fixture(size, sets, calibration)?;
    let universe: Vec<_> = (0..size as GeneId).collect();
    let ranking: Vec<_> = universe
        .iter()
        .map(|&id| (id, size as f64 / 2.0 - f64::from(id)))
        .collect();
    let measurement = match options.workload {
        Workload::Simple => simple_run(&database, &ranking, &universe, options.threads)?,
        Workload::Calibration => calibration_run(&database, &ranking, &universe)?,
    };
    println!("{measurement}");
    Ok(())
}
