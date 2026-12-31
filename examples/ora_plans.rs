//! Paired timing samples for projection and exact overlap strategies.

use std::time::Instant;

use clap::Parser;
use kira_enrichment::{
    Database, DatabaseBuilder, Error, GeneId, GeneUniverse, OraCounting, OraExecution, OraOptions,
    OraProjection, OraWorkspace, Result, Species, hardware,
};
use serde_json::json;
use sha2::{Digest, Sha256};

#[derive(Parser)]
struct Args {
    /// Use a power of two so the permutation of gene positions is exact.
    #[arg(long, default_value_t = 8192)]
    genes: usize,
    #[arg(long, default_value_t = 240, value_parser = clap::value_parser!(u32).range(8..=4000))]
    terms: u32,
    #[arg(long, default_value_t = 7, value_parser = clap::value_parser!(u32).range(1..=100))]
    repetitions: u32,
    #[arg(long, default_value_t = 1)]
    threads: usize,
}

fn fixture(genes: usize, terms: u32) -> Result<Database> {
    let mut builder = DatabaseBuilder::new(Species {
        taxonomy_id: 9606,
        name: "Synthetic planner comparison".into(),
        canonical_namespace: "fixture".into(),
    });
    let names: Vec<_> = (0..genes).map(|id| format!("g{id:06}")).collect();
    for name in &names {
        builder.add_gene(name.clone());
    }
    for term in 0..terms as usize {
        let size = match term % 4 {
            0 | 1 => 12 + term % 53,
            2 => genes / 8,
            _ => genes / 2,
        };
        let collection = if term % 8 < 4 { "mixed-a" } else { "mixed-b" };
        let offset = term * 677;
        let step = 1 + 2 * (term ^ (term / 7));
        let members = (0..size).map(|member| names[(offset + member * step) % genes].as_str());
        builder.add_set(collection, &format!("t{term:05}"), "", "", members);
    }
    builder.build()
}

fn main() -> Result<()> {
    let args = Args::parse();
    if !(4096..=65536).contains(&args.genes) || !args.genes.is_power_of_two() {
        return Err(Error::Invalid(
            "genes must be a power of two from 4096 to 65536".into(),
        ));
    }
    let db = fixture(args.genes, args.terms)?;
    let weights: Vec<_> = (0..args.genes)
        .map(|i| ((i * 2521) % args.genes) as GeneId)
        .collect();
    let plans = [
        OraCounting::Auto,
        OraCounting::Sorted,
        OraCounting::Bitmap,
        OraCounting::Postings,
    ];
    let options = OraOptions {
        max_size: args.genes,
        ..OraOptions::default()
    };
    let run = OraExecution {
        threads: args.threads,
        ..OraExecution::default()
    };
    let mut cases = Vec::new();
    for (background, draws) in [
        (args.genes / 16, 4),
        (args.genes / 2, 64),
        (args.genes / 2, 512),
        (args.genes / 2, 2048),
        (args.genes - 8, 64),
        (args.genes, 32),
        (args.genes, args.genes / 2),
    ] {
        let universe = GeneUniverse::new(&db, weights[..background].to_vec())?;
        let foreground = &weights[..draws];
        let mut reference = None;
        let mut samples = Vec::new();
        for sample in 0..=args.repetitions {
            for index in 0..plans.len() {
                let strategy = plans[(sample as usize + index) % plans.len()];
                let projection = OraProjection::new_with_strategy(&universe, &options, strategy)?;
                let mut workspace = OraWorkspace::default();
                let (rows, cold) = projection.analyze_reusing(
                    foreground,
                    &options,
                    &run,
                    strategy,
                    &mut workspace,
                )?;
                let started = Instant::now();
                let (warm_rows, warm) = projection.analyze_reusing(
                    foreground,
                    &options,
                    &run,
                    strategy,
                    &mut workspace,
                )?;
                let repeated_query_seconds = started.elapsed().as_secs_f64();
                let encoded = serde_json::to_vec(&rows)?;
                let digest = Sha256::digest(encoded);
                if reference.get_or_insert(digest) != &digest
                    || Sha256::digest(serde_json::to_vec(&warm_rows)?) != digest
                {
                    return Err(Error::Invalid(format!(
                        "scientific result changed for {strategy:?}, background {background}, foreground {draws}",
                    )));
                }
                if sample != 0 {
                    samples.push(json!({
                        "sample": sample,
                        "plan": format!("{strategy:?}"),
                        "first_query": cold,
                        "repeated_query": warm,
                        "repeated_query_seconds": repeated_query_seconds,
                    }));
                }
            }
        }
        let digest: String = reference
            .expect("warm-up ran")
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        cases.push(json!({"background": background, "draws": draws,
                          "result_sha256": digest, "samples": samples}));
    }
    let output = json!({
        "mode": "in_memory_build",
        "backend": format!("{:?}", hardware::detect()?),
        "architecture": std::env::consts::ARCH,
        "genes": args.genes,
        "terms": args.terms,
        "dense_bitmap_terms": (0..db.sets().len()).filter(|&i| db.bitmap(i).is_some()).count(),
        "requested_threads": args.threads,
        "repetitions": args.repetitions,
        "evidence": "all",
        "cases": cases,
    });
    println!("{}", serde_json::to_string_pretty(&output)?);
    Ok(())
}
