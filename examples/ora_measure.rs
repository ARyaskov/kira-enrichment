//! Deterministic synthetic batch ORA and persistent-index measurement.

use std::{collections::HashSet, fs, path::PathBuf, time::Instant};

use clap::Parser;
use kira_enrichment::{
    Database, DatabaseBuilder, Error, GeneId, GeneUniverse, OraExecution, OraOptions, Result,
    Species, hardware, ora_batch_profiled,
};
use serde_json::json;

#[derive(Parser)]
struct Options {
    #[arg(long, default_value_t = 20_000, value_parser = clap::value_parser!(u32).range(1000..=1_000_000))]
    genes: u32,
    #[arg(long, default_value_t = 4_000, value_parser = clap::value_parser!(u32).range(1..=100_000))]
    sets: u32,
    #[arg(long, default_value_t = 32, value_parser = clap::value_parser!(u32).range(1..=10_000))]
    groups: u32,
    #[arg(long, default_value_t = 250, value_parser = clap::value_parser!(u32).range(1..))]
    foreground_size: u32,
    #[arg(long, default_value_t = 1)]
    threads: usize,
    /// Unique destination for the generated snapshot, removed on completion.
    #[arg(long)]
    temp_database: PathBuf,
}

fn elapsed(start: Instant) -> f64 {
    start.elapsed().as_secs_f64() * 1000.0
}

struct Snapshot(PathBuf);
impl Drop for Snapshot {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

fn main() -> Result<()> {
    let options = Options::parse();
    if options.foreground_size > options.genes {
        return Err(Error::Invalid(
            "foreground size exceeds the universe".into(),
        ));
    }
    let start = Instant::now();
    let genes: Vec<_> = (0..options.genes)
        .map(|id| format!("GENE{id:08}"))
        .collect();
    let mut builder = DatabaseBuilder::new(Species {
        name: "Synthetic fixture".into(),
        taxonomy_id: 9606,
        canonical_namespace: "custom".into(),
    });
    for gene in &genes {
        builder.add_gene(gene);
    }
    for term in 0..options.sets {
        let size = 10 + term % 250;
        let members = (0..size).map(|member| {
            let id = (u64::from(term) * 43 + u64::from(member) * 97) % u64::from(options.genes);
            &genes[id as usize]
        });
        builder.add_set(
            "synthetic",
            &format!("SET{term:08}"),
            "Synthetic set",
            "",
            members,
        );
    }
    let built = builder.build()?;
    let build_ms = elapsed(start);
    let start = Instant::now();
    built.save(&options.temp_database)?;
    let snapshot = Snapshot(options.temp_database);
    let save_ms = elapsed(start);
    let bytes = fs::metadata(&snapshot.0)?.len();
    drop(built);
    drop(genes);
    let start = Instant::now();
    let db = Database::open(&snapshot.0)?;
    let open_ms = elapsed(start);
    let universe = GeneUniverse::new(&db, (0..options.genes).collect())?;
    let foregrounds = (0..options.groups)
        .map(|group| {
            (0..options.foreground_size)
                .map(|k| {
                    ((u64::from(k) + 59 * u64::from(group)) % u64::from(options.genes)) as GeneId
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let jobs: Vec<_> = foregrounds
        .iter()
        .map(|fg| (&universe, fg.as_slice()))
        .collect();
    let start = Instant::now();
    let (results, profile) = ora_batch_profiled(
        &jobs,
        &OraOptions::default(),
        &OraExecution {
            threads: options.threads,
            ..Default::default()
        },
    )?;
    let ora_ms = elapsed(start);

    let mut validated = 0;
    for (rows, fg) in results.iter().zip(&foregrounds) {
        let reference: HashSet<_> = fg.iter().copied().collect();
        if rows.len() != options.sets as usize {
            return Err(Error::Invalid("incorrect ORA testing family size".into()));
        }
        for row in rows.iter().take(80) {
            let set = &db.sets()[db
                .sets()
                .binary_search_by(|set| set.id.as_str().cmp(row.id))
                .unwrap()];
            let overlap: Vec<_> = set
                .members
                .iter()
                .filter(|gene| reference.contains(gene))
                .copied()
                .collect();
            if row.genes != overlap {
                return Err(Error::Invalid(
                    "ORA overlap disagrees with HashSet oracle".into(),
                ));
            }
            validated += 1;
        }
    }
    println!(
        "{}",
        json!({
            "dataset": "deterministic synthetic v1", "universe": options.genes,
            "foreground_size": options.foreground_size, "gene_sets": options.sets,
            "groups": options.groups, "threads_requested": options.threads,
            "actual_workers":profile.workers,"cache":profile.cache,"first_job":profile.jobs.first(),
            "host_backend": format!("{:?}", hardware::detect()?),
            "database_size_bytes": bytes, "build_ms": build_ms, "save_ms": save_ms,
            "open_ms": open_ms, "ora_ms": ora_ms, "validated_overlap_rows": validated,
        })
    );
    Ok(())
}
