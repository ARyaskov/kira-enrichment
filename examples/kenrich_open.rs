//! Measure verified KENRICH open performance via the public readers.

use std::{path::PathBuf, time::Instant};

use clap::{Parser, ValueEnum};
use kira_enrichment::{Database, Error, GeneId, Result};
use serde_json::{Value, json};

#[derive(Clone, Copy, ValueEnum)]
enum Reader {
    Owned,
    Mapped,
}

#[derive(Parser)]
struct Args {
    #[arg(long)]
    db: PathBuf,
    #[arg(long, value_enum)]
    reader: Reader,
}

fn statistics(db: &Database<impl AsRef<[GeneId]>>) -> Value {
    json!({
        "genes": db.gene_count(),
        "sets": db.sets().len(),
        "memberships": db.sets().iter().map(|set| set.members.as_ref().len()).sum::<usize>(),
    })
}

fn main() -> Result<()> {
    let args = Args::parse();
    let start = Instant::now();
    let (open_ms, stats) = match args.reader {
        Reader::Owned => {
            let database = Database::open(args.db)?;
            (
                start.elapsed().as_secs_f64() * 1000.0,
                statistics(&database),
            )
        }
        Reader::Mapped => {
            let database = Database::open_prefer_mapped(args.db)?;
            let elapsed = start.elapsed().as_secs_f64() * 1000.0;
            if !database.has_mapped_memberships() {
                return Err(Error::Invalid(
                    "benchmark requires a verified mmap and aligned membership section".into(),
                ));
            }
            (elapsed, statistics(&database))
        }
    };
    println!("{}", json!({"open_ms": open_ms, "counts": stats}));
    Ok(())
}
