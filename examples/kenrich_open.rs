//! Measure verified KENRICH open performance via the public readers.

use std::{
    io::{self, Read, Write},
    path::PathBuf,
    time::Instant,
};

use clap::{Parser, ValueEnum};
use kira_enrichment::{Database, Result};
use serde_json::json;

#[derive(Clone, Copy, ValueEnum)]
enum Reader {
    Owned,
    Auto,
    Mapped,
}

#[derive(Parser)]
struct Args {
    #[arg(long)]
    db: PathBuf,
    #[arg(long, value_enum)]
    reader: Reader,
    /// Retain the verified database until the benchmark driver signals on stdin.
    #[arg(long)]
    hold: bool,
}

fn main() -> Result<()> {
    let args = Args::parse();
    let access = match args.reader {
        Reader::Owned => "owned",
        Reader::Auto => "auto",
        Reader::Mapped => "mapped",
    };
    let start = Instant::now();
    let database = Database::open_access(args.db, access)?;
    let open_ms = start.elapsed().as_secs_f64() * 1000.0;
    let start = Instant::now();
    database.validate()?;
    let graph_ms = start.elapsed().as_secs_f64() * 1000.0;
    let counts = json!({
        "genes": database.gene_count(),
        "sets": database.sets().len(),
        "memberships": database.metadata().incidence_count,
    });
    println!(
        "{}",
        json!({
            "open_ms": open_ms, "graph_ms": graph_ms, "counts": counts,
            "requested_access": access, "actual_access": database.access_mode(),
            "fallback": database.access_fallback(), "mapped_virtual_bytes": database.mapped_bytes(),
            "managed_resident_bytes": database.resident_bytes(), "file_sha256": database.file_sha256(),
        })
    );
    io::stdout().flush()?;
    if args.hold {
        let mut signal = [0];
        io::stdin().read_exact(&mut signal)?;
        std::hint::black_box(database);
    }
    Ok(())
}
