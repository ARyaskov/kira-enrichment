//! Run fixed or varying pilots without the adaptive permutation screen.

use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::PathBuf;

use clap::{Parser, ValueEnum};
use kira_enrichment::gsea::{GseaMethod, GseaOptions, ScoreType, diagnose_multilevel};
use kira_enrichment::stats::Adjustment;
use kira_enrichment::{Database, Error, Result};

#[derive(Clone, Copy, ValueEnum)]
enum Direction {
    Standard,
    Positive,
    Negative,
}

#[derive(Parser)]
struct Options {
    #[arg(long)]
    db: PathBuf,
    #[arg(long)]
    ranking: PathBuf,
    #[arg(long, value_enum)]
    score: Direction,
    #[arg(long)]
    weight: f64,
    #[arg(long)]
    start_seed: u64,
    #[arg(long)]
    seeds: u64,
    #[arg(long)]
    fixed_pilot_seed: Option<u64>,
    #[arg(long, default_value_t = 8)]
    replicates: usize,
}

fn main() -> Result<()> {
    let args = Options::parse();
    let end = args
        .start_seed
        .checked_add(args.seeds)
        .ok_or_else(|| Error::Invalid("diagnostic seed range overflows u64".into()))?;
    let db = Database::open_access(&args.db, "auto")?;
    let namespace = &db.species().canonical_namespace;
    let mut ranking = Vec::new();
    for (index, line) in BufReader::new(File::open(&args.ranking)?)
        .lines()
        .enumerate()
    {
        let line = line?;
        let malformed = || Error::Invalid(format!("invalid diagnostic RNK row {}", index + 1));
        let (id, score) = line.split_once('\t').ok_or_else(malformed)?;
        let score = score.parse::<f64>().map_err(|_| malformed())?;
        ranking.push((db.resolve_required(namespace, id)?, score));
    }
    let universe: Vec<_> = ranking.iter().map(|row| row.0).collect();
    let mut options = GseaOptions {
        adjustment: Adjustment::None,
        weight: args.weight,
        method: GseaMethod::Multilevel,
        score_type: match args.score {
            Direction::Standard => ScoreType::Standard,
            Direction::Positive => ScoreType::Positive,
            Direction::Negative => ScoreType::Negative,
        },
        ..GseaOptions::default()
    };
    options.multilevel.replicates = args.replicates;
    let mut output = BufWriter::new(std::io::stdout().lock());
    for seed in args.start_seed..end {
        options.seed = seed;
        let rows = diagnose_multilevel(&db, &ranking, &universe, &options, args.fixed_pilot_seed)?;
        serde_json::to_writer(&mut output, &rows)?;
        output.write_all(b"\n")?;
    }
    output.flush()?;
    Ok(())
}
