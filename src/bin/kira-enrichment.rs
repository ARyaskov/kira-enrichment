#[path = "cli/commands.rs"]
mod commands;
#[path = "cli/input.rs"]
mod input;

use std::{io, process::ExitCode};

use clap::Parser;
use kira_enrichment::Error;

fn main() -> ExitCode {
    let cli = commands::Cli::parse();
    match commands::run(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(Error::Io(error)) if error.kind() == io::ErrorKind::BrokenPipe => ExitCode::SUCCESS,
        Err(Error::Json(error)) if error.io_error_kind() == Some(io::ErrorKind::BrokenPipe) => {
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("kira-enrichment: {error}");
            ExitCode::FAILURE
        }
    }
}
