pub use kira_enrichment::input::{digest, reader};
use kira_enrichment::{Error, Result};
use std::{io::BufRead, path::Path};

pub fn table(path: &Path) -> Result<csv::Reader<Box<dyn BufRead>>> {
    let path_name = path.to_string_lossy();
    let uncompressed = path_name.trim_end_matches(".gz").trim_end_matches(".bgz");
    let delimiter = if uncompressed.ends_with(".csv") {
        b','
    } else {
        b'\t'
    };
    Ok(csv::ReaderBuilder::new()
        .has_headers(false)
        .delimiter(delimiter)
        .from_reader(reader(path)?))
}

pub fn csv_error(path: &Path, error: csv::Error) -> Error {
    Error::Invalid(format!("{}: {error}", path.display()))
}

pub fn gene_list(path: &Path) -> Result<Vec<String>> {
    let mut result = Vec::new();
    for (i, row) in table(path)?.records().enumerate() {
        let row = row.map_err(|e| csv_error(path, e))?;
        if row.len() != 1 || row[0].trim().is_empty() || row[0].trim() != &row[0] {
            return Err(Error::Invalid(format!(
                "{}: row {} must contain one nonempty identifier",
                path.display(),
                i + 1
            )));
        }
        if i == 0 && row.get(0) == Some("gene_id") {
            continue;
        }
        result.push(row[0].to_owned());
    }
    if result.is_empty() {
        return Err(Error::Invalid(format!(
            "{}: no gene identifiers",
            path.display()
        )));
    }
    Ok(result)
}

pub fn ranking(path: &Path) -> Result<Vec<(String, f64)>> {
    let mut result = Vec::new();
    for (i, row) in table(path)?.records().enumerate() {
        let row = row.map_err(|e| csv_error(path, e))?;
        if row.len() != 2 || row[0].is_empty() {
            return Err(Error::Invalid(format!(
                "{}: row {} requires gene ID and score",
                path.display(),
                i + 1
            )));
        }
        if i == 0 && row.get(0) == Some("gene_id") && row.get(1) == Some("score") {
            continue;
        }
        let score = row[1].parse::<f64>().map_err(|_| {
            Error::Invalid(format!(
                "{}: invalid ranking score on row {}",
                path.display(),
                i + 1
            ))
        })?;
        result.push((row[0].to_owned(), score));
    }
    Ok(result)
}

pub fn column(header: &csv::StringRecord, name: &str) -> Result<usize> {
    let matches: Vec<_> = header
        .iter()
        .enumerate()
        .filter(|&(_, key)| key == name)
        .collect();
    if let [(index, _)] = matches.as_slice() {
        Ok(*index)
    } else {
        Err(Error::Invalid(format!(
            "expected exactly one {name:?} column"
        )))
    }
}

pub fn require_one_stdin(paths: &[&Path]) -> Result<()> {
    if paths.iter().filter(|p| ***p == *Path::new("-")).count() > 1 {
        return Err(Error::Invalid(
            "stdin can supply one input per command".into(),
        ));
    }
    Ok(())
}
