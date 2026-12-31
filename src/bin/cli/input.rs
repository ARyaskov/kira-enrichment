pub use kira_enrichment::input::{digest, reader};
use kira_enrichment::{Error, Result};
use std::{io::BufRead, path::Path};

pub fn table(path: &Path) -> Result<csv::Reader<Box<dyn BufRead>>> {
    table_from(path, reader(path)?)
}
fn table_from(path: &Path, source: Box<dyn BufRead>) -> Result<csv::Reader<Box<dyn BufRead>>> {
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
        .from_reader(source))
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

use kira_enrichment::execution::{Execution, Reservation};
use sha2::{Digest, Sha256};
use std::{cell::RefCell, fs::File, io::Read, rc::Rc};

struct Hashed(File, Rc<RefCell<Sha256>>);
impl Read for Hashed {
    fn read(&mut self, bytes: &mut [u8]) -> std::io::Result<usize> {
        let n = self.0.read(bytes)?;
        self.1.borrow_mut().update(&bytes[..n]);
        Ok(n)
    }
}
pub struct InputDigest(Option<Rc<RefCell<Sha256>>>);
impl InputDigest {
    pub fn finish(self) -> Option<String> {
        self.0.map(|hash| {
            hash.borrow()
                .clone()
                .finalize()
                .iter()
                .map(|byte| format!("{byte:02x}"))
                .collect()
        })
    }
}

type Table = csv::Reader<Box<dyn BufRead>>;
/// Hash compressed bytes from the same descriptor being parsed. Call
/// finish only after the CSV parser has consumed the complete stream.
pub fn hashed_table(path: &Path) -> Result<(Table, InputDigest)> {
    if path == Path::new("-") {
        return Ok((table(path)?, InputDigest(None)));
    }
    let hash = Rc::new(RefCell::new(Sha256::new()));
    let raw = Hashed(File::open(path)?, hash.clone());
    let reader = kira_enrichment::input::decoded_reader(Box::new(raw))?;
    Ok((table_from(path, reader)?, InputDigest(Some(hash))))
}

pub struct Loaded<T> {
    pub rows: Vec<T>,
    pub sha256: Option<String>,
    pub allocation: Reservation,
}

pub fn resolved<T>(
    path: &Path,
    exec: &Execution,
    ranked: bool,
    mut parse: impl FnMut(&str, f64) -> Result<T>,
) -> Result<Loaded<T>> {
    let (mut table, hash) = hashed_table(path)?;
    let mut rows = Vec::new();
    let mut allocation = exec.reserve("input keys", 0)?;
    for (i, record) in table.records().enumerate() {
        let row = record.map_err(|e| csv_error(path, e))?;
        if row.len() != 1 + usize::from(ranked)
            || row[0].is_empty()
            || (!ranked && row[0].trim() != &row[0])
        {
            return Err(Error::Invalid(format!(
                "{}: invalid {} on row {}",
                path.display(),
                if ranked { "ranking" } else { "identifier" },
                i + 1
            )));
        }
        if i == 0 && &row[0] == "gene_id" && (!ranked || &row[1] == "score") {
            continue;
        }
        let score = if ranked {
            row[1].parse::<f64>().map_err(|_| {
                Error::Invalid(format!(
                    "{}: invalid ranking score on row {}",
                    path.display(),
                    i + 1
                ))
            })?
        } else {
            0.
        };
        if rows.len() == rows.capacity() {
            let extra = rows.capacity().max(64);
            allocation.grow("input keys", extra.saturating_mul(size_of::<T>()))?;
            rows.try_reserve_exact(extra)
                .map_err(|_| Error::Invalid("cannot allocate input keys".into()))?;
        }
        rows.push(parse(&row[0], score)?);
    }
    if rows.is_empty() && !ranked {
        return Err(Error::Invalid(format!(
            "{}: no gene identifiers",
            path.display()
        )));
    }
    Ok(Loaded {
        rows,
        sha256: hash.finish(),
        allocation,
    })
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
