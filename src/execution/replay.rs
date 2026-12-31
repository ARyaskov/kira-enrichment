use super::{Execution, IO_BUFFER, MIB, Reservation, ScratchFile};
use crate::{Database, Error, GeneId, OraResult, Result};
use serde::{Deserialize, Serialize, de::DeserializeOwned};
use std::{
    io::{self, BufRead, BufReader, BufWriter, Cursor, Read, Write},
    marker::PhantomData,
};

enum Storage {
    Memory {
        bytes: Vec<u8>,
        reservation: Reservation,
    },
    Disk {
        output: BufWriter<ScratchFile>,
        reservation: Reservation,
    },
    Empty,
}

struct Sink {
    execution: Execution,
    cap: usize,
    storage: Storage,
}

impl Write for Sink {
    fn write(&mut self, input: &[u8]) -> io::Result<usize> {
        if let Storage::Memory { bytes, reservation } = &mut self.storage
            && let Some(size) = bytes
                .len()
                .checked_add(input.len())
                .filter(|&size| size <= self.cap)
        {
            if size <= bytes.capacity() {
                bytes.extend_from_slice(input);
                return Ok(input.len());
            }
            // Amortize growth for many small fields without letting Vec
            // select an unreserved capacity. Spill if another stage has
            // claimed the remaining resident budget.
            let capacity = size
                .max(bytes.capacity().saturating_mul(2))
                .max(256)
                .min(self.cap);
            if reservation
                .grow("in-memory result replay", capacity - bytes.capacity())
                .is_ok()
            {
                bytes
                    .try_reserve_exact(capacity - bytes.len())
                    .map_err(io::Error::other)?;
                bytes.extend_from_slice(input);
                return Ok(input.len());
            }
        }
        if matches!(self.storage, Storage::Memory { .. }) {
            let file = self.execution.scratch().map_err(io::Error::other)?;
            let reservation = self
                .execution
                .reserve("result spool write buffer", IO_BUFFER)
                .map_err(io::Error::other)?;
            let mut output = BufWriter::with_capacity(IO_BUFFER, file);
            if let Storage::Memory { bytes, .. } =
                std::mem::replace(&mut self.storage, Storage::Empty)
            {
                output.write_all(&bytes)?;
            }
            self.storage = Storage::Disk {
                output,
                reservation,
            };
        }
        match &mut self.storage {
            Storage::Disk { output, .. } => output.write(input),
            _ => Err(io::Error::other("result spool is unavailable")),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.storage {
            Storage::Disk { output, .. } => output.flush(),
            _ => Ok(()),
        }
    }
}

enum Source {
    Memory(Cursor<Vec<u8>>, Reservation),
    Disk(BufReader<ScratchFile>, Reservation),
}

impl Read for Source {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Memory(input, _admission) => input.read(out),
            Self::Disk(input, _admission) => input.read(out),
        }
    }
}

impl BufRead for Source {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            Self::Memory(input, _) => input.fill_buf(),
            Self::Disk(input, _) => input.fill_buf(),
        }
    }
    fn consume(&mut self, n: usize) {
        match self {
            Self::Memory(input, _) => input.consume(n),
            Self::Disk(input, _) => input.consume(n),
        }
    }
}

/// Bounded private stream of typed results. Independent records are
/// serialized directly to the spool, with one record materialized per replay.
pub struct Spool<T> {
    sink: Sink,
    count: usize,
    failed: bool,
    item: PhantomData<T>,
}

impl<T: DeserializeOwned> Spool<T> {
    pub fn new(execution: &Execution) -> Result<Self> {
        let reservation = execution.reserve("result spool", 0)?;
        Ok(Self {
            sink: Sink {
                execution: execution.clone(),
                cap: (execution.options().memory_limit_bytes / 32).min(MIB),
                storage: Storage::Memory {
                    bytes: Vec::new(),
                    reservation,
                },
            },
            count: 0,
            failed: false,
            item: PhantomData,
        })
    }

    /// The serialized schema must match the replay type. This also allows
    /// serialization through a borrowed projection of the stored type.
    pub fn push<S: Serialize>(&mut self, value: &S) -> Result<()> {
        if self.failed {
            return Err(Error::Invalid("result spool previously failed".into()));
        }
        self.failed = true;
        serde_json::to_writer(&mut self.sink, value)?;
        self.sink.write_all(b"\n")?;
        self.count = self
            .count
            .checked_add(1)
            .ok_or_else(|| Error::Invalid("too many replay records".into()))?;
        self.failed = false;
        Ok(())
    }

    pub fn finish(self) -> Result<Replay<T>> {
        if self.failed {
            return Err(Error::Invalid("result spool previously failed".into()));
        }
        let source = match self.sink.storage {
            Storage::Memory { bytes, reservation } => {
                Source::Memory(Cursor::new(bytes), reservation)
            }
            Storage::Disk {
                output,
                reservation,
            } => {
                let mut file = output.into_inner().map_err(|e| e.into_error())?;
                file.rewind()?;
                // Enlarge only if admitted. A small budget retains the
                // same streaming fallback and does not truncate long records.
                let mut reservation = reservation;
                let extra = 7 * IO_BUFFER;
                let capacity = if reservation.grow("result replay read buffer", extra).is_ok() {
                    IO_BUFFER + extra
                } else {
                    IO_BUFFER
                };
                Source::Disk(BufReader::with_capacity(capacity, file), reservation)
            }
            Storage::Empty => return Err(Error::Invalid("result spool is unavailable".into())),
        };
        Ok(Replay {
            source,
            item: PhantomData,
            remaining: self.count,
        })
    }
}

/// Streaming reader for a completed result spool.
pub struct Replay<T> {
    source: Source,
    item: PhantomData<T>,
    remaining: usize,
}

impl<T: DeserializeOwned> Replay<T> {
    pub fn next_record(&mut self) -> Result<Option<T>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        // Compact JSON escapes embedded line breaks. Parse directly from
        // the existing buffer when a complete record is available. A record
        // spanning buffers is decoded incrementally without a second copy.
        let row = loop {
            let bytes = self.source.fill_buf()?;
            if bytes.is_empty() {
                return Err(Error::Invalid("truncated result spool".into()));
            }
            if let Some(end) = bytes.iter().position(|&b| b == b'\n') {
                if end == 0 {
                    self.source.consume(1);
                    continue;
                }
                let row = serde_json::from_slice(&bytes[..end])?;
                self.source.consume(end + 1);
                break row;
            }
            break serde_json::Deserializer::from_reader(&mut self.source)
                .into_iter::<T>()
                .next()
                .ok_or_else(|| Error::Invalid("truncated result spool".into()))??;
        };
        self.remaining -= 1;
        Ok(Some(row))
    }
}

/// Owned ORA record for retaining one group's results without borrowing two
/// snapshots. The immutable database supplies canonical display text on replay.
#[derive(Serialize, Deserialize)]
pub struct OraRecord {
    collection: String,
    id: String,
    population: usize,
    foreground: usize,
    original_size: usize,
    effective_size: usize,
    overlap: usize,
    expected_overlap: f64,
    gene_ratio: f64,
    background_ratio: f64,
    fold_enrichment: f64,
    rich_factor: f64,
    odds_ratio: Option<f64>,
    odds_ratio_infinite: bool,
    p_value: f64,
    log_p_bits: u64,
    adjusted_p: f64,
    log_adjusted_p_bits: u64,
    family_size: usize,
    genes: Vec<GeneId>,
    evidence_omitted: bool,
}

impl OraRecord {
    pub fn from_row(row: OraResult<'_>) -> Self {
        Self {
            collection: row.collection.to_owned(),
            id: row.id.to_owned(),
            population: row.population,
            foreground: row.foreground,
            original_size: row.original_size,
            effective_size: row.effective_size,
            overlap: row.overlap,
            expected_overlap: row.expected_overlap,
            gene_ratio: row.gene_ratio,
            background_ratio: row.background_ratio,
            fold_enrichment: row.fold_enrichment,
            rich_factor: row.rich_factor,
            odds_ratio: row.odds_ratio,
            odds_ratio_infinite: row.odds_ratio_infinite,
            p_value: row.p_value,
            log_p_bits: row.log_p.to_bits(),
            adjusted_p: row.adjusted_p,
            log_adjusted_p_bits: row.log_adjusted_p.to_bits(),
            family_size: row.family_size,
            genes: row.genes,
            evidence_omitted: row.evidence_omitted,
        }
    }

    pub fn into_row<M: AsRef<[GeneId]>>(self, db: &Database<M>) -> Result<OraResult<'_>> {
        let ordinal = db
            .sets()
            .binary_search_by(|s| {
                (s.collection.as_str(), s.id.as_str())
                    .cmp(&(self.collection.as_str(), self.id.as_str()))
            })
            .map_err(|_| Error::Invalid("ORA replay term is missing from the snapshot".into()))?;
        let term = &db.sets()[ordinal];
        Ok(OraResult {
            collection: term.collection.as_str(),
            id: term.id.as_str(),
            name: term.name.as_str(),
            population: self.population,
            foreground: self.foreground,
            original_size: self.original_size,
            effective_size: self.effective_size,
            overlap: self.overlap,
            expected_overlap: self.expected_overlap,
            gene_ratio: self.gene_ratio,
            background_ratio: self.background_ratio,
            fold_enrichment: self.fold_enrichment,
            rich_factor: self.rich_factor,
            odds_ratio: self.odds_ratio,
            odds_ratio_infinite: self.odds_ratio_infinite,
            p_value: self.p_value,
            log_p: f64::from_bits(self.log_p_bits),
            adjusted_p: self.adjusted_p,
            log_adjusted_p: f64::from_bits(self.log_adjusted_p_bits),
            family_size: self.family_size,
            genes: self.genes,
            evidence_omitted: self.evidence_omitted,
        })
    }
}
