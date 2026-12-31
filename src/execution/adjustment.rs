use super::{Execution, IO_BUFFER, Reservation, ScratchFile};
use crate::{
    Error, Result,
    stats::{Adjustment, AdjustmentSweep},
};
use std::{
    cmp::Ordering,
    io::{BufReader, BufWriter, Read, Write},
};

#[derive(Clone, Copy)]
struct Record {
    ordinal: u64,
    log: f64,
}
const RECORD_BYTES: usize = 16;

impl Record {
    fn read(reader: &mut impl Read) -> Result<Self> {
        let mut bits = [0u8; RECORD_BYTES];
        reader.read_exact(&mut bits)?;
        Ok(Self {
            ordinal: u64::from_le_bytes(bits[..8].try_into().unwrap()),
            log: f64::from_le_bytes(bits[8..].try_into().unwrap()),
        })
    }

    fn write(self, writer: &mut impl Write) -> Result<()> {
        let mut bits = [0u8; RECORD_BYTES];
        bits[..8].copy_from_slice(&self.ordinal.to_le_bytes());
        bits[8..].copy_from_slice(&self.log.to_le_bytes());
        writer.write_all(&bits)?;
        Ok(())
    }
}

#[derive(Clone, Copy)]
enum Order {
    Ordinal,
    Probability,
    ReverseProbability,
}

impl Order {
    fn compare(self, left: &Record, right: &Record) -> Ordering {
        let ordinal = left.ordinal.cmp(&right.ordinal);
        match self {
            Self::Ordinal => ordinal,
            Self::Probability => left.log.total_cmp(&right.log).then(ordinal),
            Self::ReverseProbability => left.log.total_cmp(&right.log).then(ordinal).reverse(),
        }
    }
}

struct Run(ScratchFile);

impl Run {
    fn read(mut self) -> Result<RunReader> {
        let remaining = self.0.size / RECORD_BYTES as u64;
        self.0.reopen()?;
        Ok(RunReader {
            reader: BufReader::with_capacity(IO_BUFFER, self.0),
            remaining,
        })
    }
}

struct RunReader {
    reader: BufReader<ScratchFile>,
    remaining: u64,
}

impl RunReader {
    fn next(&mut self) -> Result<Option<Record>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        let record = Record::read(&mut self.reader)?;
        self.remaining -= 1;
        Ok(Some(record))
    }
}

struct Sorter {
    execution: Execution,
    order: Order,
    capacity: usize,
    buffer: Vec<Record>,
    reservation: Reservation,
    // Each occupied slot represents an exponentially larger run. Merge
    // as chunks arrive, holding at most two readers and one writer open.
    runs: [Option<Run>; u64::BITS as usize],
}

impl Sorter {
    fn new(execution: &Execution, order: Order, capacity: usize) -> Result<Self> {
        Ok(Self {
            order,
            capacity,
            execution: execution.clone(),
            buffer: Vec::new(),
            reservation: execution.reserve("adjustment sort buffer", 0)?,
            runs: std::array::from_fn(|_| None),
        })
    }

    fn push(&mut self, record: Record) -> Result<()> {
        if self.buffer.len() == self.capacity {
            self.flush()?;
        }
        if self.buffer.len() == self.buffer.capacity() {
            let current = self.buffer.len();
            let next = (current.max(32).saturating_mul(2)).min(self.capacity);
            self.reservation
                .grow("adjustment sort buffer", (next - current) * RECORD_BYTES)?;
            self.buffer
                .try_reserve_exact(next - current)
                .map_err(|_| Error::Invalid("cannot allocate adjustment sort buffer".into()))?;
        }
        self.buffer.push(record);
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        if self.buffer.is_empty() {
            return Ok(());
        }
        let mut run = {
            let _io = self.execution.reserve("adjustment run output", IO_BUFFER)?;
            let mut output = BufWriter::with_capacity(IO_BUFFER, self.execution.scratch()?);
            self.buffer
                .sort_unstable_by(|a, b| self.order.compare(a, b));
            for record in self.buffer.drain(..) {
                record.write(&mut output)?;
            }
            let mut file = output.into_inner().map_err(|e| e.into_error())?;
            file.close();
            Run(file)
        };
        for slot in &mut self.runs {
            match slot.take() {
                None => {
                    *slot = Some(run);
                    return Ok(());
                }
                Some(previous) => {
                    run = merge(&self.execution, self.order, previous, run)?;
                }
            }
        }
        Err(Error::Invalid("too many adjustment runs".into()))
    }

    fn is_external(&self) -> bool {
        self.runs.iter().any(Option::is_some)
    }

    fn finish(mut self) -> Result<Sorted> {
        if !self.is_external() {
            self.buffer
                .sort_unstable_by(|a, b| self.order.compare(a, b));
            return Ok(Sorted::Memory(self.buffer.into_iter(), self.reservation));
        }
        self.flush()?;
        drop(self.buffer);
        drop(self.reservation);
        let mut run = None;
        for current in self.runs.into_iter().flatten() {
            run = Some(match run {
                None => current,
                Some(previous) => merge(&self.execution, self.order, previous, current)?,
            });
        }
        let io = self
            .execution
            .reserve("adjustment replay buffer", IO_BUFFER)?;
        Ok(Sorted::Disk(run.unwrap().read()?, io))
    }
}

fn merge(execution: &Execution, order: Order, left: Run, right: Run) -> Result<Run> {
    let _io = execution.reserve("adjustment merge buffers", 3 * IO_BUFFER)?;
    let (mut left, mut right) = (left.read()?, right.read()?);
    let mut output = BufWriter::with_capacity(IO_BUFFER, execution.scratch()?);
    let (mut a, mut b) = (left.next()?, right.next()?);
    while let (Some(ra), Some(rb)) = (a, b) {
        if order.compare(&ra, &rb).is_le() {
            ra.write(&mut output)?;
            a = left.next()?;
        } else {
            rb.write(&mut output)?;
            b = right.next()?;
        }
    }
    if let Some(record) = a.or(b) {
        record.write(&mut output)?;
        let reader = if a.is_some() { &mut left } else { &mut right };
        while let Some(record) = reader.next()? {
            record.write(&mut output)?;
        }
    }
    let mut file = output.into_inner().map_err(|e| e.into_error())?;
    file.close();
    Ok(Run(file))
}

enum Sorted {
    Memory(std::vec::IntoIter<Record>, Reservation),
    Disk(RunReader, Reservation),
}

impl Sorted {
    fn next(&mut self) -> Result<Option<Record>> {
        match self {
            Self::Memory(rows, _admission) => Ok(rows.next()),
            Self::Disk(rows, _admission) => rows.next(),
        }
    }
}

/// Accumulates one complete log-p family in insertion order.
/// Push zero for unresolved hypotheses and restore their missing state on replay.
pub struct AdjustmentFamily {
    sorter: Sorter,
    method: Adjustment,
    len: usize,
}

impl AdjustmentFamily {
    pub fn new(execution: &Execution, method: Adjustment) -> Result<Self> {
        let memory = execution.options().memory_limit_bytes;
        let bytes = execution
            .options()
            .adjustment_buffer_bytes
            .unwrap_or((memory / 8).min(8 * super::MIB));
        let capacity = (bytes.min(memory) / RECORD_BYTES).max(1);
        let order = match method {
            Adjustment::None | Adjustment::Bonferroni => Order::Ordinal,
            Adjustment::Holm => Order::Probability,
            _ => Order::ReverseProbability,
        };
        Ok(Self {
            sorter: Sorter::new(execution, order, capacity)?,
            method,
            len: 0,
        })
    }

    pub fn push(&mut self, log_p: f64) -> Result<()> {
        if log_p.is_nan() || log_p > 0. {
            return Err(Error::Invalid(
                "log p-values must belong to [-infinity, 0]".into(),
            ));
        }
        self.sorter.push(Record {
            ordinal: self.len as u64,
            log: log_p,
        })?;
        self.len = self
            .len
            .checked_add(1)
            .ok_or_else(|| Error::Invalid("adjustment family too large".into()))?;
        Ok(())
    }

    pub fn finish(self) -> Result<AdjustedFamily> {
        let Self {
            sorter,
            method,
            len,
        } = self;
        let mut sweep = AdjustmentSweep::new(len, method);
        if !sorter.is_external() {
            let Sorter {
                order,
                mut buffer,
                reservation,
                ..
            } = sorter;
            if !matches!(order, Order::Ordinal) {
                buffer.sort_unstable_by(|a, b| order.compare(a, b));
            }
            for record in &mut buffer {
                record.log = sweep.next(record.log);
            }
            if !matches!(order, Order::Ordinal) {
                // Ordinals are a permutation of input positions. Restore
                // in place without a second sort or another full buffer.
                for index in 0..buffer.len() {
                    while buffer[index].ordinal as usize != index {
                        let destination = buffer[index].ordinal as usize;
                        buffer.swap(index, destination);
                    }
                }
            }
            return Ok(AdjustedFamily {
                records: Sorted::Memory(buffer.into_iter(), reservation),
                remaining: len,
                total: len,
                sweep: None,
            });
        }
        let execution = sorter.execution.clone();
        {
            let mut counts = execution.0.counts.lock().unwrap();
            counts.spilled_families = counts.spilled_families.saturating_add(1);
        }
        let capacity = sorter.capacity;
        let mut input = sorter.finish()?;
        if matches!(method, Adjustment::None | Adjustment::Bonferroni) {
            return Ok(AdjustedFamily {
                records: input,
                remaining: len,
                total: len,
                sweep: Some(sweep),
            });
        }
        let mut restored = Sorter::new(&execution, Order::Ordinal, capacity)?;
        while let Some(mut record) = input.next()? {
            record.log = sweep.next(record.log);
            restored.push(record)?;
        }
        drop(input);
        Ok(AdjustedFamily {
            records: restored.finish()?,
            remaining: len,
            total: len,
            sweep: None,
        })
    }
}

/// Streams adjusted values in original family order.
pub struct AdjustedFamily {
    records: Sorted,
    remaining: usize,
    total: usize,
    sweep: Option<AdjustmentSweep>,
}

impl AdjustedFamily {
    pub fn len(&self) -> usize {
        self.total
    }

    pub fn is_empty(&self) -> bool {
        self.total == 0
    }

    pub fn next_log(&mut self) -> Result<Option<f64>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        let record = self
            .records
            .next()?
            .ok_or_else(|| Error::Invalid("truncated adjustment run".into()))?;
        if (self.total - self.remaining) as u64 != record.ordinal {
            return Err(Error::Invalid("invalid adjustment run order".into()));
        }
        self.remaining -= 1;
        Ok(Some(
            self.sweep
                .as_mut()
                .map_or(record.log, |sweep| sweep.next(record.log)),
        ))
    }
}
