//! Sparse term-to-group chains in emission order. One descriptor regardless
//! of how many terms or comparisons contribute to the index.
use super::*;

const END: u64 = u64::MAX;

pub struct OccurrenceIndex {
    heads: Vec<(u64, u64)>,
    records: Vec<[u64; 2]>,
    disk: Option<ScratchFile>,
    count: u64,
    execution: Execution,
    _heads: Reservation,
    _records: Option<Reservation>,
}

impl OccurrenceIndex {
    pub fn new(execution: &Execution, terms: usize) -> Result<Self> {
        let heads = execution.reserve("occurrence directory", terms.saturating_mul(16))?;
        let mut directory = Vec::new();
        directory
            .try_reserve_exact(terms)
            .map_err(|_| Error::Invalid("occurrence directory allocation failed".into()))?;
        directory.resize(terms, (END, END));
        Ok(Self {
            heads: directory,
            records: Vec::new(),
            disk: None,
            count: 0,
            execution: execution.clone(),
            _heads: heads,
            _records: None,
        })
    }
    pub fn push(&mut self, term: usize, group: usize) -> Result<()> {
        let (head, tail) = self
            .heads
            .get_mut(term)
            .ok_or_else(|| Error::Invalid("unknown occurrence term".into()))?;
        if self.count == 0 {
            let capacity = (self.execution.available_bytes() / 64 / 16).min(65536);
            self._records = Some(self.execution.reserve("occurrences", capacity * 16)?);
            self.records
                .try_reserve_exact(capacity)
                .map_err(|_| Error::Invalid("occurrence allocation failed".into()))?;
        }
        if self.disk.is_none() && self.records.len() == self.records.capacity() {
            let mut disk = self.execution.scratch()?;
            {
                let mut buffer = io::BufWriter::new(&mut disk);
                for [g, next] in &self.records {
                    buffer.write_all(&g.to_le_bytes())?;
                    buffer.write_all(&next.to_le_bytes())?;
                }
                buffer.flush()?;
            }
            self.disk = Some(disk);
            self.records = Vec::new();
            self._records = None;
        }
        let at = self.count;
        if let Some(file) = &mut self.disk {
            if *tail != END {
                // Patch a link inside bytes already charged to the scratch quota.
                file.seek(SeekFrom::Start(*tail * 16 + 8))?;
                file.write_all(&at.to_le_bytes())?;
            }
            file.seek(SeekFrom::End(0))?;
            file.write_all(&(group as u64).to_le_bytes())?;
            file.write_all(&END.to_le_bytes())?;
        } else {
            if *tail != END {
                self.records[*tail as usize][1] = at;
            }
            self.records.push([group as u64, END]);
        }
        if *head == END {
            *head = at;
        }
        *tail = at;
        self.count += 1;
        Ok(())
    }
    /// Visit one stored group at a time. The flag starts a new term.
    pub fn visit(mut self, mut emit: impl FnMut(usize, usize, bool) -> Result<()>) -> Result<()> {
        if let Some(file) = &mut self.disk {
            file.flush()?;
        }
        for (term, (first, _)) in self.heads.into_iter().enumerate() {
            let mut at = first;
            while at != END {
                if at >= self.count {
                    return Err(Error::Invalid("invalid occurrence offset".into()));
                }
                let [group, next] = if let Some(file) = &mut self.disk {
                    file.seek(SeekFrom::Start(at * 16))?;
                    let mut bytes = [0; 16];
                    file.read_exact(&mut bytes)?;
                    [
                        u64::from_le_bytes(bytes[..8].try_into().unwrap()),
                        u64::from_le_bytes(bytes[8..].try_into().unwrap()),
                    ]
                } else {
                    self.records[at as usize]
                };
                if next <= at {
                    return Err(Error::Invalid("non-monotone occurrence chain".into()));
                }
                emit(term, group as usize, at == first)?;
                at = next;
            }
        }
        Ok(())
    }
}

#[test]
fn disk_chains_preserve_input_order_and_cleanup() {
    let execution = Execution::new(&ExecutionOptions {
        memory_limit_bytes: 32768,
        ..Default::default()
    })
    .unwrap();
    let mut index = OccurrenceIndex::new(&execution, 3).unwrap();
    for group in 0..500 {
        index.push(group % 3, group).unwrap();
    }
    let mut result = Vec::new();
    index
        .visit(|term, group, first| {
            result.push((term, group, first));
            Ok(())
        })
        .unwrap();
    let mut expected: Vec<_> = (0..500).map(|i| (i % 3, i, i < 3)).collect();
    expected.sort();
    assert_eq!(result, expected);
    assert_eq!(execution.profile().scratch_files, 1);
    assert_eq!(execution.profile().scratch_live_bytes, 0);
}
