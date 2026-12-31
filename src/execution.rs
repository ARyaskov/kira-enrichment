//! Request-local limits, temporary storage and exact global correction.
//!
//! Reservations count cooperating allocations. Mapped pages, allocator
//! overhead, stacks and caller-owned rows are outside this accounting.

mod adjustment;
mod occurrence;
mod replay;

pub use adjustment::{AdjustedFamily, AdjustmentFamily};
pub use occurrence::OccurrenceIndex;
pub use replay::{OraRecord, Replay, Spool};

use crate::{Error, Result};
use serde::Serialize;
use std::{
    fs::{self, File, OpenOptions},
    io::{self, Read, Seek, SeekFrom, Write},
    path::PathBuf,
    sync::{
        Arc, Mutex, OnceLock,
        atomic::{AtomicU64, Ordering},
    },
};

const MIB: usize = 1024 * 1024;
const IO_BUFFER: usize = 8 * 1024;
static NEXT_DIRECTORY: AtomicU64 = AtomicU64::new(0);

/// Evidence policy applied after the selected family's final adjustment.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum EvidencePolicy {
    #[default]
    All,
    Significant,
    None,
}

#[derive(Clone, Debug)]
pub struct ExecutionOptions {
    pub memory_limit_bytes: usize,
    pub temp_dir: Option<PathBuf>,
    /// Bound on simultaneously retained scratch-file bytes. Zero disables spill.
    pub scratch_limit_bytes: u64,
    /// Optional per-family sort buffer cap, including forced-spill testing.
    pub adjustment_buffer_bytes: Option<usize>,
    pub evidence: EvidencePolicy,
    /// Threshold used for significant-only evidence after correction.
    pub significant_cutoff: f64,
}

impl Default for ExecutionOptions {
    fn default() -> Self {
        Self {
            memory_limit_bytes: 512 * MIB,
            temp_dir: None,
            scratch_limit_bytes: 4 * 1024 * 1024 * 1024,
            adjustment_buffer_bytes: None,
            evidence: EvidencePolicy::All,
            significant_cutoff: 0.05,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct ExecutionProfile {
    pub live_bytes: usize,
    pub peak_bytes: usize,
    pub scratch_live_bytes: u64,
    pub scratch_peak_bytes: u64,
    pub scratch_written_bytes: u64,
    pub scratch_read_bytes: u64,
    pub scratch_files: u64,
    pub spilled_families: u64,
    pub peak_workers: usize,
    pub ora_comparisons: usize,
    pub gsea_comparisons: usize,
    pub eligible_terms: usize,
    pub postings_scanned: usize,
    pub projection_postings_scanned: usize,
    pub bitmap_terms: usize,
    pub sorted_terms: usize,
    pub estimated_ora_peak_bytes: usize,
    pub estimated_gsea_worker_scratch_bytes: usize,
    pub counting_seconds: f64,
    pub fisher_seconds: f64,
    pub inference_seconds: f64,
    pub projection_seconds: f64,
    pub correction_seconds: f64,
    pub evidence_seconds: f64,
    pub global_correction_seconds: f64,
    pub bundle_input_seconds: f64,
    pub bundle_artifacts_verified: usize,
    pub projection_cache_hits: usize,
    pub projection_cache_misses: usize,
    pub projection_cache_evictions: usize,
    pub projection_cache_bytes: usize,
}

#[derive(Clone, Debug)]
pub struct Execution(Arc<State>);

#[derive(Debug)]
struct State {
    options: ExecutionOptions,
    counts: Mutex<ExecutionProfile>,
    directory: OnceLock<ScratchDirectory>,
    directory_lock: Mutex<()>,
    next_file: AtomicU64,
}

#[derive(Debug)]
struct ScratchDirectory(PathBuf);

impl Drop for ScratchDirectory {
    fn drop(&mut self) {
        // Individual files own this state and unlink themselves first.
        let _ = fs::remove_dir(&self.0);
    }
}

impl Execution {
    pub fn new(options: &ExecutionOptions) -> Result<Self> {
        if options.memory_limit_bytes == 0 || options.adjustment_buffer_bytes == Some(0) {
            return Err(Error::Invalid(
                "execution buffer limits must be positive".into(),
            ));
        }
        if !(0.0..=1.0).contains(&options.significant_cutoff) {
            return Err(Error::Invalid(
                "evidence significance cutoff must belong to [0, 1]".into(),
            ));
        }
        Ok(Self(Arc::new(State {
            options: options.clone(),
            counts: Mutex::new(ExecutionProfile::default()),
            directory: OnceLock::new(),
            directory_lock: Mutex::new(()),
            next_file: AtomicU64::new(0),
        })))
    }

    pub fn options(&self) -> &ExecutionOptions {
        &self.0.options
    }

    pub fn profile(&self) -> ExecutionProfile {
        *self.0.counts.lock().unwrap()
    }

    pub fn available_bytes(&self) -> usize {
        self.options().memory_limit_bytes - self.profile().live_bytes
    }

    pub fn reserve(&self, phase: &str, bytes: usize) -> Result<Reservation> {
        let mut counts = self.0.counts.lock().unwrap();
        let limit = self.options().memory_limit_bytes;
        let required = counts.live_bytes.saturating_add(bytes);
        if bytes > limit - counts.live_bytes {
            return Err(Error::Invalid(format!(
                "{phase} requires at least {required} managed bytes with a {limit}-byte limit. Increase --memory-limit or reduce concurrent work."
            )));
        }
        counts.live_bytes = required;
        counts.peak_bytes = counts.peak_bytes.max(required);
        Ok(Reservation {
            execution: self.clone(),
            bytes,
        })
    }

    pub fn record_ora(&self, profile: &crate::OraProfile) {
        let mut counts = self.0.counts.lock().unwrap();
        counts.ora_comparisons += 1;
        counts.peak_workers = counts.peak_workers.max(profile.workers);
        counts.eligible_terms += profile.eligible_terms;
        counts.postings_scanned += profile.postings_scanned;
        counts.bitmap_terms += profile.bitmap_terms;
        counts.sorted_terms += profile.sorted_terms;
        counts.estimated_ora_peak_bytes = counts
            .estimated_ora_peak_bytes
            .max(profile.estimated_peak_bytes);
        counts.counting_seconds += profile.counting_seconds;
        counts.fisher_seconds += profile.fisher_seconds;
        counts.correction_seconds += profile.correction_seconds;
        counts.evidence_seconds += profile.evidence_seconds;
    }

    pub fn record_ora_projection(&self, profile: &crate::OraProfile) {
        let mut counts = self.0.counts.lock().unwrap();
        counts.projection_postings_scanned += profile.projected_postings_scanned;
        counts.projection_seconds += profile.projection_seconds;
    }

    pub fn record_gsea(&self, profile: &crate::gsea::GseaProfile) {
        let mut counts = self.0.counts.lock().unwrap();
        counts.gsea_comparisons += 1;
        counts.peak_workers = counts.peak_workers.max(profile.workers);
        counts.eligible_terms += profile.eligible_terms;
        counts.projection_postings_scanned += profile.postings_scanned;
        counts.estimated_gsea_worker_scratch_bytes = counts
            .estimated_gsea_worker_scratch_bytes
            .max(profile.worker_scratch_bytes);
        counts.projection_seconds += profile.projection_seconds;
        counts.inference_seconds += profile.inference_seconds;
        counts.correction_seconds += profile.correction_seconds;
        counts.evidence_seconds += profile.evidence_seconds;
    }

    pub(crate) fn record_global_correction(&self, seconds: f64) {
        self.0.counts.lock().unwrap().global_correction_seconds += seconds;
    }

    pub(crate) fn record_bundle_input(&self, artifacts: usize, seconds: f64) {
        let mut counts = self.0.counts.lock().unwrap();
        counts.bundle_input_seconds += seconds;
        counts.bundle_artifacts_verified += artifacts;
    }

    pub fn record_projection_cache(
        &self,
        hits: usize,
        misses: usize,
        evictions: usize,
        bytes: usize,
    ) {
        let mut counts = self.0.counts.lock().unwrap();
        counts.projection_cache_hits = hits;
        counts.projection_cache_misses = misses;
        counts.projection_cache_evictions = evictions;
        counts.projection_cache_bytes = bytes;
    }

    fn directory(&self) -> Result<&ScratchDirectory> {
        if let Some(path) = self.0.directory.get() {
            return Ok(path);
        }
        let _lock = self.0.directory_lock.lock().unwrap();
        if let Some(path) = self.0.directory.get() {
            return Ok(path);
        }
        let parent = self
            .options()
            .temp_dir
            .clone()
            .unwrap_or_else(std::env::temp_dir);
        let mut builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        for _ in 0..64 {
            let ordinal = NEXT_DIRECTORY.fetch_add(1, Ordering::Relaxed);
            let path = parent.join(format!("kira-enrichment-{}-{ordinal}", std::process::id()));
            match builder.create(&path) {
                Ok(()) => return Ok(self.0.directory.get_or_init(|| ScratchDirectory(path))),
                Err(error) if error.kind() == io::ErrorKind::AlreadyExists => {}
                Err(error) => return Err(error.into()),
            }
        }
        Err(Error::Invalid(
            "could not create a unique scratch directory".into(),
        ))
    }

    fn scratch(&self) -> Result<ScratchFile> {
        if self.options().scratch_limit_bytes == 0 {
            return Err(Error::Invalid(
                "scratch spill required. Increase --scratch-limit or --memory-limit.".into(),
            ));
        }
        let directory = self.directory()?;
        let ordinal = self.0.next_file.fetch_add(1, Ordering::Relaxed);
        let path = directory.0.join(format!("{ordinal:020}.bin"));
        let file = OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .open(&path)?;
        let mut counts = self.0.counts.lock().unwrap();
        counts.scratch_files = counts.scratch_files.saturating_add(1);
        Ok(ScratchFile {
            execution: self.clone(),
            file: Some(file),
            size: 0,
            position: 0,
            path,
        })
    }
}

/// Releases its admission reservation when the allocation's lifetime ends.
pub struct Reservation {
    execution: Execution,
    bytes: usize,
}

impl Reservation {
    /// Increase this reservation before expanding its owned allocation.
    pub fn grow(&mut self, phase: &str, bytes: usize) -> Result<()> {
        let mut extra = self.execution.reserve(phase, bytes)?;
        self.bytes += extra.bytes;
        extra.bytes = 0;
        Ok(())
    }
}

impl Drop for Reservation {
    fn drop(&mut self) {
        self.execution.0.counts.lock().unwrap().live_bytes -= self.bytes;
    }
}

struct ScratchFile {
    execution: Execution,
    file: Option<File>,
    size: u64,
    position: u64,
    path: PathBuf,
}

impl ScratchFile {
    fn close(&mut self) {
        self.file = None;
    }

    fn reopen(&mut self) -> Result<()> {
        self.file = Some(File::open(&self.path)?);
        self.position = 0;
        Ok(())
    }

    fn rewind(&mut self) -> Result<()> {
        self.seek(SeekFrom::Start(0))?;
        Ok(())
    }
}

impl Drop for ScratchFile {
    fn drop(&mut self) {
        self.close();
        let _ = fs::remove_file(&self.path);
        self.execution.0.counts.lock().unwrap().scratch_live_bytes -= self.size;
    }
}

impl Read for ScratchFile {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let count = self.file.as_mut().unwrap().read(buffer)?;
        self.position += count as u64;
        let mut counts = self.execution.0.counts.lock().unwrap();
        counts.scratch_read_bytes = counts.scratch_read_bytes.saturating_add(count as u64);
        Ok(count)
    }
}

impl Seek for ScratchFile {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        self.position = self.file.as_mut().unwrap().seek(to)?;
        Ok(self.position)
    }
}

impl Write for ScratchFile {
    fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
        let limit = self.execution.options().scratch_limit_bytes;
        if buffer.is_empty() {
            return Ok(0);
        }
        let end = self
            .position
            .checked_add(buffer.len() as u64)
            .ok_or_else(|| io::Error::other("scratch offset overflow"))?;
        let pending = end.saturating_sub(self.size);
        {
            let mut counts = self.execution.0.counts.lock().unwrap();
            if pending > limit - counts.scratch_live_bytes {
                return Err(io::Error::other(format!(
                    "scratch write requires at least {} bytes with a {limit}-byte limit. Increase --scratch-limit.",
                    counts.scratch_live_bytes.saturating_add(pending),
                )));
            }
            counts.scratch_live_bytes += pending;
        }
        let result = self.file.as_mut().unwrap().write(buffer);
        let written = result.as_ref().copied().unwrap_or(0) as u64;
        let extension = if written == 0 {
            0
        } else {
            self.position += written;
            let extension = self.position.saturating_sub(self.size);
            self.size += extension;
            extension
        };
        let mut counts = self.execution.0.counts.lock().unwrap();
        counts.scratch_live_bytes -= pending - extension;
        counts.scratch_peak_bytes = counts.scratch_peak_bytes.max(counts.scratch_live_bytes);
        counts.scratch_written_bytes = counts.scratch_written_bytes.saturating_add(written);
        result
    }

    fn flush(&mut self) -> io::Result<()> {
        self.file.as_mut().unwrap().flush()
    }
}
