use super::*;
use kira_enrichment::execution::{ExecutionOptions, Reservation};
use std::time::Instant;

#[derive(Args)]
pub(super) struct Runtime {
    /// Auto attempts OS-verified mapping and falls back to owned storage.
    #[arg(long,global=true,default_value="auto",value_parser=["auto","owned","mapped"])]
    pub db_access: String,
    /// Managed resident memory in MiB. Process RSS also includes OS and allocator costs.
    #[arg(long, global = true, default_value_t = 512)]
    pub memory_limit: usize,
    /// Scratch disk quota in MiB. Zero disables spilling.
    #[arg(long, global = true, default_value_t = 4096)]
    scratch_limit: u64,
    /// Existing parent for private bounded scratch files.
    #[arg(long, global = true)]
    temp_dir: Option<PathBuf>,
    /// Optional per-family sort buffer in bytes, useful for testing external correction.
    #[arg(long, global = true)]
    adjustment_buffer_bytes: Option<usize>,
    /// Write diagnostics to a new file, separately from scientific output.
    #[arg(long, global = true)]
    profile_json: Option<PathBuf>,
    /// Materialize all, only significant, or no supporting genes and leading edges.
    #[arg(long,global=true,default_value="all",value_parser=["all","significant","none"])]
    pub evidence: String,
}

pub(super) struct AnalysisRun<'a> {
    pub config: &'a Runtime,
    pub db: MappedDatabase,
    pub exec: Execution,
    _snapshot: Reservation,
    started: Instant,
    opened: f64,
}
impl Runtime {
    pub fn execution(&self) -> Result<Execution> {
        self.execution_at(0.05)
    }
    pub fn execution_at(&self, significant_cutoff: f64) -> Result<Execution> {
        if let Some(path) = &self.profile_json
            && path.symlink_metadata().is_ok()
        {
            return Err(Error::Invalid("profile destination already exists".into()));
        }
        let options = ExecutionOptions {
            significant_cutoff,
            memory_limit_bytes: self
                .memory_limit
                .checked_mul(1 << 20)
                .ok_or_else(|| Error::Invalid("memory limit overflow".into()))?,
            scratch_limit_bytes: self
                .scratch_limit
                .checked_mul(1 << 20)
                .ok_or_else(|| Error::Invalid("scratch limit overflow".into()))?,
            temp_dir: self.temp_dir.clone(),
            adjustment_buffer_bytes: self.adjustment_buffer_bytes,
            evidence: match self.evidence.as_str() {
                "none" => EvidencePolicy::None,
                "significant" => EvidencePolicy::Significant,
                _ => EvidencePolicy::All,
            },
        };
        Execution::new(&options)
    }
    pub fn open(&self, path: &Path) -> Result<AnalysisRun<'_>> {
        let started = Instant::now();
        let exec = self.execution()?;
        if self.db_access == "owned" {
            let bytes = usize::try_from(fs::metadata(path)?.len()).unwrap_or(usize::MAX);
            drop(exec.reserve("owned database", bytes)?);
        }
        let db = Database::open_budgeted(path, &self.db_access, exec.available_bytes())?;
        db.validate()?;
        let snapshot = exec.reserve(
            "database and I/O buffers",
            db.resident_bytes().saturating_add(96 * 1024),
        )?;
        Ok(AnalysisRun {
            config: self,
            db,
            exec,
            _snapshot: snapshot,
            started,
            opened: started.elapsed().as_secs_f64(),
        })
    }
    pub fn profile(&self, data: Value) -> Result<()> {
        if let Some(path) = &self.profile_json {
            write_json(path, &data)?;
        }
        Ok(())
    }
    pub fn keep(&self, significant: bool) -> bool {
        self.evidence == "all" || (self.evidence == "significant" && significant)
    }
    pub fn edges(&self, global: bool, fdr: f64) -> gsea::EdgePolicy {
        match self.evidence.as_str() {
            "none" => gsea::EdgePolicy::None,
            "significant" if !global => gsea::EdgePolicy::Significant(fdr),
            _ => gsea::EdgePolicy::All,
        }
    }
    pub fn ora(&self, threads: usize, available: usize, global: bool, fdr: f64) -> OraExecution {
        OraExecution {
            threads,
            memory_limit_bytes: available,
            significant_cutoff: fdr,
            evidence: match self.evidence.as_str() {
                "none" => OraEvidence::None,
                "significant" if !global => OraEvidence::Significant,
                _ => OraEvidence::All,
            },
        }
    }
}

impl AnalysisRun<'_> {
    pub fn annotate(&self, info: &mut Value) {
        info["evidence_policy"] = json!(self.config.evidence);
        info["database_access"] = self.access();
        info["memory_limit_bytes"] = json!(self.exec.options().memory_limit_bytes);
    }
    fn access(&self) -> Value {
        json!({"requested":self.config.db_access,"actual":self.db.access_mode(),
            "fallback":self.db.access_fallback(),"verified":"all sections and incidence relations",
            "mapped_bytes":self.db.mapped_bytes(),"resident_bytes":self.db.resident_bytes(),
            "file_sha256":self.db.file_sha256()})
    }
    pub fn report(&self, details: Value) -> Result<()> {
        self.config.profile(json!({"schema":"kira.performance/1","storage":self.access(),
            "evidence":self.config.evidence,"memory_limit_bytes":self.exec.options().memory_limit_bytes,
            "scratch_limit_bytes":self.exec.options().scratch_limit_bytes,
            "execution":self.exec.profile(),"open_seconds":self.opened,
            "elapsed_seconds":self.started.elapsed().as_secs_f64(),"analysis":details}))
    }
    pub fn ranked_reservation(
        &self,
        opts: &gsea::GseaOptions,
        genes: usize,
    ) -> Result<Reservation> {
        let bytes = self
            .db
            .sets()
            .iter()
            .filter(|s| {
                opts.collections.is_empty()
                    || opts.collections.iter().any(|c| c == s.collection.as_str())
            })
            .fold(
                genes
                    .saturating_mul(96)
                    .saturating_add(self.db.gene_count().saturating_mul(8)),
                |total, s| {
                    total
                        .saturating_add(1024 + s.id.len() + s.collection.len())
                        .saturating_add(if self.config.evidence == "none" {
                            0
                        } else {
                            s.members.len().min(opts.max_size).saturating_mul(80)
                        })
                },
            );
        self.exec
            .reserve("ranking, results and leading edges", bytes)
    }
}

/// Only expose a complete output tree. The temporary directory is a sibling.
pub(super) struct Publication {
    path: PathBuf,
    destination: PathBuf,
}
impl Publication {
    pub fn new(destination: &Path) -> Result<Self> {
        let parent = destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        fs::create_dir_all(parent)?;
        if destination.symlink_metadata().is_ok() {
            return Err(Error::Invalid("output directory already exists".into()));
        }
        let name = destination
            .file_name()
            .ok_or_else(|| Error::Invalid("invalid output directory".into()))?;
        let path = parent.join(format!(
            ".{}.{}.tmp",
            name.to_string_lossy(),
            std::process::id()
        ));
        fs::create_dir(&path)?;
        Ok(Self {
            path,
            destination: destination.to_owned(),
        })
    }
    pub fn publish(mut self) -> Result<()> {
        if self.destination.symlink_metadata().is_ok() {
            return Err(Error::Invalid("output directory already exists".into()));
        }
        fs::rename(&self.path, &self.destination)?;
        self.path.clear();
        Ok(())
    }
}
impl std::ops::Deref for Publication {
    type Target = Path;
    fn deref(&self) -> &Path {
        &self.path
    }
}
impl Drop for Publication {
    fn drop(&mut self) {
        if !self.path.as_os_str().is_empty() {
            let _ = fs::remove_dir_all(&self.path);
        }
    }
}

pub(super) fn write_occurrences(
    path: &Path,
    db: &MappedDatabase,
    index: OccurrenceIndex,
    labels: impl Fn(usize) -> Value,
    bundle: bool,
) -> Result<()> {
    let mut writer = file_writer(path)?;
    writer.write_all(b"[")?;
    let mut started = false;
    index.visit(|key, group, first| {
        if first {
            if started {
                writer.write_all(b"]},")?;
            }
            started = true;
            let term = &db.sets()[key % db.sets().len()];
            writer.write_all(b"{\"collection\":")?;
            serde_json::to_writer(&mut writer, &term.collection)?;
            writer.write_all(b",\"id\":")?;
            serde_json::to_writer(&mut writer, &term.id)?;
            if bundle {
                writer.write_all(b",\"method\":")?;
                serde_json::to_writer(
                    &mut writer,
                    if key < db.sets().len() { "gsea" } else { "ora" },
                )?;
            }
            writer.write_all(b",\"groups\":[")?;
        } else {
            writer.write_all(b",")?;
        }
        serde_json::to_writer(&mut writer, &labels(group))?;
        Ok(())
    })?;
    if started {
        writer.write_all(b"]}")?;
    }
    writer.write_all(b"]\n")?;
    writer.flush()?;
    Ok(())
}
