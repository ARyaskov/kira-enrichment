//! Offline gene-set enrichment with explicit experimental universes.
//!
//! ```
//! use kira_enrichment::{DatabaseBuilder, GeneUniverse, OraOptions, Species, ora};
//!
//! # fn main() -> kira_enrichment::Result<()> {
//! let mut builder = DatabaseBuilder::new(Species {
//!     taxonomy_id: 9606,
//!     name: "Homo sapiens".into(),
//!     canonical_namespace: "synthetic".into(),
//! });
//! builder.add_set("example", "SET", "Synthetic pathway", "", ["a", "b"]);
//! builder.add_gene("c");
//! let db = builder.build()?;
//! let a = db.resolve_required("synthetic", "a")?;
//! let universe = GeneUniverse::new(&db, (0..3).collect())?;
//! let result = ora(&universe, &[a], &OraOptions::default())?;
//! assert_eq!(result[0].genes, [a]);
//! assert_eq!(result[0].effective_size, 2);
//! # Ok(())
//! # }
//! ```

pub mod bundle;
mod database;
pub mod execution;
pub mod gsea;
pub mod hardware;
pub mod input;
pub mod interpretation;
pub mod knowledge;
mod ora;
pub mod stats;

pub use database::{
    Database, DatabaseBuilder, DatabaseMetadata, GeneSet, MappedDatabase, Mapping, Memberships,
    Resource, SnapshotQuery, SnapshotText, Species,
};
pub use ora::{
    GeneUniverse, OraBatchProfile, OraCounting, OraEvidence, OraExecution, OraOptions, OraProfile,
    OraProjection, OraProjectionCache, OraProjectionCacheProfile, OraResult, OraWorkspace, ora,
    ora_batch, ora_batch_profiled, ora_profiled,
};

/// A database-local gene key. Persist or exchange the canonical identifier instead.
pub type GeneId = u32;

pub type Result<T> = std::result::Result<T, Error>;

#[derive(Debug)]
pub enum Error {
    Invalid(String),
    UnsupportedHardware(&'static str),
    Io(std::io::Error),
    Json(serde_json::Error),
}

impl std::fmt::Display for Error {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Invalid(message) => out.write_str(message),
            Self::UnsupportedHardware(message) => out.write_str(message),
            Self::Io(error) => error.fmt(out),
            Self::Json(error) => error.fmt(out),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            Self::Json(error) => Some(error),
            _ => None,
        }
    }
}

impl From<std::io::Error> for Error {
    fn from(error: std::io::Error) -> Self {
        Self::Io(error)
    }
}

impl From<serde_json::Error> for Error {
    fn from(error: serde_json::Error) -> Self {
        Self::Json(error)
    }
}
