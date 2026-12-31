//! A complete signed, pre-selection SCG export. Validation and execution share one reader.
mod artifact;
mod evidence;
mod execute;
mod global;

use crate::{
    Database, Error, GeneId, Mapping, Result,
    execution::{Execution, ExecutionOptions, Reservation},
};
pub use execute::*;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
    time::Instant,
};

pub const SCHEMA: &str = "kira.scg.enrichment/1";
const FILES: [&str; 5] = [
    "all_tested_genes.tsv",
    "gene_universe.tsv",
    "ranked_genes.tsv",
    "excluded_genes.tsv",
    "contrast_metadata.json",
];

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}
fn require(ok: bool, message: &str) -> Result<()> {
    if ok { Ok(()) } else { Err(invalid(message)) }
}

#[derive(Deserialize, Serialize)]
pub struct Manifest {
    pub schema: String,
    pub producer_version: String,
    pub command: String,
    pub taxonomy_id: u32,
    pub gene_id_namespace: String,
    pub configuration: Value,
    pub input: Value,
    pub contrasts: Vec<Contrast>,
}
#[derive(Deserialize, Serialize)]
pub struct Contrast {
    pub id: String,
    pub artifacts: BTreeMap<String, Artifact>,
}
#[derive(Deserialize, Serialize)]
pub struct Artifact {
    pub path: String,
    pub sha256: String,
}
#[derive(Default, Serialize)]
pub struct MappingCounts {
    pub mapped: usize,
    pub unmapped: usize,
    pub ambiguous: usize,
    pub duplicate_mappings: usize,
    pub unannotated: usize,
}
#[derive(Serialize)]
pub struct Audit {
    pub metadata: Value,
    pub mapping: MappingCounts,
    pub tied_adjacent_ranks: usize,
}
#[derive(Serialize)]
pub struct Validation {
    pub manifest: Manifest,
    pub manifest_sha256: String,
    pub strict_universe: bool,
    pub contrasts: Vec<Audit>,
    #[serde(skip)]
    _metadata_budget: Reservation,
}

struct Candidate {
    id: GeneId,
    effect: Option<f64>,
    adjusted: Option<f64>,
}
struct Data {
    audit: Audit,
    ora: Vec<Candidate>,
    ranking: Vec<(GeneId, f64)>,
}

fn regular(path: &Path, directory: bool) -> Result<()> {
    let meta = path
        .symlink_metadata()
        .map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    if (directory && !meta.is_dir()) || (!directory && !meta.is_file()) {
        return Err(invalid(format!(
            "{}: expected {} without symlinks",
            path.display(),
            if directory {
                "bundle root or directory"
            } else {
                "regular file"
            }
        )));
    }
    Ok(())
}

struct Reader<'a, M> {
    root: &'a Path,
    db: &'a Database<M>,
    strict: bool,
    maximum_tested: usize,
}
impl<'a, M: AsRef<[GeneId]>> Reader<'a, M> {
    fn open(root: &'a Path, db: &'a Database<M>, strict: bool) -> Result<(Self, Manifest, String)> {
        regular(root, true)?;
        let (manifest, digest): (Manifest, _) = artifact::parse_and_hash(
            &root.join("manifest.json"),
            None,
            64 * 1024 * 1024,
            |source| {
                serde_json::from_reader(source)
                    .map_err(|error| invalid(format!("manifest.json: {error}")))
            },
        )?;
        let sha256 = digest.iter().map(|byte| format!("{byte:02x}")).collect();
        require(
            manifest.schema == SCHEMA,
            "unsupported manifest.json schema, expected kira.scg.enrichment/1",
        )?;
        require(
            manifest.taxonomy_id == db.species().taxonomy_id,
            "taxonomy_id does not match the database",
        )?;
        require(
            db.has_namespace(&manifest.gene_id_namespace),
            "unknown gene_id_namespace in database",
        )?;
        require(
            !manifest.producer_version.trim().is_empty()
                && matches!(manifest.command.as_str(), "markers" | "analyze")
                && manifest.input.is_object()
                && manifest.configuration.is_object()
                && !manifest.contrasts.is_empty(),
            "invalid manifest provenance or empty contrasts",
        )?;
        require(
            manifest.input["n_genes"].as_u64().is_some_and(|n| n > 0)
                && manifest.input["n_cells"].as_u64().is_some_and(|n| n > 0)
                && manifest.input["files"]["matrix"]["sha256"]
                    .as_str()
                    .is_some_and(|s| s.len() == 64 && s.bytes().all(|v| v.is_ascii_hexdigit()))
                && manifest.configuration["marker_tests"]["config"].is_object()
                && (manifest.command == "analyze")
                    == manifest.configuration["analysis_config"].is_object(),
            "invalid input identity, dimensions or producer configuration",
        )?;
        regular(&root.join("contrasts"), true)?;
        require(
            fs::read_dir(root.join("contrasts"))?.count() == manifest.contrasts.len(),
            "duplicate, missing or unlisted contrast directories",
        )?;
        for (i, c) in manifest.contrasts.iter().enumerate() {
            require(
                c.id == format!("c{:06}", i + 1),
                "duplicate or out-of-order contrast ID",
            )?;
        }
        let maximum_tested = usize::try_from(manifest.input["n_genes"].as_u64().unwrap())
            .map_err(|_| invalid("manifest gene count exceeds addressable storage"))?;
        Ok((
            Self {
                root,
                db,
                strict,
                maximum_tested,
            },
            manifest,
            sha256,
        ))
    }
    fn contrast(&self, c: &Contrast, ns: &str) -> Result<Data> {
        let dir = self.root.join("contrasts").join(&c.id);
        regular(&dir, true)?;
        require(
            c.artifacts.len() == FILES.len() && fs::read_dir(&dir)?.count() == FILES.len(),
            "expected exactly five contrast artifacts",
        )?;
        for name in FILES {
            let a = c
                .artifacts
                .get(name)
                .ok_or_else(|| invalid(format!("missing {name}")))?;
            if a.path != format!("contrasts/{}/{name}", c.id) {
                return Err(invalid(format!("unsafe artifact path for {name}")));
            }
        }
        self.read_evidence(&dir, c, ns)
    }
}

fn walk<M: AsRef<[GeneId]>>(
    root: &Path,
    db: &Database<M>,
    strict: bool,
    selectors: &[String],
    execution: &Execution,
    mut visit: impl FnMut(&Audit, Vec<Candidate>, Vec<(GeneId, f64)>) -> Result<()>,
) -> Result<Validation> {
    regular(root, true)?;
    let manifest_path = root.join("manifest.json");
    regular(&manifest_path, false)?;
    let manifest_bytes = usize::try_from(manifest_path.metadata()?.len())
        .map_err(|_| invalid("oversized manifest"))?;
    let mut metadata_budget = execution.reserve(
        "bundle manifest metadata",
        manifest_bytes.saturating_mul(16),
    )?;
    let (reader, manifest, manifest_sha256) = Reader::open(root, db, strict)?;
    let requested: BTreeSet<_> = selectors.iter().collect();
    require(
        requested.len() == selectors.len(),
        "duplicate --contrast selector",
    )?;
    for id in &requested {
        if !manifest.contrasts.iter().any(|c| &c.id == *id) {
            return Err(invalid(format!("unknown --contrast {id}")));
        }
    }
    let mut contrasts = vec![];
    let mut identities = BTreeSet::new();
    for c in &manifest.contrasts {
        let meta = root.join("contrasts").join(&c.id).join(FILES[4]);
        regular(&meta, false)?;
        let metadata_bytes =
            usize::try_from(meta.metadata()?.len()).map_err(|_| invalid("oversized metadata"))?;
        metadata_budget.grow(
            "bundle audited metadata",
            512_usize.saturating_add(metadata_bytes.saturating_mul(16)),
        )?;
        // Tables hold per-gene keys, maps, test-family entries and rank
        // arrays. Admit a conservative bound before any row is decoded.
        let bytes = reader
            .maximum_tested
            .saturating_mul(512)
            .saturating_add(64 * 1024);
        let _contrast_budget =
            execution.reserve("bundle contrast parsing and ranking input", bytes)?;
        let input_started = Instant::now();
        let Data {
            audit,
            ora,
            ranking,
        } = reader
            .contrast(c, &manifest.gene_id_namespace)
            .map_err(|e| invalid(format!("{}: {e}", c.id)))?;
        execution.record_bundle_input(FILES.len(), input_started.elapsed().as_secs_f64());
        let m = &audit.metadata;
        check_consistency(&manifest, m)
            .map_err(|e| invalid(format!("{}: contrast_metadata.json: {e}", c.id)))?;
        let identity = json!([m["group_by"], m["group"], m["reference"]]).to_string();
        require(identities.insert(identity), "duplicate contrast identity")?;
        if requested.is_empty() || requested.contains(&c.id) {
            visit(&audit, ora, ranking).map_err(|e| invalid(format!("{}: {e}", c.id)))?;
        }
        contrasts.push(audit);
    }
    Ok(Validation {
        manifest,
        manifest_sha256,
        strict_universe: strict,
        contrasts,
        _metadata_budget: metadata_budget,
    })
}

/// Validate every contrast without executing a statistical method.
pub fn validate<M: AsRef<[GeneId]>>(
    root: &Path,
    db: &Database<M>,
    strict: bool,
) -> Result<Validation> {
    let execution = Execution::new(&ExecutionOptions::default())?;
    validate_with_execution(root, db, strict, &execution)
}

/// Validate every contrast subject to the request budget.
pub fn validate_with_execution<M: AsRef<[GeneId]>>(
    root: &Path,
    db: &Database<M>,
    strict: bool,
    execution: &Execution,
) -> Result<Validation> {
    db.validate()?;
    let _database = execution.reserve("database resident index", db.resident_bytes())?;
    walk(root, db, strict, &[], execution, |_, _, _| Ok(()))
}

fn check_consistency(manifest: &Manifest, m: &Value) -> Result<()> {
    let cfg = &manifest.configuration;
    let tests = &cfg["marker_tests"];
    let stats = &tests["config"];
    let policy = &tests["policy"];
    let display = &m["display_selection"];
    let count = |key: &str| m["counts"][key].as_u64().unwrap_or(u64::MAX);
    let expected_kind = match (m["group"]["kind"].as_str(), m["reference"]["kind"].as_str()) {
        (Some("pool"), Some("pool" | "rest")) => "pooled",
        (Some("group"), Some("rest")) => "one_vs_rest",
        (Some("group"), Some("group")) => "pairwise",
        _ => return Err(invalid("inconsistent group kind")),
    };
    require(m["kind"] == expected_kind, "inconsistent contrast kind")?;
    require(
        count("attempted_tests") <= manifest.input["n_genes"].as_u64().unwrap()
            && m["n_group"]
                .as_u64()
                .unwrap()
                .checked_add(m["n_reference"].as_u64().unwrap())
                .is_some_and(|n| n <= manifest.input["n_cells"].as_u64().unwrap()),
        "contrast exceeds input dimensions",
    )?;
    require(
        ["method", "adjustment", "alternative"]
            .iter()
            .all(|&k| stats[k] == m[k])
            && policy["all_genes_family"] == (m["family_policy"] == "all_genes")
            && (manifest.command != "markers"
                || (cfg["group_by"] == m["group_by"] && cfg["feature_type"] == m["assay"])),
        "contrast contradicts producer configuration",
    )?;
    require(
        [
            "direction",
            "rank_by",
            "min_detected",
            "min_log2_fold_change",
            "top",
        ]
        .iter()
        .all(|&k| display.get(k).is_some() && display[k] == stats[k])
            && matches!(
                display["direction"].as_str(),
                Some("both" | "positive" | "negative")
            )
            && matches!(
                display["rank_by"].as_str(),
                Some("adjusted_p" | "p_value" | "statistic" | "log2_fold_change" | "auroc")
            )
            && display["min_detection_difference"] == policy["min_detection_difference"]
            && (display["top"].is_null()
                || display["top"]
                    .as_u64()
                    .is_some_and(|n| count("selected_for_display") <= n))
            && display["min_detected"]
                .as_f64()
                .is_some_and(|x| (0.0..=1.0).contains(&x))
            && display["min_detection_difference"]
                .as_f64()
                .is_some_and(|x| (0.0..=1.0).contains(&x))
            && display["min_log2_fold_change"]
                .as_f64()
                .is_some_and(|v| v >= 0.),
        "invalid display configuration",
    )
}
