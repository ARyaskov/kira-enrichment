//! A complete signed, pre-selection SCG export. Validation and execution share one reader.
mod evidence;
mod execute;
use crate::{Database, Error, GeneId, Mapping, Result, input};
pub use execute::*;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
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
    pub strict_universe: bool,
    pub contrasts: Vec<Audit>,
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

fn read_json<T: serde::de::DeserializeOwned>(path: &Path) -> Result<T> {
    regular(path, false)?;
    require(
        path.metadata()?.len() <= 64 * 1024 * 1024,
        "oversized JSON metadata",
    )?;
    serde_json::from_reader(input::reader(path)?)
        .map_err(|e| invalid(format!("{}: {e}", path.display())))
}

struct Reader<'a, M> {
    root: &'a Path,
    db: &'a Database<M>,
    annotated: Vec<bool>,
    strict: bool,
}
impl<'a, M: AsRef<[GeneId]>> Reader<'a, M> {
    fn open(root: &'a Path, db: &'a Database<M>, strict: bool) -> Result<(Self, Manifest)> {
        regular(root, true)?;
        let manifest: Manifest = read_json(&root.join("manifest.json"))?;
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
        let mut annotated = vec![false; db.gene_count()];
        for s in db.sets() {
            for &gene in s.members.as_ref() {
                annotated[gene as usize] = true;
            }
        }
        Ok((
            Self {
                root,
                db,
                annotated,
                strict,
            },
            manifest,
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
            let path = dir.join(name);
            regular(&path, false)?;
            if a.path != format!("contrasts/{}/{name}", c.id) {
                return Err(invalid(format!("unsafe artifact path for {name}")));
            }
            if input::digest(&path)? != a.sha256 {
                return Err(invalid(format!("{name}: SHA-256 checksum mismatch")));
            }
        }
        self.read_evidence(&dir, &c.id, ns)
    }
}

fn walk<M: AsRef<[GeneId]>>(
    root: &Path,
    db: &Database<M>,
    strict: bool,
    selectors: &[String],
    mut visit: impl FnMut(&Audit, Vec<Candidate>, Vec<(GeneId, f64)>) -> Result<()>,
) -> Result<Validation> {
    let (reader, manifest) = Reader::open(root, db, strict)?;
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
        let Data {
            audit,
            ora,
            ranking,
        } = reader
            .contrast(c, &manifest.gene_id_namespace)
            .map_err(|e| invalid(format!("{}: {e}", c.id)))?;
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
        strict_universe: strict,
        contrasts,
    })
}

/// Validate every contrast without executing a statistical method.
pub fn validate<M: AsRef<[GeneId]>>(
    root: &Path,
    db: &Database<M>,
    strict: bool,
) -> Result<Validation> {
    walk(root, db, strict, &[], |_, _, _| Ok(()))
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
