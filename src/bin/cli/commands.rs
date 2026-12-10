use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, OpenOptions},
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
};

use clap::{Args, Parser, Subcommand, ValueEnum};
use kira_enrichment::{
    Database, DatabaseBuilder, Error, GeneId, GeneUniverse, MappedDatabase, Mapping, Memberships,
    OraOptions, OraResult, Resource, Result, Species, gsea, hardware, interpretation, knowledge,
    ora, ora_batch,
    stats::{self, Adjustment, Alternative},
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::input;

#[derive(Parser)]
#[command(
    version,
    about = "Offline functional enrichment for gene lists and complete rankings"
)]
pub struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    Db {
        #[command(subcommand)]
        command: DbCommand,
    },
    #[command(visible_alias = "resolve")]
    MapIds {
        #[command(flatten)]
        query: Query,
        #[arg(long)]
        genes: PathBuf,
    },
    Universe {
        #[command(flatten)]
        query: Query,
        #[arg(long)]
        universe: PathBuf,
    },
    #[command(visible_aliases = ["terms", "genesets"])]
    Lookup {
        #[arg(long)]
        db: PathBuf,
        #[arg(long)]
        collection: Option<String>,
        #[arg(long)]
        term: Option<String>,
    },
    Members {
        #[arg(long)]
        db: PathBuf,
        #[arg(long)]
        collection: String,
        #[arg(long)]
        term: String,
    },
    Ancestors {
        #[arg(long)]
        db: PathBuf,
        term: String,
    },
    Descendants {
        #[arg(long)]
        db: PathBuf,
        term: String,
    },
    Overlap {
        #[arg(long)]
        db: PathBuf,
        #[arg(long)]
        collection: String,
        left: String,
        right: String,
    },
    SemanticSimilarity {
        #[arg(long)]
        db: PathBuf,
        left: String,
        right: String,
    },
    #[command(visible_alias = "collapse")]
    Simplify {
        #[command(flatten)]
        evidence: EvidenceArgs,
        #[arg(long, value_enum, default_value = "jaccard")]
        similarity: SimilarityMethod,
    },
    Interpret(EvidenceArgs),
    Network(EvidenceArgs),
    Report(EvidenceArgs),
    Plot {
        #[command(flatten)]
        evidence: EvidenceArgs,
        #[arg(long, default_value = "dotplot", value_parser = ["dotplot"])]
        r#type: String,
    },
    LeadingEdge {
        #[arg(long)]
        input: PathBuf,
    },
    #[command(visible_alias = "enrich")]
    Ora {
        #[command(flatten)]
        analysis: Analysis,
        #[command(flatten)]
        options: OraArgs,
        #[arg(long)]
        genes: PathBuf,
    },
    #[command(visible_alias = "prerank")]
    Gsea(GseaArgs),
    GseaSimple(GseaArgs),
    GseaMultilevel(GseaArgs),
    Explain {
        #[arg(value_enum)]
        method: ExplainedMethod,
    },
    Adjust {
        #[arg(long, default_value = "bh")]
        method: Adjustment,
        #[arg(required = true)]
        p: Vec<f64>,
    },
    Run {
        #[command(flatten)]
        analysis: Analysis,
        #[command(flatten)]
        options: OraArgs,
        #[arg(long)]
        markers: PathBuf,
        #[arg(long)]
        marker_summary: Option<PathBuf>,
        #[arg(long, default_value = "ora", value_parser = ["ora"])]
        method: String,
        #[arg(long, default_value = "contrast", value_parser = ["contrast"])]
        group_by: String,
        #[arg(long, value_enum, default_value = "both")]
        direction: MarkerDirection,
    },
    #[command(visible_alias = "batch")]
    Compare(Box<CompareArgs>),
}

#[derive(Args)]
struct CompareArgs {
    #[command(flatten)]
    query: Query,
    #[command(flatten)]
    options: OraArgs,
    #[arg(long)]
    manifest: PathBuf,
    #[arg(long)]
    out: Option<PathBuf>,
    #[arg(long, value_enum, default_value = "per-group")]
    scope: CompareScope,
    #[arg(long, value_enum, default_value = "ora")]
    method: CompareMethod,
    /// GSEA seed. Applies to ranked comparisons.
    #[arg(long)]
    seed: Option<u64>,
    /// GSEA draws per effective size. Applies to ranked comparisons.
    #[arg(long)]
    permutations: Option<usize>,
    /// GSEA hit weighting exponent. Applies to ranked comparisons.
    #[arg(long)]
    weight: Option<f64>,
}

#[derive(Clone, Copy, ValueEnum)]
enum CompareMethod {
    Ora,
    GseaSimple,
    GseaMultilevel,
}

#[derive(Subcommand)]
enum DbCommand {
    Build(Box<BuildArgs>),
    Inspect { path: PathBuf },
    Validate { path: PathBuf },
    List { path: PathBuf },
    Export { path: PathBuf },
    Compare { left: PathBuf, right: PathBuf },
}

#[derive(Args)]
struct BuildArgs {
    #[arg(long)]
    species: String,
    #[arg(long)]
    taxonomy_id: u32,
    #[arg(long, default_value = "canonical")]
    id_type: String,
    #[arg(long)]
    source_id_type: Option<String>,
    #[arg(long)]
    gene_map: Option<PathBuf>,
    #[arg(long)]
    genes: Option<PathBuf>,
    #[arg(long)]
    gmt: Vec<PathBuf>,
    #[arg(long)]
    gmx: Vec<PathBuf>,
    #[arg(long)]
    term2gene: Option<PathBuf>,
    #[arg(long, requires = "term2gene")]
    term2name: Option<PathBuf>,
    #[arg(long, default_value = "custom")]
    collection: String,
    #[arg(long, requires = "go_gaf")]
    go_obo: Option<PathBuf>,
    #[arg(long, requires = "go_obo")]
    go_gaf: Option<PathBuf>,
    #[arg(long, value_enum, default_value = "qualified-accession")]
    gaf_id: GafId,
    #[arg(long, value_delimiter = ',')]
    go_evidence: Vec<String>,
    #[arg(long, value_delimiter = ',')]
    go_exclude_evidence: Vec<String>,
    #[arg(long, value_enum, default_value = "is-a-and-part-of")]
    go_propagation: GoPropagation,
    #[arg(long)]
    go_replace_obsolete: bool,
    #[arg(long)]
    reactome: Option<PathBuf>,
    #[arg(long, requires = "reactome")]
    reactome_species: Option<String>,
    #[arg(long, requires_all = ["kegg_organism", "resource_license"])]
    kegg: Option<PathBuf>,
    #[arg(long, requires = "kegg")]
    kegg_names: Option<PathBuf>,
    #[arg(long)]
    kegg_organism: Option<String>,
    #[arg(long)]
    resource_release: String,
    #[arg(long)]
    resource_license: Option<String>,
    #[arg(long)]
    output: PathBuf,
}

#[derive(Clone, Copy, ValueEnum)]
enum GafId {
    Accession,
    QualifiedAccession,
    Symbol,
}

#[derive(Clone, Copy, ValueEnum)]
enum GoPropagation {
    None,
    IsA,
    IsAAndPartOf,
}

#[derive(Args)]
struct Query {
    #[arg(long)]
    db: PathBuf,
    #[arg(long)]
    id_type: Option<String>,
}

#[derive(Args)]
struct Analysis {
    #[command(flatten)]
    query: Query,
    #[arg(long)]
    universe: PathBuf,
    #[arg(long)]
    out: Option<PathBuf>,
}

#[derive(Args)]
struct EvidenceArgs {
    #[arg(long)]
    db: PathBuf,
    /// JSON from an ORA run, either results.json or its stdout envelope.
    #[arg(long)]
    input: PathBuf,
    #[arg(long, default_value_t = 0.05)]
    fdr: f64,
    #[arg(long, default_value_t = 0.7)]
    threshold: f64,
    #[arg(long)]
    out: Option<PathBuf>,
}

#[derive(Clone, Copy, ValueEnum)]
enum SimilarityMethod {
    Jaccard,
    Wang,
}

#[derive(Clone, Copy)]
enum EvidenceArtifact {
    Themes(interpretation::Similarity),
    Text,
    Graph,
    Html,
    Svg,
}

#[derive(Args)]
struct OraArgs {
    #[arg(long, default_value_t = 1)]
    min_size: usize,
    #[arg(long, default_value_t = 500)]
    max_size: usize,
    #[arg(long, value_delimiter = ',')]
    collections: Vec<String>,
    #[arg(long, default_value = "bh")]
    adjust: Adjustment,
    #[arg(long, value_enum, default_value = "joint")]
    adjust_scope: OraScope,
    #[arg(long, value_enum, default_value = "greater")]
    alternative: Tail,
    #[arg(long, default_value_t = 0.05)]
    fdr: f64,
    #[arg(long, default_value_t = 0.7)]
    similarity_threshold: f64,
    #[arg(long, default_value_t = 1)]
    threads: usize,
}

#[derive(Clone, Copy, ValueEnum)]
enum OraScope {
    Joint,
    PerCollection,
}

#[derive(Clone, Copy, ValueEnum)]
enum CompareScope {
    PerGroup,
    Global,
}

#[derive(Clone, Copy, ValueEnum)]
enum Tail {
    Greater,
    Less,
    TwoSided,
}

#[derive(Clone, Copy, ValueEnum)]
enum MarkerDirection {
    Both,
    Up,
    Down,
}

#[derive(Clone, Copy, ValueEnum)]
enum ExplainedMethod {
    Ora,
    GseaSimple,
    GseaMultilevel,
    Database,
}

#[derive(Clone, Copy, ValueEnum)]
enum GseaMethod {
    Simple,
    Multilevel,
}

#[derive(Clone, Copy, ValueEnum)]
enum ScoreType {
    Standard,
    Positive,
    Negative,
}

#[derive(Args)]
struct GseaArgs {
    #[command(flatten)]
    analysis: Analysis,
    #[arg(long)]
    ranking: PathBuf,
    #[arg(long, value_enum)]
    method: Option<GseaMethod>,
    #[arg(long, value_enum, default_value = "standard")]
    score: ScoreType,
    #[arg(long, default_value_t = 15)]
    min_size: usize,
    #[arg(long, default_value_t = 500)]
    max_size: usize,
    #[arg(long, value_delimiter = ',')]
    collections: Vec<String>,
    #[arg(long, default_value = "bh")]
    adjust: Adjustment,
    #[arg(long, default_value_t = 1.0)]
    weight: f64,
    #[arg(long, default_value_t = 1000)]
    permutations: usize,
    #[arg(long, default_value_t = 1)]
    threads: usize,
    /// Estimated private null workspace in MiB, excluding the database and results.
    #[arg(long, default_value_t = 512)]
    memory_limit: usize,
    #[arg(long)]
    multilevel_particles: Option<usize>,
    #[arg(long)]
    multilevel_replicates: Option<usize>,
    #[arg(long)]
    multilevel_max_evaluations: Option<usize>,

    #[arg(long, default_value_t = 42)]
    seed: u64,
    #[arg(long, default_value_t = 0.05)]
    fdr: f64,
}

impl OraArgs {
    fn options(&self) -> OraOptions {
        OraOptions {
            min_size: self.min_size,
            max_size: self.max_size,
            collections: self.collections.clone(),
            adjustment: self.adjust,
            alternative: match self.alternative {
                Tail::Greater => Alternative::Greater,
                Tail::Less => Alternative::Less,
                Tail::TwoSided => Alternative::TwoSided,
            },
            per_collection: matches!(self.adjust_scope, OraScope::PerCollection),
        }
    }

    fn check(&self) -> Result<()> {
        if !(1..=64).contains(&self.threads) {
            return Err(Error::Invalid(
                "ORA requires between 1 and 64 threads".into(),
            ));
        }
        check_cutoff(self.fdr)?;
        check_cutoff(self.similarity_threshold)
    }
}

fn check_cutoff(value: f64) -> Result<()> {
    if !(0.0..=1.0).contains(&value) {
        return Err(Error::Invalid(
            "probability and similarity cutoffs must lie in [0, 1]".into(),
        ));
    }
    Ok(())
}

fn write_provenance(out: &Path, stage: &str, info: &Value) -> Result<()> {
    write_json(&out.join("provenance.json"), info)?;
    write_json(
        &out.join("pipeline_step.json"),
        &json!({
            "stage": stage,
            "tool_version": env!("CARGO_PKG_VERSION"),
            "input": info["inputs"],
            "config": info["analysis"],
            "threads_requested": info["threads"],
            "testing_family": info["analysis"]["testing_family"],
        }),
    )
}

fn namespace<'a>(query: &'a Query, db: &'a MappedDatabase) -> &'a str {
    query
        .id_type
        .as_deref()
        .unwrap_or(&db.species().canonical_namespace)
}

fn genes(db: &MappedDatabase, namespace: &str, path: &Path) -> Result<Vec<GeneId>> {
    input::gene_list(path)?
        .iter()
        .map(|id| db.resolve_required(namespace, id))
        .collect()
}

fn print_json(value: &impl Serialize) -> Result<()> {
    let mut out = BufWriter::new(io::stdout().lock());
    serde_json::to_writer_pretty(&mut out, value)?;
    out.write_all(b"\n")?;
    out.flush()?;
    Ok(())
}

fn file_writer(path: &Path) -> Result<BufWriter<fs::File>> {
    Ok(BufWriter::new(
        OpenOptions::new().write(true).create_new(true).open(path)?,
    ))
}

fn write_json(path: &Path, value: &impl Serialize) -> Result<()> {
    let mut out = file_writer(path)?;
    serde_json::to_writer_pretty(&mut out, value)?;
    out.write_all(b"\n")?;
    out.flush()?;
    Ok(())
}

fn write_text(path: &Path, content: &str) -> Result<()> {
    let mut out = file_writer(path)?;
    out.write_all(content.as_bytes())?;
    out.flush()?;
    Ok(())
}

fn checked_output(path: &Path) -> Result<()> {
    if !path.exists() {
        if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
            fs::create_dir_all(parent)?;
        }
        fs::create_dir(path)?;
    } else if !path.is_dir() || path.read_dir()?.next().is_some() {
        return Err(Error::Invalid(format!(
            "output directory must be empty: {}",
            path.display()
        )));
    }
    Ok(())
}

fn names<'a>(db: &'a MappedDatabase, genes: &[GeneId]) -> Vec<&'a str> {
    genes.iter().filter_map(|&id| db.gene(id)).collect()
}

fn provenance(query: &Query, db: &MappedDatabase, paths: &[(&str, &Path)]) -> Result<Value> {
    let mut inputs = BTreeMap::new();
    for &(key, path) in paths
        .iter()
        .chain(std::iter::once(&("database", query.db.as_path())))
    {
        let sha256 = if path == Path::new("-") {
            None
        } else {
            Some(input::digest(path)?)
        };
        inputs.insert(key, json!({"path": path, "sha256": sha256}));
    }
    Ok(json!({
        "tool_version": env!("CARGO_PKG_VERSION"),
        "species": db.species(),
        "resources": db.resources(),
        "database_memberships": if db.has_mapped_memberships() { "mapped" } else { "owned" },
        "identifier_namespace": namespace(query, db),
        "mapping_policy": "exact; reject unidentified or ambiguous",
        "universe_policy": "explicit; retain mapped unannotated genes",
        "backend": format!("{:?}", hardware::detect()?),
        "threads": 1,
        "inputs": inputs,
    }))
}

fn build(args: BuildArgs) -> Result<()> {
    for path in [&args.genes, &args.gene_map].into_iter().flatten() {
        if path == Path::new("-") {
            return Err(Error::Invalid(
                "database dictionary inputs must be files for checksum recording".into(),
            ));
        }
    }
    let species = Species {
        name: args.species.clone(),
        taxonomy_id: args.taxonomy_id,
        canonical_namespace: args.id_type.clone(),
    };
    let mut builder = DatabaseBuilder::new(species);
    if let Some(path) = &args.genes {
        for gene in input::gene_list(path)? {
            builder.add_gene(gene);
        }
    }
    if let Some(path) = &args.gene_map {
        let mut table = input::table(path)?;
        let mut rows = table.records();
        let header = rows
            .next()
            .transpose()
            .map_err(|e| input::csv_error(path, e))?
            .ok_or_else(|| Error::Invalid("gene mapping file is empty".into()))?;
        let ns = input::column(&header, "namespace")?;
        let id = input::column(&header, "identifier")?;
        let canonical = input::column(&header, "canonical")?;
        let taxon = input::column(&header, "taxonomy_id")?;
        for (i, row) in rows.enumerate() {
            let row = row.map_err(|e| input::csv_error(path, e))?;
            if row[taxon].parse::<u32>().ok() != Some(args.taxonomy_id) {
                return Err(Error::Invalid(format!(
                    "gene mapping row {} has an incompatible taxon",
                    i + 2
                )));
            }
            if row[ns] == args.id_type && row[canonical] == row[id] {
                builder.add_gene(&row[canonical]);
            } else {
                builder.add_alias(&row[ns], &row[id], &row[canonical]);
            }
        }
    }
    let map = if let Some(source) = &args.source_id_type
        && source != &args.id_type
    {
        if args.gene_map.is_none() {
            return Err(Error::Invalid(
                "--source-id-type requires --gene-map for cross-namespace import".into(),
            ));
        }
        // A lightweight snapshot of the dictionary provides the same exact mapping contract as analysis.
        Some(builder.clone().build()?)
    } else {
        None
    };
    let mut count = 0;
    let mut add_sets =
        |sets: Vec<knowledge::RawGeneSet>, builder: &mut DatabaseBuilder| -> Result<()> {
            for set in sets {
                let members = if let (Some(map), Some(ns)) = (&map, &args.source_id_type) {
                    set.members
                        .iter()
                        .map(|id| {
                            let key = map.resolve_required(ns, id)?;
                            Ok(map.gene(key).unwrap().to_owned())
                        })
                        .collect::<Result<Vec<_>>>()?
                } else {
                    set.members
                };
                builder.add_set(
                    &set.collection,
                    &set.id,
                    &set.name,
                    &set.description,
                    members,
                );
                count += 1;
            }
            Ok(())
        };
    let source = |path: &Path,
                  collection: &str,
                  license: &str,
                  builder: &mut DatabaseBuilder|
     -> Result<Box<dyn io::BufRead>> {
        if path == Path::new("-") {
            return Err(Error::Invalid(
                "database resource inputs must be files for checksum recording".into(),
            ));
        }
        builder.add_resource(Resource {
            collection: collection.to_owned(),
            release: args.resource_release.clone(),
            source: path.to_string_lossy().into_owned(),
            license: license.to_owned(),
            sha256: input::digest(path)?,
        });
        input::reader(path)
    };
    for path in [&args.genes, &args.gene_map].into_iter().flatten() {
        builder.add_resource(Resource {
            collection: "gene-dictionary".into(),
            release: args.resource_release.clone(),
            source: path.to_string_lossy().into_owned(),
            license: args
                .resource_license
                .clone()
                .unwrap_or_else(|| "user-provided; terms unspecified".into()),
            sha256: input::digest(path)?,
        });
    }
    let local_license = args
        .resource_license
        .as_deref()
        .unwrap_or("user-provided; terms unspecified");
    for path in &args.gmt {
        let reader = source(path, &args.collection, local_license, &mut builder)?;
        add_sets(knowledge::read_gmt(reader, &args.collection)?, &mut builder)?;
    }
    for path in &args.gmx {
        let reader = source(path, &args.collection, local_license, &mut builder)?;
        add_sets(knowledge::read_gmx(reader, &args.collection)?, &mut builder)?;
    }
    if let Some(path) = &args.term2gene {
        let reader = source(path, &args.collection, local_license, &mut builder)?;
        let mut name_input = args
            .term2name
            .as_deref()
            .map(|p| source(p, &args.collection, local_license, &mut builder))
            .transpose()?;
        add_sets(
            knowledge::read_term2gene(
                reader,
                name_input.as_mut().map(|r| r as &mut dyn io::BufRead),
                &args.collection,
            )?,
            &mut builder,
        )?;
    }
    if let (Some(obo), Some(gaf)) = (&args.go_obo, &args.go_gaf) {
        let ontology =
            knowledge::Ontology::from_obo(source(obo, "go", "CC-BY-4.0", &mut builder)?)?;
        let mut options = knowledge::GafOptions::new(args.taxonomy_id);
        options.identifier = match args.gaf_id {
            GafId::Accession => knowledge::GafIdentifier::Accession,
            GafId::QualifiedAccession => knowledge::GafIdentifier::QualifiedAccession,
            GafId::Symbol => knowledge::GafIdentifier::Symbol,
        };
        options.propagation = match args.go_propagation {
            GoPropagation::None => knowledge::Propagation::None,
            GoPropagation::IsA => knowledge::Propagation::IsA,
            GoPropagation::IsAAndPartOf => knowledge::Propagation::IsAAndPartOf,
        };
        options.replace_obsolete = args.go_replace_obsolete;
        options.include_evidence = args.go_evidence.into_iter().collect();
        options.exclude_evidence = args.go_exclude_evidence.into_iter().collect();
        let annotation_input = source(
            gaf,
            "go",
            args.resource_license
                .as_deref()
                .unwrap_or("CC-BY-4.0 (GO knowledgebase terms; verify provider terms)"),
            &mut builder,
        )?;
        let imported = knowledge::read_gaf(annotation_input, &ontology, &options)?;
        eprintln!(
            "GO annotation import {}",
            serde_json::to_string(&imported.report)?
        );
        add_sets(imported.sets, &mut builder)?;
        builder.set_ontology(ontology);
    }
    if let Some(path) = &args.reactome {
        let reader = source(path, "reactome", "CC0-1.0", &mut builder)?;
        let binomial = args.reactome_species.as_deref().unwrap_or(&args.species);
        add_sets(knowledge::read_reactome(reader, binomial)?, &mut builder)?;
    }
    if let Some(path) = &args.kegg {
        let reader = source(path, "kegg", local_license, &mut builder)?;
        let mut name_input = args
            .kegg_names
            .as_deref()
            .map(|p| source(p, "kegg", local_license, &mut builder))
            .transpose()?;
        add_sets(
            knowledge::read_kegg(
                reader,
                name_input.as_mut().map(|r| r as &mut dyn io::BufRead),
                args.kegg_organism.as_deref().unwrap(),
            )?,
            &mut builder,
        )?;
    }
    if count == 0 {
        return Err(Error::Invalid(
            "database build requires at least one imported gene set".into(),
        ));
    }
    let database = builder.build()?;
    database.save(&args.output)?;
    print_json(&database.metadata())
}

fn run_db(command: DbCommand) -> Result<()> {
    match command {
        DbCommand::Build(args) => build(*args),
        DbCommand::Inspect { path } | DbCommand::List { path } => {
            print_json(&Database::inspect(path)?)
        }
        DbCommand::Validate { path } => print_json(&Database::open_prefer_mapped(path)?.metadata()),
        DbCommand::Export { path } => {
            let db = Database::open_prefer_mapped(path)?;
            let sets: Vec<_> = db
                .sets()
                .iter()
                .map(|s| {
                    json!({
                        "collection": s.collection, "id": s.id, "name": s.name,
                        "description": s.description, "genes": names(&db, &s.members),
                    })
                })
                .collect();
            print_json(&json!({"database": db.metadata(), "sets": sets}))
        }
        DbCommand::Compare { left, right } => {
            let a = Database::open_prefer_mapped(left)?;
            let b = Database::open_prefer_mapped(right)?;
            if a.species().taxonomy_id != b.species().taxonomy_id
                || a.species().canonical_namespace != b.species().canonical_namespace
            {
                return Err(Error::Invalid(
                    "database comparison requires the same taxon and canonical namespace".into(),
                ));
            }
            let keyed = |sets: &[kira_enrichment::GeneSet<Memberships>]| {
                sets.iter()
                    .map(|s| (s.collection.clone(), s.id.clone()))
                    .collect::<BTreeSet<_>>()
            };
            let left_keys = keyed(a.sets());
            let right_keys = keyed(b.sets());
            let changed: Vec<_> = left_keys
                .intersection(&right_keys)
                .filter(|(collection, term)| {
                    let left = find_set(&a, collection, term).unwrap();
                    let right = find_set(&b, collection, term).unwrap();
                    left.name != right.name
                        || left.description != right.description
                        || names(&a, &left.members) != names(&b, &right.members)
                })
                .collect();
            print_json(&json!({
                "left": a.metadata(), "right": b.metadata(),
                "removed": left_keys.difference(&right_keys).collect::<Vec<_>>(),
                "added": right_keys.difference(&left_keys).collect::<Vec<_>>(),
                "changed": changed,
            }))
        }
    }
}

fn find_set<'a>(
    db: &'a MappedDatabase,
    collection: &str,
    term: &str,
) -> Result<&'a kira_enrichment::GeneSet<Memberships>> {
    let pos = db
        .sets()
        .binary_search_by(|set| (set.collection.as_str(), set.id.as_str()).cmp(&(collection, term)))
        .map_err(|_| Error::Invalid(format!("unknown term {collection}/{term}")))?;
    Ok(&db.sets()[pos])
}

fn ora_row(db: &MappedDatabase, row: &OraResult<'_>) -> Value {
    let mut value = json!(row);
    value["genes"] = json!(names(db, &row.genes));
    value
}

fn significant(row: &OraResult<'_>, fdr: f64) -> bool {
    fdr > 0.0 && row.log_adjusted_p <= fdr.ln()
}

fn checked_ora(analysis: &Analysis, options: &OraArgs, path: &Path) -> Result<()> {
    options.check()?;
    input::require_one_stdin(&[&analysis.universe, path])?;
    let db = Database::open_prefer_mapped(&analysis.query.db)?;
    let ns = namespace(&analysis.query, &db);
    let universe = GeneUniverse::new(&db, genes(&db, ns, &analysis.universe)?)?;
    let result = ora(&universe, &genes(&db, ns, path)?, &options.options())?;
    let mut info = provenance(
        &analysis.query,
        &db,
        &[("universe", &analysis.universe), ("foreground", path)],
    )?;
    info["analysis"] = ora_metadata(options);
    let rows: Vec<_> = result.iter().map(|r| ora_row(&db, r)).collect();
    if let Some(out) = &analysis.out {
        let themes =
            interpretation::simplify(&db, &result, options.fdr, options.similarity_threshold)?;
        let network =
            interpretation::network(&db, &result, options.fdr, options.similarity_threshold)?;
        let report =
            interpretation::report_html(&db, &result, options.fdr, options.similarity_threshold)?;
        let evidence = interpretation::interpret(&db, &result, options.fdr)?;
        checked_output(out)?;
        write_json(&out.join("results.json"), &rows)?;
        let groups = [GroupResult::single(&result)];
        write_ora_table(&out.join("all_tested_terms.tsv"), &db, &groups, None)?;
        write_ora_table(
            &out.join("significant_terms.tsv"),
            &db,
            &groups,
            Some(options.fdr),
        )?;
        write_json(&out.join("functional_themes.json"), &themes)?;
        write_text(&out.join("interpretation.md"), &evidence)?;
        write_text(&out.join("enrichment.graphml"), &network.to_graphml())?;
        write_text(&out.join("report.html"), &report)?;
        write_text(
            &out.join("dotplot.svg"),
            &interpretation::dotplot_svg(&db, &result, options.fdr)?,
        )?;
        write_universe(out, &db, &universe)?;
        write_provenance(out, "ora", &info)?;
        write_json(
            &out.join("summary.json"),
            &json!({
                "tested_terms": result.len(),
                "significant_terms": result.iter().filter(|row| significant(row, options.fdr)).count(),
                "universe_size": universe.genes().len(),
                "resource_count": db.resources().len(),
            }),
        )
    } else {
        print_json(&json!({"provenance": info, "results": rows}))
    }
}

#[derive(Deserialize)]
struct SavedResult {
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
    log_p: f64,
    adjusted_p: f64,
    log_adjusted_p: f64,
    family_size: usize,
    genes: Vec<String>,
}

fn result_rows(input: &Path) -> Result<Value> {
    let document: Value = serde_json::from_reader(crate::input::reader(input)?)?;
    if document.is_array() {
        Ok(document)
    } else if let Value::Object(mut object) = document {
        object
            .remove("results")
            .filter(Value::is_array)
            .ok_or_else(|| Error::Invalid("expected a single-group results array".into()))
    } else {
        Err(Error::Invalid(
            "expected a JSON results array or envelope".into(),
        ))
    }
}

fn evidence(args: EvidenceArgs, artifact: EvidenceArtifact) -> Result<()> {
    let db = Database::open_prefer_mapped(&args.db)?;
    let saved: Vec<SavedResult> = serde_json::from_value(result_rows(&args.input)?)?;
    let mut seen = BTreeSet::new();
    let rows = saved
        .iter()
        .map(|row| {
            let set = find_set(&db, &row.collection, &row.id)?;
            let mut genes = row
                .genes
                .iter()
                .map(|gene| db.resolve_required(&db.species().canonical_namespace, gene))
                .collect::<Result<Vec<_>>>()?;
            genes.sort_unstable();
            if !seen.insert((&row.collection, &row.id))
                || row.foreground == 0
                || row.effective_size == 0
                || row.foreground > row.population
                || row.effective_size > row.population
                || row.original_size != set.members.len()
                || row.effective_size > row.original_size
                || row.overlap > row.foreground.min(row.effective_size)
                || row.overlap != genes.len()
                || genes.windows(2).any(|pair| pair[0] == pair[1])
                || genes
                    .iter()
                    .any(|id| set.members.binary_search(id).is_err())
            {
                return Err(Error::Invalid(format!(
                    "inconsistent saved ORA evidence for {}/{}",
                    row.collection, row.id
                )));
            }
            Ok(OraResult {
                collection: &set.collection,
                id: &set.id,
                name: &set.name,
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
                log_p: row.log_p,
                adjusted_p: row.adjusted_p,
                log_adjusted_p: row.log_adjusted_p,
                family_size: row.family_size,
                genes,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let output = match artifact {
        EvidenceArtifact::Themes(method) => {
            let themes =
                interpretation::simplify_with(&db, &rows, args.fdr, args.threshold, method)?;
            return if let Some(path) = args.out {
                write_json(&path, &themes)
            } else {
                print_json(&themes)
            };
        }
        EvidenceArtifact::Text => interpretation::interpret(&db, &rows, args.fdr)?,
        EvidenceArtifact::Graph => {
            interpretation::network(&db, &rows, args.fdr, args.threshold)?.to_graphml()
        }
        EvidenceArtifact::Html => {
            interpretation::report_html(&db, &rows, args.fdr, args.threshold)?
        }
        EvidenceArtifact::Svg => interpretation::dotplot_svg(&db, &rows, args.fdr)?,
    };
    if let Some(path) = args.out {
        write_text(&path, &output)
    } else {
        let mut out = io::stdout().lock();
        out.write_all(output.as_bytes())?;
        out.flush()?;
        Ok(())
    }
}

#[derive(Deserialize)]
struct SavedLeadingEdge {
    collection: String,
    id: String,
    leading_edge: Vec<SavedLeadingEdgeGene>,
}

#[derive(Deserialize, Serialize)]
struct SavedLeadingEdgeGene {
    gene_id: String,
    rank: usize,
    score: f64,
    contribution: f64,
}

fn leading_edge(path: &Path) -> Result<()> {
    let rows: Vec<SavedLeadingEdge> = serde_json::from_value(result_rows(path)?)?;
    let edges: Vec<_> = rows
        .iter()
        .map(|row| {
            json!({
                "collection": row.collection, "id": row.id, "leading_edge": row.leading_edge,
            })
        })
        .collect();
    print_json(&edges)
}

fn ora_metadata(options: &OraArgs) -> Value {
    let engine = options.options();
    json!({
        "method": "fixed-margin Fisher exact / hypergeometric",
        "min_size": engine.min_size,
        "max_size": engine.max_size,
        "collections": engine.collections,
        "alternative": format!("{:?}", engine.alternative),
        "adjustment": format!("{:?}", engine.adjustment),
        "adjustment_scope": if engine.per_collection { "per-collection" } else { "joint-per-group" },
        "fdr": options.fdr,
        "testing_family": "all terms meeting projected size limits, including zero overlap",
    })
}

fn write_universe(
    out: &Path,
    db: &MappedDatabase,
    universe: &GeneUniverse<'_, Memberships>,
) -> Result<()> {
    let identifiers = names(db, universe.genes()).join("\n");
    write_text(
        &out.join("effective_universe.tsv"),
        &format!("gene_id\n{identifiers}\n"),
    )
}

struct GroupResult<'a> {
    group: String,
    reference: String,
    direction: String,
    rows: Vec<OraResult<'a>>,
}

struct GroupView<'a, 'db> {
    group: &'a str,
    reference: &'a str,
    direction: &'a str,
    rows: &'a [OraResult<'db>],
}

impl<'db> GroupResult<'db> {
    fn single<'a>(rows: &'a [OraResult<'db>]) -> GroupView<'a, 'db> {
        GroupView {
            group: "",
            reference: "",
            direction: "",
            rows,
        }
    }

    fn view(&self) -> GroupView<'_, 'db> {
        GroupView {
            group: &self.group,
            reference: &self.reference,
            direction: &self.direction,
            rows: &self.rows,
        }
    }
}

fn write_ora_table(
    path: &Path,
    db: &MappedDatabase,
    groups: &[GroupView<'_, '_>],
    cutoff: Option<f64>,
) -> Result<()> {
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(file_writer(path)?);
    let error = |e| input::csv_error(path, e);
    writer
        .write_record([
            "group",
            "reference",
            "direction",
            "collection",
            "term_id",
            "term_name",
            "universe_size",
            "foreground_size",
            "original_set_size",
            "effective_set_size",
            "overlap_count",
            "expected_overlap",
            "gene_ratio",
            "background_ratio",
            "fold_enrichment",
            "rich_factor",
            "odds_ratio",
            "p_value",
            "log_p_value",
            "adjusted_p_value",
            "log_adjusted_p_value",
            "family_size",
            "overlap_genes_json",
        ])
        .map_err(error)?;
    for group in groups {
        for row in group.rows {
            if cutoff.is_some_and(|cutoff| !significant(row, cutoff)) {
                continue;
            }
            let odds = if row.odds_ratio_infinite {
                "inf".into()
            } else {
                row.odds_ratio.map_or_else(String::new, |v| v.to_string())
            };
            writer
                .write_record([
                    group.group.to_owned(),
                    group.reference.to_owned(),
                    group.direction.to_owned(),
                    row.collection.to_owned(),
                    row.id.to_owned(),
                    row.name.to_owned(),
                    row.population.to_string(),
                    row.foreground.to_string(),
                    row.original_size.to_string(),
                    row.effective_size.to_string(),
                    row.overlap.to_string(),
                    row.expected_overlap.to_string(),
                    row.gene_ratio.to_string(),
                    row.background_ratio.to_string(),
                    row.fold_enrichment.to_string(),
                    row.rich_factor.to_string(),
                    odds,
                    row.p_value.to_string(),
                    row.log_p.to_string(),
                    row.adjusted_p.to_string(),
                    row.log_adjusted_p.to_string(),
                    row.family_size.to_string(),
                    serde_json::to_string(&names(db, &row.genes))?,
                ])
                .map_err(error)?;
        }
    }
    writer.flush()?;
    Ok(())
}

fn group_output(
    out: Option<&Path>,
    db: &MappedDatabase,
    groups: &[GroupResult<'_>],
    info: &Value,
    fdr: f64,
    stage: &str,
) -> Result<()> {
    let results: Vec<_> = groups
        .iter()
        .map(|group| {
            json!({
                "group": group.group, "reference": group.reference, "direction": group.direction,
                "results": group.rows.iter().map(|row| ora_row(db, row)).collect::<Vec<_>>(),
            })
        })
        .collect();
    if let Some(out) = out {
        checked_output(out)?;
        let views: Vec<_> = groups.iter().map(GroupResult::view).collect();
        write_ora_table(&out.join("pathway_by_group.tsv"), db, &views, None)?;
        write_ora_table(&out.join("significant_terms.tsv"), db, &views, Some(fdr))?;
        write_json(&out.join("results.json"), &results)?;
        write_provenance(out, stage, info)?;
        let mut per_pathway = BTreeMap::<_, Vec<_>>::new();
        for (index, group) in groups.iter().enumerate() {
            for row in group.rows.iter().filter(|row| significant(row, fdr)) {
                per_pathway
                    .entry((row.collection, row.id))
                    .or_default()
                    .push(index);
            }
        }
        let occurrence: Vec<_> = per_pathway.into_iter().map(|((collection, id), indices)| json!({
            "collection": collection, "id": id,
            "groups": indices.iter().map(|&i| json!({
                "group": groups[i].group, "reference": groups[i].reference, "direction": groups[i].direction
            })).collect::<Vec<_>>(),
        })).collect();
        write_json(
            &out.join("significant_pathway_occurrence.json"),
            &occurrence,
        )?;
        write_json(&out.join("summary.json"), &json!({"groups": groups.len()}))
    } else {
        print_json(&json!({"provenance": info, "groups": results}))
    }
}

fn run_markers(
    analysis: Analysis,
    options: OraArgs,
    markers: PathBuf,
    marker_summary: Option<PathBuf>,
    direction: MarkerDirection,
) -> Result<()> {
    options.check()?;
    let marker_file = if markers.is_dir() {
        markers.join("markers.tsv")
    } else {
        markers.clone()
    };
    let discovered_summary = markers.join("summary.json");
    let marker_summary =
        marker_summary.or_else(|| discovered_summary.is_file().then_some(discovered_summary));
    input::require_one_stdin(&[&analysis.universe, &marker_file])?;
    let db = Database::open_prefer_mapped(&analysis.query.db)?;
    let ns = namespace(&analysis.query, &db);
    let universe = GeneUniverse::new(&db, genes(&db, ns, &analysis.universe)?)?;
    let mut table = input::table(&marker_file)?;
    let mut rows = table.records();
    let first = rows
        .next()
        .transpose()
        .map_err(|e| input::csv_error(&marker_file, e))?
        .ok_or_else(|| Error::Invalid("marker table is empty".into()))?;
    let id = input::column(&first, "gene_id")?;
    let group = input::column(&first, "group")?;
    let reference = input::column(&first, "reference")?;
    let effect = input::column(&first, "log2_fold_change")?;
    let mut selected = BTreeMap::<(String, String), Vec<GeneId>>::new();
    let mut raw_counts = BTreeMap::new();
    let mut omitted = 0;
    for (i, row) in rows.enumerate() {
        let row = row.map_err(|e| input::csv_error(&marker_file, e))?;
        if row[group].is_empty() || row[reference].is_empty() {
            return Err(Error::Invalid(format!(
                "marker row {} has no group or reference",
                i + 2
            )));
        }
        let key = (row[group].to_owned(), row[reference].to_owned());
        *raw_counts.entry(key.clone()).or_insert(0_u64) += 1;
        let matched = match direction {
            MarkerDirection::Both => true,
            MarkerDirection::Up | MarkerDirection::Down if row[effect].is_empty() => false,
            MarkerDirection::Up | MarkerDirection::Down => {
                let value = row[effect]
                    .parse::<f64>()
                    .ok()
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| {
                        Error::Invalid(format!("invalid fold change on marker row {}", i + 2))
                    })?;
                if matches!(direction, MarkerDirection::Up) {
                    value > 0.0
                } else {
                    value < 0.0
                }
            }
        };
        if matched {
            selected
                .entry(key)
                .or_default()
                .push(db.resolve_required(ns, &row[id])?);
        } else {
            omitted += 1;
        }
    }
    let mut paths: Vec<(&str, &Path)> =
        vec![("universe", &analysis.universe), ("markers", &marker_file)];
    if let Some(summary_path) = &marker_summary {
        let summary: Value = serde_json::from_reader(input::reader(summary_path)?)?;
        let contrasts = summary
            .get("contrasts")
            .and_then(Value::as_array)
            .ok_or_else(|| Error::Invalid("marker summary has no contrasts array".into()))?;
        let mut observed = BTreeMap::new();
        for entry in contrasts {
            let group = scg_label(&entry["group"])?;
            let reference = if entry.get("reference") == Some(&Value::Null) {
                "rest".to_owned()
            } else {
                scg_label(&entry["reference"])?
            };
            let count = entry["selected_markers"].as_u64().ok_or_else(|| {
                Error::Invalid("invalid selected_markers count in marker summary".into())
            })?;
            if observed.insert((group, reference), count).is_some() {
                return Err(Error::Invalid(
                    "duplicate contrast in marker summary".into(),
                ));
            }
        }
        observed.retain(|_, count| *count != 0);
        if observed != raw_counts {
            return Err(Error::Invalid(
                "marker table and summary contrast counts differ".into(),
            ));
        }
        paths.push(("marker_summary", summary_path));
    }
    let pipeline = markers.join("pipeline_step.json");
    if pipeline.is_file() {
        paths.push(("marker_pipeline_step", &pipeline));
    }
    let direction = match direction {
        MarkerDirection::Both => "both",
        MarkerDirection::Up => "up",
        MarkerDirection::Down => "down",
    };
    let jobs: Vec<_> = selected
        .values()
        .map(|foreground| (&universe, foreground.as_slice()))
        .collect();
    let batches = ora_batch(&jobs, &options.options(), options.threads)?;
    let results = selected
        .keys()
        .zip(batches)
        .map(|((group, reference), rows)| GroupResult {
            group: group.clone(),
            reference: reference.clone(),
            direction: direction.to_owned(),
            rows,
        })
        .collect::<Vec<_>>();
    if results.is_empty() {
        return Err(Error::Invalid(
            "no marker groups contain rows for the requested direction".into(),
        ));
    }
    let mut info = provenance(&analysis.query, &db, &paths)?;
    info["threads"] = json!(options.threads);
    info["analysis"] = ora_metadata(&options);
    info["excluded_marker_rows"] = json!(omitted);
    info["tested_contrasts_from_marker_input"] = json!(raw_counts.len());
    group_output(
        analysis.out.as_deref(),
        &db,
        &results,
        &info,
        options.fdr,
        "marker_enrichment",
    )?;
    if let Some(out) = &analysis.out {
        write_universe(out, &db, &universe)?;
    }
    Ok(())
}

fn scg_label(value: &Value) -> Result<String> {
    let labels = value
        .as_array()
        .filter(|labels| !labels.is_empty() && labels.iter().all(|label| label.as_str().is_some()))
        .ok_or_else(|| Error::Invalid("invalid group labels in kira-scg marker summary".into()))?;
    if let [label] = labels.as_slice() {
        Ok(label.as_str().unwrap().to_owned())
    } else {
        Ok(serde_json::to_string(labels)?)
    }
}

struct ManifestGroup {
    name: String,
    signal: PathBuf,
    universe: PathBuf,
}

fn read_manifest(manifest: &Path, signal_type: &str) -> Result<Vec<ManifestGroup>> {
    let mut table = input::table(manifest)?;
    let mut rows = table.records();
    let header = rows
        .next()
        .transpose()
        .map_err(|error| input::csv_error(manifest, error))?
        .ok_or_else(|| Error::Invalid("group manifest is empty".into()))?;
    let group = input::column(&header, "group")?;
    let signal = input::column(&header, signal_type)?;
    let background = input::column(&header, "universe")?;
    let directory = manifest.parent().unwrap_or(Path::new("."));
    let mut labels = BTreeSet::new();
    let mut groups = Vec::new();
    for row in rows {
        let row = row.map_err(|error| input::csv_error(manifest, error))?;
        let label = &row[group];
        if label.trim().is_empty()
            || !labels.insert(label.to_owned())
            || row[signal].is_empty()
            || row[background].is_empty()
            || &row[signal] == "-"
            || &row[background] == "-"
        {
            return Err(Error::Invalid(format!(
                "invalid or duplicate group manifest row for {label:?}"
            )));
        }
        groups.push(ManifestGroup {
            name: label.to_owned(),
            signal: directory.join(&row[signal]),
            universe: directory.join(&row[background]),
        });
    }
    if groups.is_empty() {
        return Err(Error::Invalid(
            "comparison manifest contains no groups".into(),
        ));
    }
    groups.sort_unstable_by(|a, b| a.name.cmp(&b.name));
    Ok(groups)
}

fn group_inputs(group: &ManifestGroup, signal_type: &str) -> Result<Value> {
    Ok(json!({
        signal_type: {"path": group.signal, "sha256": input::digest(&group.signal)?},
        "universe": {"path": group.universe, "sha256": input::digest(&group.universe)?},
    }))
}

fn compare(
    query: Query,
    options: OraArgs,
    manifest: PathBuf,
    out: Option<PathBuf>,
    scope: CompareScope,
) -> Result<()> {
    options.check()?;
    if matches!(scope, CompareScope::Global)
        && matches!(options.adjust_scope, OraScope::PerCollection)
    {
        return Err(Error::Invalid(
            "global comparison cannot use per-collection adjustment".into(),
        ));
    }
    let db = Database::open_prefer_mapped(&query.db)?;
    let ns = namespace(&query, &db);
    let groups = read_manifest(&manifest, "genes")?;
    let mut planned = Vec::new();
    let mut universes = BTreeMap::new();
    let mut sources = BTreeMap::new();
    let engine = options.options();
    for group in &groups {
        if !universes.contains_key(&group.universe) {
            let universe = GeneUniverse::new(&db, genes(&db, ns, &group.universe)?)?;
            universes.insert(group.universe.clone(), universe);
        }
        planned.push(genes(&db, ns, &group.signal)?);
        sources.insert(group.name.clone(), group_inputs(group, "genes")?);
    }
    let jobs: Vec<_> = groups
        .iter()
        .zip(&planned)
        .map(|(group, foreground)| (&universes[&group.universe], foreground.as_slice()))
        .collect();
    let batches = ora_batch(&jobs, &engine, options.threads)?;
    let mut results: Vec<_> = groups
        .into_iter()
        .zip(batches)
        .map(|(group, rows)| GroupResult {
            group: group.name,
            reference: String::new(),
            direction: String::new(),
            rows,
        })
        .collect();
    let mut info = provenance(&query, &db, &[("manifest", &manifest)])?;
    info["threads"] = json!(options.threads);
    info["analysis"] = ora_metadata(&options);
    info["group_inputs"] = json!(sources);
    if matches!(scope, CompareScope::Global) {
        let mut logs: Vec<_> = results
            .iter()
            .flat_map(|group| &group.rows)
            .map(|r| r.log_p)
            .collect();
        stats::adjust(&mut logs, options.adjust)?;
        let size = logs.len();
        for (row, log) in results
            .iter_mut()
            .flat_map(|group| &mut group.rows)
            .zip(logs)
        {
            row.adjusted_p = log.exp();
            row.log_adjusted_p = log;
            row.family_size = size;
        }
        for group in &mut results {
            group.rows.sort_by(|a, b| {
                a.log_adjusted_p
                    .total_cmp(&b.log_adjusted_p)
                    .then(a.log_p.total_cmp(&b.log_p))
                    .then((a.collection, a.id).cmp(&(b.collection, b.id)))
            });
        }
        info["analysis"]["adjustment_scope"] = json!("global");
    }
    group_output(
        out.as_deref(),
        &db,
        &results,
        &info,
        options.fdr,
        "comparative_enrichment",
    )
}

fn resolved_ranking(
    db: &MappedDatabase,
    namespace: &str,
    path: &Path,
) -> Result<Vec<(GeneId, f64)>> {
    input::ranking(path)?
        .into_iter()
        .map(|(gene, score)| Ok((db.resolve_required(namespace, &gene)?, score)))
        .collect()
}

fn gsea_rows(db: &MappedDatabase, results: &[gsea::GseaResult]) -> Result<Vec<Value>> {
    let mut rows = Vec::with_capacity(results.len());
    for row in results {
        let set = find_set(db, &row.collection, &row.id)?;
        let mut value = json!({
            "id": row.id,
            "collection": row.collection,
            "name": set.name,
            "original_size": row.original_size,
            "effective_size": row.effective_size,
            "ranking_size": row.ranking_size,
            "es": row.es, "nes": row.nes, "normalization_denominator": row.normalization_denominator,
            "p_value": row.p_value, "log_p_value": row.log_p_value,
            "adjusted_p": row.adjusted_p, "log_adjusted_p": row.log_adjusted_p,
            "permutations": row.permutations, "tail_samples": row.tail_samples, "extreme_samples": row.extreme_samples,
            "monte_carlo_se": row.monte_carlo_se, "log_monte_carlo_se": row.log_monte_carlo_se,
            "zero_exceedance_upper_bound": row.zero_exceedance_upper_bound,
            "levels": row.levels, "evaluations": row.evaluations, "reused_multilevel_estimate": row.reused_multilevel_estimate,
            "tied_adjacent_ranks": row.tied_adjacent_ranks, "zero_weight_fallback": row.zero_weight_fallback,
            "status": row.status.to_string()
        });
        value["leading_edge"] = json!(row.leading_edge_details.iter().map(|gene| json!({
            "gene_id": db.gene(gene.id), "rank": gene.rank, "score": gene.score, "contribution": gene.contribution,
        })).collect::<Vec<_>>());
        rows.push(value);
    }
    Ok(rows)
}

fn compare_rankings(args: CompareArgs, method: gsea::GseaMethod) -> Result<()> {
    args.options.check()?;
    if matches!(args.options.adjust_scope, OraScope::PerCollection)
        || !matches!(args.options.alternative, Tail::Greater)
    {
        return Err(Error::Invalid(
            "ranked comparison uses joint families and standard signed GSEA scores".into(),
        ));
    }
    let db = Database::open_prefer_mapped(&args.query.db)?;
    let ns = namespace(&args.query, &db);
    let groups = read_manifest(&args.manifest, "ranking")?;
    let global = matches!(args.scope, CompareScope::Global);
    let options = gsea::GseaOptions {
        min_size: args.options.min_size,
        max_size: args.options.max_size,
        collections: args.options.collections,
        adjustment: if global {
            Adjustment::None
        } else {
            args.options.adjust
        },
        threads: args.options.threads,
        method,
        seed: args.seed.unwrap_or(42),
        weight: args.weight.unwrap_or(1.0),
        permutations: args.permutations.unwrap_or(1000),
        ..gsea::GseaOptions::default()
    };
    let mut analyses = Vec::new();
    let mut sources = BTreeMap::new();
    for group in &groups {
        let universe = GeneUniverse::new(&db, genes(&db, ns, &group.universe)?)?;
        let ranking = resolved_ranking(&db, ns, &group.signal)?;
        analyses.push(gsea::gsea(&db, &ranking, universe.genes(), &options)?);
        sources.insert(group.name.clone(), group_inputs(group, "ranking")?);
    }
    if global {
        let mut family: Vec<_> = analyses
            .iter()
            .flatten()
            .map(|row| row.log_p_value.unwrap_or(0.0))
            .collect();
        stats::adjust(&mut family, args.options.adjust)?;
        for (row, log) in analyses.iter_mut().flatten().zip(family) {
            row.log_adjusted_p = row.log_p_value.map(|_| log);
            row.adjusted_p = row.log_adjusted_p.map(f64::exp).filter(|&p| p > 0.0);
        }
    }
    let results = groups
        .iter()
        .zip(&analyses)
        .map(|(group, rows)| Ok(json!({"group": group.name, "results": gsea_rows(&db, rows)?})))
        .collect::<Result<Vec<_>>>()?;
    let mut info = provenance(&args.query, &db, &[("manifest", &args.manifest)])?;
    info["threads"] = json!(options.threads);
    info["analysis"] = json!({
        "method": format!("{method:?}"),
        "adjustment": format!("{:?}", args.options.adjust),
        "adjustment_scope": if global { "global" } else { "per-group" },
        "testing_family": "projected eligible term and group pairs, retaining unresolved hypotheses",
        "min_size": options.min_size,
        "max_size": options.max_size,
        "collections": options.collections,
        "weight": options.weight,
        "inference_score_order": if options.weight == 0.0 { "integer-scaled running-sum order" } else { "weighted ES rounded to 2^-42" },
        "permutations": options.permutations,
        "seed": options.seed,
        "fdr": args.options.fdr,
    });
    info["group_inputs"] = json!(sources);
    if let Some(out) = args.out {
        checked_output(&out)?;
        write_json(&out.join("results.json"), &results)?;
        write_provenance(&out, "comparative_gsea", &info)?;
        let path = out.join("pathway_by_group.tsv");
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(file_writer(&path)?);
        writer
            .write_record([
                "group",
                "collection",
                "term_id",
                "es",
                "nes",
                "log_p",
                "log_adjusted_p",
                "significant",
                "status",
            ])
            .map_err(|error| input::csv_error(&path, error))?;
        for (group, rows) in groups.iter().zip(&analyses) {
            for row in rows {
                let significant = args.options.fdr > 0.0
                    && row
                        .log_adjusted_p
                        .is_some_and(|p| p <= args.options.fdr.ln());
                writer
                    .serialize((
                        &group.name,
                        &row.collection,
                        &row.id,
                        row.es,
                        row.nes,
                        row.log_p_value,
                        row.log_adjusted_p,
                        significant,
                        row.status.to_string(),
                    ))
                    .map_err(|error| input::csv_error(&path, error))?;
            }
        }
        writer.flush()?;
        write_json(&out.join("summary.json"), &json!({"groups": groups.len()}))
    } else {
        print_json(&json!({"provenance": info, "groups": results}))
    }
}

fn run_gsea(args: GseaArgs, forced: Option<GseaMethod>) -> Result<()> {
    check_cutoff(args.fdr)?;
    if forced.is_some() && args.method.is_some() {
        return Err(Error::Invalid(
            "the selected command already fixes the GSEA method".into(),
        ));
    }
    input::require_one_stdin(&[&args.analysis.universe, &args.ranking])?;
    let db = Database::open_prefer_mapped(&args.analysis.query.db)?;
    let ns = namespace(&args.analysis.query, &db);
    let universe = GeneUniverse::new(&db, genes(&db, ns, &args.analysis.universe)?)?;
    let ranking = resolved_ranking(&db, ns, &args.ranking)?;
    let method = match forced.or(args.method).unwrap_or(GseaMethod::Simple) {
        GseaMethod::Simple => gsea::GseaMethod::Simple,
        GseaMethod::Multilevel => gsea::GseaMethod::Multilevel,
    };
    let mut multilevel = gsea::MultilevelOptions::default();
    if method != gsea::GseaMethod::Multilevel
        && [
            args.multilevel_particles,
            args.multilevel_replicates,
            args.multilevel_max_evaluations,
        ]
        .iter()
        .any(Option::is_some)
    {
        return Err(Error::Invalid(
            "multilevel execution options require the multilevel method".into(),
        ));
    }
    if let Some(particles) = args.multilevel_particles {
        multilevel.particles = particles;
    }
    if let Some(replicates) = args.multilevel_replicates {
        multilevel.replicates = replicates;
    }
    if let Some(evaluations) = args.multilevel_max_evaluations {
        multilevel.max_evaluations = evaluations;
    }
    let options = gsea::GseaOptions {
        min_size: args.min_size,
        max_size: args.max_size,
        weight: args.weight,
        permutations: args.permutations,
        threads: args.threads,
        max_workspace_bytes: args
            .memory_limit
            .checked_mul(1024 * 1024)
            .ok_or_else(|| Error::Invalid("GSEA memory limit is too large".into()))?,
        multilevel,
        seed: args.seed,
        collections: args.collections,
        adjustment: args.adjust,
        method,
        score_type: match args.score {
            ScoreType::Standard => gsea::ScoreType::Standard,
            ScoreType::Positive => gsea::ScoreType::Positive,
            ScoreType::Negative => gsea::ScoreType::Negative,
        },
    };
    let results = gsea::gsea(&db, &ranking, universe.genes(), &options)?;
    let rows = gsea_rows(&db, &results)?;
    let mut info = provenance(
        &args.analysis.query,
        &db,
        &[
            ("universe", &args.analysis.universe),
            ("ranking", &args.ranking),
        ],
    )?;
    info["threads"] = json!(options.threads);
    info["analysis"] = json!({
        "method": format!("{:?}", method), "null": "competitive uniform size-matched gene sets",
        "score_type": format!("{:?}", options.score_type), "seed": options.seed,
        "weight": options.weight,
        "inference_score_order": if options.weight == 0.0 { "integer-scaled running-sum order" } else { "weighted ES rounded to 2^-42" }, "permutations": options.permutations, "fdr": args.fdr,
        "rng": "SplitMix64 with rejection for bounded draws",
        "estimated_workspace_limit_mib": args.memory_limit,
        "multilevel": if method == gsea::GseaMethod::Multilevel { Some(json!({
            "particles": options.multilevel.particles,
            "max_levels": options.multilevel.max_levels,
            "moves": options.multilevel.moves,
            "replicates": options.multilevel.replicates,
            "max_evaluations": options.multilevel.max_evaluations,
        })) } else { None },
        "min_size": options.min_size, "max_size": options.max_size, "collections": options.collections,
        "adjustment": format!("{:?}", options.adjustment), "adjustment_scope": "joint",
        "testing_family": "all projected sets within size bounds and smaller than the ranked universe; unresolved hypotheses retain family position at p=1",

    });
    if let Some(out) = &args.analysis.out {
        let significant: Vec<_> = rows
            .iter()
            .zip(&results)
            .filter(|(_, result)| {
                args.fdr > 0.0 && result.log_adjusted_p.is_some_and(|p| p <= args.fdr.ln())
            })
            .map(|(row, _)| row)
            .collect();
        checked_output(out)?;
        write_json(&out.join("results.json"), &rows)?;
        write_json(&out.join("significant_pathways.json"), &significant)?;
        write_gsea_table(&out.join("results.tsv"), &rows)?;
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(file_writer(&out.join("leading_edge.tsv"))?);
        let error = |e| input::csv_error(Path::new("leading_edge.tsv"), e);
        writer
            .write_record([
                "collection",
                "term_id",
                "gene_id",
                "rank",
                "score",
                "contribution",
            ])
            .map_err(error)?;
        for row in &results {
            for g in &row.leading_edge_details {
                writer
                    .serialize((
                        &row.collection,
                        &row.id,
                        db.gene(g.id),
                        g.rank,
                        g.score,
                        g.contribution,
                    ))
                    .map_err(error)?;
            }
        }
        writer.flush()?;
        write_universe(out, &db, &universe)?;
        write_provenance(out, "gsea", &info)?;
        write_json(
            &out.join("summary.json"),
            &json!({
                "tested_terms": rows.len(), "significant_terms": significant.len(), "ranking_size": ranking.len(),
                "undefined_adjusted_terms": results.iter().filter(|row| row.adjusted_p.is_none()).count(),
            }),
        )
    } else {
        print_json(&json!({"provenance": info, "results": rows}))
    }
}

fn write_gsea_table(path: &Path, rows: &[Value]) -> Result<()> {
    const COLUMNS: &[&str] = &[
        "collection",
        "id",
        "name",
        "original_size",
        "effective_size",
        "ranking_size",
        "es",
        "nes",
        "normalization_denominator",
        "p_value",
        "log_p_value",
        "adjusted_p",
        "log_adjusted_p",
        "permutations",
        "tail_samples",
        "extreme_samples",
        "monte_carlo_se",
        "log_monte_carlo_se",
        "zero_exceedance_upper_bound",
        "levels",
        "evaluations",
        "status",
    ];
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(file_writer(path)?);
    let error = |e| input::csv_error(path, e);
    writer.write_record(COLUMNS).map_err(error)?;
    for row in rows {
        writer
            .write_record(COLUMNS.iter().map(|&key| match &row[key] {
                Value::String(text) => text.clone(),
                Value::Null => String::new(),
                value => value.to_string(),
            }))
            .map_err(error)?;
    }
    writer.flush()?;
    Ok(())
}

pub fn run(cli: Cli) -> Result<()> {
    match cli.command {
        Command::Db { command } => run_db(command),
        Command::MapIds {
            query,
            genes: source,
        } => {
            let db = Database::open_prefer_mapped(&query.db)?;
            let ns = namespace(&query, &db);
            let mapped: Vec<_> = input::gene_list(&source)?
                .iter()
                .map(|id| match db.resolve(ns, id) {
                    Mapping::Mapped(key) => {
                        json!({"input": id, "status": "mapped", "candidates": [db.gene(key)]})
                    }
                    Mapping::Ambiguous(keys) => {
                        json!({"input": id, "status": "ambiguous", "candidates": names(&db, keys)})
                    }
                    Mapping::Unmapped => {
                        json!({"input": id, "status": "unmapped", "candidates": []})
                    }
                })
                .collect();
            print_json(&json!({"species": db.species(), "input_namespace": ns, "mappings": mapped}))
        }
        Command::Universe { query, universe } => {
            let db = Database::open_prefer_mapped(&query.db)?;
            let universe = GeneUniverse::new(&db, genes(&db, namespace(&query, &db), &universe)?)?;
            print_json(&json!({"species": db.species(), "genes": names(&db, universe.genes())}))
        }
        Command::Lookup {
            db,
            collection,
            term,
        } => {
            let db = Database::open_prefer_mapped(db)?;
            let sets: Vec<_> = db
                .sets()
                .iter()
                .filter(|set| {
                    collection.as_ref().is_none_or(|c| &set.collection == c)
                        && term.as_ref().is_none_or(|id| &set.id == id)
                })
                .map(|set| {
                    json!({
                        "collection": set.collection, "id": set.id, "name": set.name,
                        "description": set.description, "members": set.members.len(),
                    })
                })
                .collect();
            print_json(&sets)
        }
        Command::Members {
            db,
            collection,
            term,
        } => {
            let db = Database::open_prefer_mapped(db)?;
            let set = find_set(&db, &collection, &term)?;
            print_json(
                &json!({"collection": collection, "id": term, "genes": names(&db, &set.members)}),
            )
        }
        Command::Ancestors { db, term } => ontology_query(&db, &term, true),
        Command::Descendants { db, term } => ontology_query(&db, &term, false),
        Command::Overlap {
            db,
            collection,
            left,
            right,
        } => {
            let db = Database::open_prefer_mapped(db)?;
            let a = find_set(&db, &collection, &left)?;
            let b = find_set(&db, &collection, &right)?;
            let jaccard = interpretation::jaccard(&a.members, &b.members);
            let shared: Vec<_> = a
                .members
                .iter()
                .copied()
                .filter(|id| b.members.binary_search(id).is_ok())
                .collect();
            print_json(&json!({
                "collection": collection, "left": left, "right": right,
                "jaccard": jaccard, "shared_genes": names(&db, &shared),
            }))
        }
        Command::SemanticSimilarity { db, left, right } => {
            let db = Database::open_prefer_mapped(db)?;
            let graph = db
                .ontology()
                .ok_or_else(|| Error::Invalid("database has no GO ontology".into()))?;
            let wang = graph.wang_similarity(&left, &right)?;
            print_json(&json!({"left": left, "right": right, "method": "Wang", "similarity": wang}))
        }
        Command::Simplify {
            evidence: args,
            similarity,
        } => {
            let method = match similarity {
                SimilarityMethod::Jaccard => interpretation::Similarity::Jaccard,
                SimilarityMethod::Wang => interpretation::Similarity::Wang,
            };
            evidence(args, EvidenceArtifact::Themes(method))
        }
        Command::Interpret(args) => evidence(args, EvidenceArtifact::Text),
        Command::Network(args) => evidence(args, EvidenceArtifact::Graph),
        Command::Report(args) => evidence(args, EvidenceArtifact::Html),
        Command::Plot { evidence: args, .. } => evidence(args, EvidenceArtifact::Svg),
        Command::LeadingEdge { input } => leading_edge(&input),
        Command::Ora {
            analysis,
            options,
            genes,
        } => checked_ora(&analysis, &options, &genes),
        Command::Run {
            analysis,
            options,
            markers,
            marker_summary,
            direction,
            ..
        } => run_markers(analysis, options, markers, marker_summary, direction),
        Command::Compare(args) => match args.method {
            CompareMethod::Ora => {
                if args.seed.is_some() || args.permutations.is_some() || args.weight.is_some() {
                    return Err(Error::Invalid(
                        "seed, permutations and weight apply only to ranked comparisons".into(),
                    ));
                }
                compare(
                    args.query,
                    args.options,
                    args.manifest,
                    args.out,
                    args.scope,
                )
            }
            CompareMethod::GseaSimple => compare_rankings(*args, gsea::GseaMethod::Simple),
            CompareMethod::GseaMultilevel => compare_rankings(*args, gsea::GseaMethod::Multilevel),
        },
        Command::Gsea(args) => run_gsea(args, None),
        Command::GseaSimple(args) => run_gsea(args, Some(GseaMethod::Simple)),
        Command::GseaMultilevel(args) => run_gsea(args, Some(GseaMethod::Multilevel)),
        Command::Explain { method } => print_json(&match method {
            ExplainedMethod::Ora => json!({
                "method": "ORA", "null": "fixed margins; random foreground within explicit universe",
                "default_alternative": "greater", "default_adjustment": "BH",
                "family": "all eligible projected terms, including zero overlap",
            }),
            ExplainedMethod::GseaSimple => json!({
                "method": "simple preranked GSEA", "null": "uniform size-matched sets",
                "normalization": "same-sign mean absolute null ES",
                "requirement": "one finite score per explicit universe gene",
            }),
            ExplainedMethod::GseaMultilevel => json!({
                "method": "adaptive multilevel GSEA", "status": "experimental",
                "null": "uniform size-matched sets, conditioned on sign in standard mode",
                "inference": "independent adaptive pilot and fixed-level SMC replicates",
            }),
            ExplainedMethod::Database => json!({
                "format": "KENRICH v1", "identity": "single taxon, explicit namespaces, exact identifiers",
                "integrity": "index SHA-256 and membership SHA-256",
                "startup": "verified mapped membership arrays when the OS guarantees immutability; owned fallback",
            }),
        }),
        Command::Adjust { method, p } => {
            let mut logs: Vec<_> = p
                .iter()
                .map(|&p| {
                    check_cutoff(p)?;
                    Ok(p.ln())
                })
                .collect::<Result<_>>()?;
            stats::adjust(&mut logs, method)?;
            print_json(&logs.into_iter().map(f64::exp).collect::<Vec<_>>())
        }
    }
}

fn ontology_query(db: &Path, term: &str, ancestors: bool) -> Result<()> {
    let db = Database::open_prefer_mapped(db)?;
    let ontology = db
        .ontology()
        .ok_or_else(|| Error::Invalid("database has no GO ontology".into()))?;
    let traversal = knowledge::Propagation::IsAAndPartOf;
    if ancestors {
        print_json(&ontology.ancestors(term, traversal)?)
    } else {
        print_json(&ontology.descendants(term, traversal)?)
    }
}
