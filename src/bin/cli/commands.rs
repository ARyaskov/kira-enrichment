use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, OpenOptions},
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
};

use clap::{Args, Parser, Subcommand, ValueEnum};
use kira_enrichment::{
    Database, DatabaseBuilder, Error, GeneId, GeneUniverse, MappedDatabase, Mapping, Memberships,
    OraEvidence, OraExecution, OraOptions, OraProjectionCache, OraResult, Resource, Result,
    Species,
    execution::{AdjustmentFamily, EvidencePolicy, Execution, OccurrenceIndex, OraRecord, Spool},
    gsea, hardware, interpretation, knowledge, ora_profiled,
    stats::{self, Adjustment, Alternative},
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::input;
mod bundle_cli;
#[path = "commands/compare.rs"]
mod compare;
#[path = "commands/runtime.rs"]
mod runtime;
use runtime::{Publication, Runtime, write_occurrences};
use std::time::Instant;

#[derive(Parser)]
#[command(
    version,
    about = "Offline functional enrichment for gene lists and complete rankings"
)]
pub struct Cli {
    #[command(flatten)]
    runtime: Runtime,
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
    /// Run simple preranked GSEA with size-matched permutations.
    GseaSimple(GseaArgs),
    /// Run experimental multilevel preranked GSEA.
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
    /// Validate every contrast and its database mapping without running tests.
    ValidateBundle(bundle_cli::Source),
    /// Analyze complete SCG evidence. ORA requires --max-marker-padj.
    Run(Box<bundle_cli::Run>),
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

fn write_array<T>(mut out: impl Write, rows: impl IntoIterator<Item = Result<T>>) -> Result<()>
where
    T: Serialize,
{
    out.write_all(b"[")?;
    for (i, row) in rows.into_iter().enumerate() {
        if i != 0 {
            out.write_all(b",")?;
        }
        serde_json::to_writer(&mut out, &row?)?;
    }
    out.write_all(b"]")?;
    out.flush()?;
    Ok(())
}

fn stdout_rows(meta: Value, rows: impl IntoIterator<Item = Result<Value>>) -> Result<()> {
    let mut out = BufWriter::new(io::stdout().lock());
    let mut header = serde_json::to_vec(&meta)?;
    header.pop();
    out.write_all(&header)?;
    out.write_all(b",\"results\":")?;
    write_array(&mut out, rows)?;
    out.write_all(b"}\n")?;
    out.flush()?;
    Ok(())
}

fn names<'a>(db: &'a MappedDatabase, genes: &[GeneId]) -> Vec<&'a str> {
    genes.iter().filter_map(|&id| db.gene(id)).collect()
}

fn provenance(
    query: &Query,
    db: &MappedDatabase,
    paths: &[(&str, &Path, Option<&str>)],
) -> Result<Value> {
    let mut inputs = BTreeMap::new();
    inputs.insert(
        "database",
        json!({"path":query.db,"sha256":db.file_sha256()}),
    );
    for &(key, path, sha256) in paths {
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

fn build(args: BuildArgs, rt: &Runtime) -> Result<()> {
    let exec = rt.execution()?;
    let start = Instant::now();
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
    let database = builder.build_budgeted(exec.available_bytes())?;
    let _snapshot = exec.reserve("compiled database", database.resident_bytes())?;
    let build_seconds = start.elapsed().as_secs_f64();
    let save = Instant::now();
    database.save(&args.output)?;
    let save_seconds = save.elapsed().as_secs_f64();
    let meta = Database::inspect(&args.output)?;
    rt.profile(json!({"build_seconds":build_seconds,"save_seconds":save_seconds,
        "resident_bytes":database.resident_bytes(),"section_bytes":meta.section_bytes,"file_bytes":meta.file_bytes}))?;
    print_json(&meta)
}

fn run_db(command: DbCommand, rt: &Runtime) -> Result<()> {
    let start = Instant::now();
    match command {
        DbCommand::Build(args) => build(*args, rt),
        DbCommand::Inspect { path } | DbCommand::List { path } => {
            let db = Database::open_selective(path, &rt.db_access, "summary")?;
            rt.profile(json!({"verified_sections":db.verified_sections(),"actual":db.access_mode(),"requested":rt.db_access,"fallback":db.access_fallback(),"open_seconds":start.elapsed().as_secs_f64()}))?;
            print_json(&db.metadata())
        }
        DbCommand::Validate { path } => {
            let run = rt.open(&path)?;
            run.db.validate()?;
            run.report(json!({"verification":"exhaustive"}))?;
            print_json(&run.db.metadata())
        }
        DbCommand::Export { path } => {
            let db = Database::open_selective(path, &rt.db_access, "forward")?;
            let mut out = BufWriter::new(io::stdout().lock());
            out.write_all(b"{\"database\":")?;
            serde_json::to_writer(&mut out, &db.metadata())?;
            out.write_all(b",\"sets\":")?;
            write_array(&mut out, db.sets().iter().map(|s|Ok(json!({
                "collection":s.collection,"id":s.id,"name":s.name,"description":s.description,
                "genes":s.members.iter().map(|&id|db.gene(id)).collect::<Vec<_>>()
            }))))?;
            out.write_all(b"}\n")?;
            out.flush()?;
            Ok(())
        }
        DbCommand::Compare { left, right } => {
            let a = Database::open_selective(left, &rt.db_access, "forward")?;
            let b = Database::open_selective(right, &rt.db_access, "forward")?;
            if a.species().taxonomy_id != b.species().taxonomy_id
                || a.species().canonical_namespace != b.species().canonical_namespace
            {
                return Err(Error::Invalid(
                    "database comparison requires the same taxon and canonical namespace".into(),
                ));
            }
            let mut x = a.sets().iter().peekable();
            let mut y = b.sets().iter().peekable();
            let mut removed = Vec::new();
            let mut added = Vec::new();
            let mut changed = Vec::new();
            while let (Some(&l), Some(&r)) = (x.peek(), y.peek()) {
                let left = (&l.collection, &l.id);
                let right = (&r.collection, &r.id);
                match left.cmp(&right) {
                    std::cmp::Ordering::Less => {
                        removed.push(left);
                        x.next();
                    }
                    std::cmp::Ordering::Greater => {
                        added.push(right);
                        y.next();
                    }
                    std::cmp::Ordering::Equal => {
                        if l.name != r.name
                            || l.description != r.description
                            || l.members
                                .iter()
                                .map(|&id| a.gene(id))
                                .ne(r.members.iter().map(|&id| b.gene(id)))
                        {
                            changed.push(left);
                        }
                        x.next();
                        y.next();
                    }
                }
            }
            removed.extend(x.map(|s| (&s.collection, &s.id)));
            added.extend(y.map(|s| (&s.collection, &s.id)));
            print_json(
                &json!({"left":a.metadata(),"right":b.metadata(),"removed":removed,"added":added,"changed":changed}),
            )
        }
    }
}

fn search_set<'a>(
    sets: &'a [kira_enrichment::GeneSet<Memberships>],
    collection: &str,
    term: &str,
) -> Result<&'a kira_enrichment::GeneSet<Memberships>> {
    let pos = sets
        .binary_search_by(|set| (set.collection.as_str(), set.id.as_str()).cmp(&(collection, term)))
        .map_err(|_| Error::Invalid(format!("unknown term {collection}/{term}")))?;
    Ok(&sets[pos])
}

fn ordinal(db: &MappedDatabase, collection: &str, id: &str) -> Result<usize> {
    db.sets()
        .binary_search_by(|s| (s.collection.as_str(), s.id.as_str()).cmp(&(collection, id)))
        .map_err(|_| Error::Invalid("unknown result term".into()))
}

fn omit_edges(row: &mut gsea::GseaResult, rt: &Runtime, fdr: f64) {
    if !rt.keep(fdr > 0. && row.log_adjusted_p.is_some_and(|p| p <= fdr.ln())) {
        row.evidence_omitted = true;
        row.leading_edge = Vec::new();
        row.leading_edge_details = Vec::new();
    }
}

fn ora_row(db: &MappedDatabase, row: &OraResult<'_>) -> Value {
    let mut value = json!(row);
    value["genes"] = if row.evidence_omitted {
        Value::Null
    } else {
        json!(names(db, &row.genes))
    };
    value
}

fn significant(row: &OraResult<'_>, fdr: f64) -> bool {
    fdr > 0.0 && row.log_adjusted_p <= fdr.ln()
}

fn write_ora_evidence(
    out: &Path,
    db: &MappedDatabase,
    group: GroupView<'_, '_>,
    fdr: f64,
    threshold: f64,
) -> Result<()> {
    write_array(
        file_writer(&out.join("results.json"))?,
        group.rows.iter().map(|row| Ok(ora_row(db, row))),
    )?;
    let result = group.rows;
    let groups = [group];
    write_ora_table(&out.join("all_tested_terms.tsv"), db, &groups, None)?;
    write_ora_table(&out.join("significant_terms.tsv"), db, &groups, Some(fdr))?;
    if result.iter().any(|r| r.evidence_omitted) {
        return Ok(());
    }
    let themes = interpretation::simplify(db, result, fdr, threshold)?;
    write_json(&out.join("functional_themes.json"), &themes)?;
    write_text(
        &out.join("interpretation.md"),
        &interpretation::interpret(db, result, fdr)?,
    )?;
    interpretation::write_network_graphml(
        file_writer(&out.join("enrichment.graphml"))?,
        db,
        result,
        fdr,
        threshold,
    )?;
    interpretation::write_ora_report(
        file_writer(&out.join("report.html"))?,
        db,
        result,
        fdr,
        threshold,
    )?;
    write_text(
        &out.join("dotplot.svg"),
        &interpretation::dotplot_svg(db, result, fdr)?,
    )?;
    Ok(())
}

fn checked_ora(analysis: &Analysis, options: &OraArgs, path: &Path, rt: &Runtime) -> Result<()> {
    options.check()?;
    input::require_one_stdin(&[&analysis.universe, path])?;
    let run = rt.open(&analysis.query.db)?;
    let db = &run.db;
    let ns = namespace(&analysis.query, db);
    let bg = load_genes(&run, ns, &analysis.universe)?;
    let universe = GeneUniverse::new(db, bg.rows)?;
    let fg = load_genes(&run, ns, path)?;
    let foreground = fg.rows;
    let settings = rt.ora(
        options.threads,
        run.exec.available_bytes() + db.resident_bytes(),
        false,
        options.fdr,
    );
    let (result, profile) = ora_profiled(&universe, &foreground, &options.options(), &settings)?;
    let _scratch = run.exec.reserve(
        "ORA query",
        profile
            .estimated_peak_bytes
            .saturating_sub(db.resident_bytes()),
    )?;
    let start = Instant::now();
    let mut info = provenance(
        &analysis.query,
        db,
        &[
            ("universe", &analysis.universe, bg.sha256.as_deref()),
            ("foreground", path, fg.sha256.as_deref()),
        ],
    )?;
    info["analysis"] = ora_metadata(options);
    info["threads"] = json!(options.threads);
    info["threads_used"] = json!(profile.workers);
    run.annotate(&mut info);
    let hashing = start.elapsed().as_secs_f64();
    let start = Instant::now();
    if let Some(out) = &analysis.out {
        let publication = Publication::new(out)?;
        let out = &*publication;
        write_ora_evidence(
            out,
            db,
            GroupView::single(&result),
            options.fdr,
            options.similarity_threshold,
        )?;
        write_universe(out, db, &universe)?;
        write_provenance(out, "ora", &info)?;
        write_json(
            &out.join("summary.json"),
            &json!({
                "tested_terms": result.len(),
                "significant_terms": result.iter().filter(|row| significant(row, options.fdr)).count(),
                "universe_size": universe.genes().len(),
                "resource_count": db.resources().len(),
            }),
        )?;
        run.report(json!({"ora":profile,"hash_seconds":hashing,"output_seconds":start.elapsed().as_secs_f64()}))?;
        publication.publish()
    } else {
        stdout_rows(
            json!({"provenance":info}),
            result.iter().map(|r| Ok(ora_row(db, r))),
        )?;
        run.report(json!({"ora":profile,"hash_seconds":hashing,"output_seconds":start.elapsed().as_secs_f64()}))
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
    let rows = load_rows(input)?;
    if rows
        .as_array()
        .is_some_and(|rows| rows.iter().any(|r| r["evidence_omitted"] == true))
    {
        return Err(Error::Invalid(
            "saved evidence was omitted. Repeat with --evidence all".into(),
        ));
    }
    Ok(rows)
}

fn load_rows(input: &Path) -> Result<Value> {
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

fn evidence(args: EvidenceArgs, artifact: EvidenceArtifact, rt: &Runtime) -> Result<()> {
    let run = rt.open(&args.db)?;
    let db = &run.db;
    let _saved = if args.input != Path::new("-") {
        Some(run.exec.reserve(
            "saved evidence",
            (fs::metadata(&args.input)?.len() as usize).saturating_mul(12),
        )?)
    } else {
        None
    };
    let saved: Vec<SavedResult> = serde_json::from_value(result_rows(&args.input)?)?;
    let mut seen = BTreeSet::new();
    let rows = saved
        .iter()
        .map(|row| {
            let set = search_set(db.sets(), &row.collection, &row.id)?;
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
                evidence_omitted: false,
                family_size: row.family_size,
                genes,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let output = match artifact {
        EvidenceArtifact::Themes(method) => {
            let themes =
                interpretation::simplify_with(db, &rows, args.fdr, args.threshold, method)?;
            return if let Some(path) = args.out {
                write_json(&path, &themes)
            } else {
                print_json(&themes)
            };
        }
        EvidenceArtifact::Text => interpretation::interpret(db, &rows, args.fdr)?,
        EvidenceArtifact::Graph | EvidenceArtifact::Html => {
            let mut writer: Box<dyn Write> = match args.out {
                Some(path) => Box::new(file_writer(&path)?),
                None => Box::new(BufWriter::new(io::stdout().lock())),
            };
            if matches!(artifact, EvidenceArtifact::Graph) {
                interpretation::write_network_graphml(
                    &mut writer,
                    db,
                    &rows,
                    args.fdr,
                    args.threshold,
                )?;
            } else {
                interpretation::write_ora_report(&mut writer, db, &rows, args.fdr, args.threshold)?;
            }
            writer.flush()?;
            return Ok(());
        }
        EvidenceArtifact::Svg => interpretation::dotplot_svg(db, &rows, args.fdr)?,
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

struct GroupView<'a, 'db> {
    group: &'a str,
    reference: &'a str,
    direction: &'a str,
    rows: &'a [OraResult<'db>],
}

impl<'db> GroupView<'_, 'db> {
    fn single<'a>(rows: &'a [OraResult<'db>]) -> GroupView<'a, 'db> {
        GroupView {
            group: "",
            reference: "",
            direction: "",
            rows,
        }
    }
}

fn write_ora_table(
    path: &Path,
    db: &MappedDatabase,
    groups: &[GroupView<'_, '_>],
    cutoff: Option<f64>,
) -> Result<()> {
    let mut writer = ora_header(path)?;
    append_ora(&mut writer, path, db, groups, cutoff)?;
    writer.flush()?;
    Ok(())
}

type Table = csv::Writer<BufWriter<fs::File>>;
fn ora_header(path: &Path) -> Result<Table> {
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
    Ok(writer)
}
fn append_ora(
    writer: &mut Table,
    path: &Path,
    db: &MappedDatabase,
    groups: &[GroupView<'_, '_>],
    cutoff: Option<f64>,
) -> Result<()> {
    let error = |e| input::csv_error(path, e);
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
                    if row.evidence_omitted {
                        "null".into()
                    } else {
                        serde_json::to_string(&names(db, &row.genes))?
                    },
                ])
                .map_err(error)?;
        }
    }
    Ok(())
}

struct ManifestGroup {
    name: String,
    signal: PathBuf,
    universe: PathBuf,
}

fn read_manifest(
    manifest: &Path,
    signal_type: &str,
    exec: &Execution,
) -> Result<input::Loaded<ManifestGroup>> {
    let (mut table, hash) = input::hashed_table(manifest)?;
    let mut allocation = exec.reserve("comparison metadata", 0)?;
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
        allocation.grow(
            "comparison metadata",
            2048usize
                .saturating_add(row.as_slice().len().saturating_mul(8))
                .saturating_add(directory.as_os_str().len().saturating_mul(6)),
        )?;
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
    Ok(input::Loaded {
        rows: groups,
        sha256: hash.finish(),
        allocation,
    })
}

fn load_genes(
    run: &runtime::AnalysisRun<'_>,
    ns: &str,
    path: &Path,
) -> Result<input::Loaded<GeneId>> {
    input::resolved(path, &run.exec, false, |gene, _| {
        run.db.resolve_required(ns, gene)
    })
}
fn load_ranking(
    run: &runtime::AnalysisRun<'_>,
    ns: &str,
    path: &Path,
) -> Result<input::Loaded<(GeneId, f64)>> {
    input::resolved(path, &run.exec, true, |gene, score| {
        Ok((run.db.resolve_required(ns, gene)?, score))
    })
}

fn gsea_row(db: &MappedDatabase, row: &gsea::GseaResult) -> Result<Value> {
    gsea_fields(db, row, true)
}
fn gsea_fields(db: &MappedDatabase, row: &gsea::GseaResult, evidence: bool) -> Result<Value> {
    let set = search_set(db.sets(), &row.collection, &row.id)?;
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
        "screen_extreme_samples": row.screen_extreme_samples,
        "diagnostic_interval_method": row.diagnostic_interval_method(),
        "replicate_log_mean": row.replicate_log_moments.map(|m|m[0]),
        "replicate_log_variance": row.replicate_log_moments.map(|m|m[1]),
        "diagnostic_uniform": row.diagnostic_uniform, "edge_strata": row.edge_strata,
        "diagnostic_log_lower": row.diagnostic_log_lower,
        "diagnostic_log_upper": row.diagnostic_log_upper,
        "zero_exceedance_upper_bound": row.zero_exceedance_upper_bound,
        "levels": row.levels, "evaluations": row.evaluations, "reused_multilevel_estimate": row.reused_multilevel_estimate,
        "multilevel_replicates_completed": row.multilevel_replicates_completed,
        "multilevel_replicates_nonzero": row.multilevel_replicates_nonzero,
        "tied_adjacent_ranks": row.tied_adjacent_ranks, "zero_weight_fallback": row.zero_weight_fallback,
        "inference_route": row.inference_route, "computation_outcome": row.computation_outcome,
        "uncertainty_reliability": row.uncertainty_reliability,
        "adjusted_probability_underflow": row.adjusted_probability_underflow(),
        "status": row.status.to_string()
    });
    if evidence {
        value["leading_edge"] = json!(row.leading_edge_details.iter().map(|gene| json!({
            "gene_id": db.gene(gene.id), "rank": gene.rank, "score": gene.score, "contribution": gene.contribution,
        })).collect::<Vec<_>>());
    }
    if row.evidence_omitted {
        value["leading_edge"] = Value::Null;
        value["evidence_omitted"] = json!(true);
    }
    Ok(value)
}

fn gsea_diagnostics<'a>(rows: impl IntoIterator<Item = &'a gsea::GseaResult>) -> Value {
    let mut routes = BTreeMap::new();
    let mut outcomes = BTreeMap::new();
    let mut uncertainty = BTreeMap::new();
    let mut unresolved = 0;
    let mut adjusted_underflow = 0;
    for row in rows {
        *routes.entry(row.inference_route).or_insert(0) += 1;
        *outcomes.entry(row.computation_outcome).or_insert(0) += 1;
        *uncertainty.entry(row.uncertainty_reliability).or_insert(0) += 1;
        unresolved += usize::from(row.log_adjusted_p.is_none());
        adjusted_underflow += usize::from(row.adjusted_probability_underflow());
    }
    json!({
        "inference_routes": routes,
        "computation_outcomes": outcomes,
        "uncertainty_reliability": uncertainty,
        "undefined_adjusted_terms": unresolved,
        "adjusted_probability_underflow_terms": adjusted_underflow,
    })
}

fn run_gsea(args: GseaArgs, forced: Option<GseaMethod>, rt: &Runtime) -> Result<()> {
    check_cutoff(args.fdr)?;
    if forced.is_some() && args.method.is_some() {
        return Err(Error::Invalid(
            "the selected command already fixes the GSEA method".into(),
        ));
    }
    input::require_one_stdin(&[&args.analysis.universe, &args.ranking])?;
    let run = rt.open(&args.analysis.query.db)?;
    let db = &run.db;
    let ns = namespace(&args.analysis.query, db);
    let bg = load_genes(&run, ns, &args.analysis.universe)?;
    let universe = GeneUniverse::new(db, bg.rows)?;
    let ranks = load_ranking(&run, ns, &args.ranking)?;
    let ranking = ranks.rows;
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
    let mut options = gsea::GseaOptions {
        min_size: args.min_size,
        max_size: args.max_size,
        weight: args.weight,
        permutations: args.permutations,
        threads: args.threads,
        max_workspace_bytes: run.exec.available_bytes(),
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
    let _rows = run.ranked_reservation(&options, ranking.len())?;
    options.max_workspace_bytes = run.exec.available_bytes();
    let (results, profile) = gsea::gsea_profiled(
        db,
        &ranking,
        universe.genes(),
        &options,
        gsea::Projection::Auto,
        rt.edges(false, args.fdr),
    )?;
    drop(
        run.exec.reserve(
            "GSEA scratch",
            profile
                .projection_scratch_bytes
                .max(profile.worker_scratch_bytes),
        )?,
    );
    let start = Instant::now();
    let mut info = provenance(
        &args.analysis.query,
        db,
        &[
            ("universe", &args.analysis.universe, bg.sha256.as_deref()),
            ("ranking", &args.ranking, ranks.sha256.as_deref()),
        ],
    )?;
    info["threads"] = json!(options.threads);
    info["analysis"] = json!({
        "method": format!("{:?}", method), "null": "competitive uniform size-matched gene sets",
        "requested_threads": options.threads,
        "actual_threads": profile.workers,
        "score_type": format!("{:?}", options.score_type), "seed": options.seed,
        "weight": options.weight,
        "inference_score_order": if options.weight == 0.0 { "integer-scaled running-sum order" } else { "weighted ES rounded to 2^-42" }, "permutations": options.permutations, "fdr": args.fdr,
        "rng": "SplitMix64 with rejection for bounded draws",
        "estimated_workspace_limit_mib": rt.memory_limit,
        "estimated_workspace_excludes": ["database", "ranking", "retained results"],
        "multilevel": if method == gsea::GseaMethod::Multilevel { Some(json!({
            "screen_permutations": options.permutations,
            "screen_min_exceedances": gsea::SCREEN_MIN_EXCEEDANCES,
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
    run.annotate(&mut info);
    let hashing = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let mut summary = gsea_diagnostics(&results);
    summary["tested_terms"] = json!(results.len());
    summary["ranking_size"] = json!(ranking.len());
    summary["significant_terms"] = json!(
        results
            .iter()
            .filter(|row| args.fdr > 0.0 && row.log_adjusted_p.is_some_and(|p| p <= args.fdr.ln()))
            .count()
    );
    if let Some(out) = &args.analysis.out {
        let publication = Publication::new(out)?;
        let out = &*publication;
        write_ranked_evidence(out, db, &results, args.fdr)?;
        write_universe(out, db, &universe)?;
        write_provenance(out, "gsea", &info)?;

        write_json(&out.join("summary.json"), &summary)?;
        run.report(json!({"gsea":profile,"hash_seconds":hashing,"output_seconds":start.elapsed().as_secs_f64()}))?;
        publication.publish()
    } else {
        stdout_rows(
            json!({"provenance":info,"summary":summary}),
            results.iter().map(|r| gsea_row(db, r)),
        )?;
        run.report(json!({"gsea":profile,"hash_seconds":hashing,"output_seconds":start.elapsed().as_secs_f64()}))
    }
}

fn write_ranked_evidence(
    out: &Path,
    db: &MappedDatabase,
    results: &[gsea::GseaResult],
    fdr: f64,
) -> Result<()> {
    write_array(
        file_writer(&out.join("results.json"))?,
        results.iter().map(|r| gsea_row(db, r)),
    )?;
    write_array(
        file_writer(&out.join("significant_pathways.json"))?,
        results
            .iter()
            .filter(|r| fdr > 0. && r.log_adjusted_p.is_some_and(|p| p <= fdr.ln()))
            .map(|r| gsea_row(db, r)),
    )?;
    write_gsea_table(&out.join("results.tsv"), db, results)?;
    if results.iter().any(|row| row.evidence_omitted)
        && results.iter().all(|row| row.evidence_omitted)
    {
        return Ok(());
    }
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
    for row in results {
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
    interpretation::write_gsea_report(file_writer(&out.join("report.html"))?, db, results)
}

fn write_gsea_table(path: &Path, db: &MappedDatabase, rows: &[gsea::GseaResult]) -> Result<()> {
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
        "screen_extreme_samples",
        "diagnostic_interval_method",
        "replicate_log_mean",
        "replicate_log_variance",
        "diagnostic_uniform",
        "edge_strata",
        "diagnostic_log_lower",
        "diagnostic_log_upper",
        "zero_exceedance_upper_bound",
        "levels",
        "evaluations",
        "multilevel_replicates_completed",
        "multilevel_replicates_nonzero",
        "reused_multilevel_estimate",
        "tied_adjacent_ranks",
        "zero_weight_fallback",
        "inference_route",
        "computation_outcome",
        "uncertainty_reliability",
        "adjusted_probability_underflow",
        "evidence_omitted",
        "status",
    ];
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(file_writer(path)?);
    let error = |e| input::csv_error(path, e);
    writer.write_record(COLUMNS).map_err(error)?;
    for row in rows {
        let row = gsea_fields(db, row, false)?;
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
    let rt = &cli.runtime;
    match cli.command {
        Command::Db { command } => run_db(command, rt),
        Command::MapIds {
            query,
            genes: source,
        } => {
            let db = Database::open_selective(&query.db, &rt.db_access, "dictionary")?;
            let ns = query
                .id_type
                .as_deref()
                .unwrap_or(&db.species().canonical_namespace);
            let mapped: Vec<_> = input::gene_list(&source)?
                .iter()
                .map(|id| match db.resolve(ns, id) {
                    Mapping::Mapped(key) => {
                        json!({"input": id, "status": "mapped", "candidates": [db.gene(key)]})
                    }
                    Mapping::Ambiguous(keys) => {
                        json!({"input": id, "status": "ambiguous", "candidates": keys.iter().map(|&id|db.gene(id)).collect::<Vec<_>>()})
                    }
                    Mapping::Unmapped => {
                        json!({"input": id, "status": "unmapped", "candidates": []})
                    }
                })
                .collect();
            print_json(&json!({"species": db.species(), "input_namespace": ns, "mappings": mapped}))
        }
        Command::Universe { query, universe } => {
            let db = Database::open_access(&query.db, &rt.db_access)?;
            let universe = GeneUniverse::new(&db, genes(&db, namespace(&query, &db), &universe)?)?;
            print_json(&json!({"species": db.species(), "genes": names(&db, universe.genes())}))
        }
        Command::Lookup {
            db,
            collection,
            term,
        } => {
            let db = Database::open_selective(db, &rt.db_access, "terms")?;
            let sets: Vec<_> = db
                .sets()
                .iter()
                .filter(|set| {
                    collection
                        .as_ref()
                        .is_none_or(|c| set.collection.as_str() == c)
                        && term.as_ref().is_none_or(|id| set.id.as_str() == id)
                })
                .map(|set| {
                    json!({
                        "collection": set.collection, "id": set.id, "name": set.name,
                        "description": set.description, "members": set.original_size,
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
            let db = Database::open_selective(db, &rt.db_access, "members")?;
            let set = search_set(db.sets(), &collection, &term)?;
            print_json(
                &json!({"collection": collection, "id": term, "genes":set.members.iter().map(|&id|db.gene(id)).collect::<Vec<_>>()}),
            )
        }
        Command::Ancestors { db, term } => ontology_query(&db, &term, true, rt),
        Command::Descendants { db, term } => ontology_query(&db, &term, false, rt),
        Command::Overlap {
            db,
            collection,
            left,
            right,
        } => {
            let db = Database::open_selective(db, &rt.db_access, "members")?;
            let a = search_set(db.sets(), &collection, &left)?;
            let b = search_set(db.sets(), &collection, &right)?;
            let jaccard = interpretation::jaccard(&a.members, &b.members);
            let shared: Vec<_> = a
                .members
                .iter()
                .copied()
                .filter(|id| b.members.binary_search(id).is_ok())
                .collect();
            print_json(&json!({
                "collection": collection, "left": left, "right": right,
                "jaccard": jaccard, "shared_genes":shared.iter().map(|&id|db.gene(id)).collect::<Vec<_>>(),
            }))
        }
        Command::SemanticSimilarity { db, left, right } => {
            let db = Database::open_selective(db, &rt.db_access, "ontology")?;
            let graph = db
                .ontology()?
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
            evidence(args, EvidenceArtifact::Themes(method), rt)
        }
        Command::Interpret(args) => evidence(args, EvidenceArtifact::Text, rt),
        Command::Network(args) => evidence(args, EvidenceArtifact::Graph, rt),
        Command::Report(args) => evidence(args, EvidenceArtifact::Html, rt),
        Command::Plot { evidence: args, .. } => evidence(args, EvidenceArtifact::Svg, rt),
        Command::LeadingEdge { input } => leading_edge(&input),
        Command::Ora {
            analysis,
            options,
            genes,
        } => checked_ora(&analysis, &options, &genes, rt),
        Command::ValidateBundle(source) => bundle_cli::validate(source, rt),
        Command::Run(args) => bundle_cli::run(*args, rt),
        Command::Compare(args) => compare::run(*args, rt),
        Command::Gsea(args) => run_gsea(args, None, rt),
        Command::GseaSimple(args) => run_gsea(args, Some(GseaMethod::Simple), rt),
        Command::GseaMultilevel(args) => run_gsea(args, Some(GseaMethod::Multilevel), rt),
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
                "inference": "independent pilot and fixed-level SMC or stratified narrow-tail replicates",
            }),
            ExplainedMethod::Database => json!({
                "format": "KENRCH02", "identity": "single taxon, explicit namespaces, exact identifiers",
                "integrity": "structural and per-section SHA-256",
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

fn ontology_query(db: &Path, term: &str, ancestors: bool, rt: &Runtime) -> Result<()> {
    let db = Database::open_selective(db, &rt.db_access, "ontology")?;
    let ontology = db
        .ontology()?
        .ok_or_else(|| Error::Invalid("database has no GO ontology".into()))?;
    let traversal = knowledge::Propagation::IsAAndPartOf;
    if ancestors {
        print_json(&ontology.ancestors(term, traversal)?)
    } else {
        print_json(&ontology.descendants(term, traversal)?)
    }
}
