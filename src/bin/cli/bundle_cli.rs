use super::*;
use kira_enrichment::bundle::{self, Comparison, Direction, Results, Selection};
use std::time::Instant;

#[derive(Args)]
pub(super) struct Source {
    /// Root containing manifest.json in schema kira.scg.enrichment/1.
    #[arg(long)]
    bundle: PathBuf,
    #[arg(long)]
    db: PathBuf,
    /// Audit every upstream adjustment in addition to identity and eligibility checks.
    #[arg(long)]
    strict_universe: bool,
}
pub(super) fn validate(source: Source, rt: &Runtime) -> Result<()> {
    let exec = rt.execution()?;
    let db = Database::open_budgeted(&source.db, &rt.db_access, exec.available_bytes())?;
    db.validate()?;
    print_json(&bundle::validate_with_execution(
        &source.bundle,
        &db,
        source.strict_universe,
        &exec,
    )?)
}

#[derive(Args)]
pub(super) struct Run {
    #[command(flatten)]
    source: Source,
    /// Fresh result directory, published atomically.
    #[arg(long)]
    out: PathBuf,
    #[arg(long,default_value="ora",value_parser=["ora","gsea","both"])]
    method: String,
    /// Select a stable contrast ID. Repeat for multiple contrasts.
    #[arg(long)]
    contrast: Vec<String>,
    /// Required for ORA. Inclusive SCG adjusted gene probability.
    #[arg(long)]
    max_marker_padj: Option<f64>,
    #[arg(long)]
    min_abs_log2fc: Option<f64>,
    #[arg(long,value_parser=["both","up","down","split"])]
    direction: Option<String>,
    /// Count and skip missing evidence required by the ORA filters.
    #[arg(long)]
    exclude_undefined: bool,
    #[arg(long, value_enum)]
    alternative: Option<Tail>,
    #[arg(long, value_enum)]
    adjust_scope: Option<OraScope>,
    #[arg(long)]
    similarity_threshold: Option<f64>,
    #[arg(long, value_enum, default_value = "per-group")]
    scope: CompareScope,
    #[arg(long, default_value = "bh")]
    adjust: Adjustment,
    #[arg(long, default_value_t = 0.05)]
    fdr: f64,
    /// Minimum projected size. Defaults to 1 for ORA and 15 for GSEA.
    #[arg(long)]
    min_size: Option<usize>,
    #[arg(long, default_value_t = 500)]
    max_size: usize,
    #[arg(long, value_delimiter = ',')]
    collections: Vec<String>,
    #[arg(long, default_value_t = 1)]
    threads: usize,
    /// Simple by default. Multilevel inference is experimental.
    #[arg(long, value_enum)]
    gsea_method: Option<GseaMethod>,
    #[arg(long, value_enum)]
    score: Option<ScoreType>,
    #[arg(long)]
    seed: Option<u64>,
    #[arg(long)]
    permutations: Option<usize>,
    #[arg(long)]
    weight: Option<f64>,
    #[arg(long)]
    multilevel_particles: Option<usize>,
    #[arg(long)]
    multilevel_replicates: Option<usize>,
    #[arg(long)]
    multilevel_max_evaluations: Option<usize>,
}
fn bad(s: &str) -> Error {
    Error::Invalid(s.into())
}

impl Run {
    fn options(&self, rt: &Runtime) -> Result<bundle::Options> {
        check_cutoff(self.fdr)?;
        check_cutoff(self.similarity_threshold.unwrap_or(0.7))?;
        let global = matches!(self.scope, CompareScope::Global);
        let ora = if self.method == "gsea" {
            if self.direction.is_some()
                || self.max_marker_padj.is_some()
                || self.min_abs_log2fc.is_some()
                || self.exclude_undefined
                || self.alternative.is_some()
                || self.adjust_scope.is_some()
                || self.similarity_threshold.is_some()
            {
                return Err(bad("ORA options require --method ora or both"));
            }
            None
        } else {
            let max_marker_padj = self
                .max_marker_padj
                .ok_or_else(|| bad("ORA requires --max-marker-padj"))?;
            check_cutoff(max_marker_padj)?;
            let direction = match self.direction.as_deref() {
                Some("up") => Direction::Up,
                Some("down") => Direction::Down,
                Some("split") => Direction::Split,
                _ => Direction::Both,
            };
            let selection = Selection {
                max_marker_padj,
                min_abs_log2fc: self.min_abs_log2fc,
                direction,
                exclude_undefined: self.exclude_undefined,
            };
            Some((
                selection,
                OraOptions {
                    min_size: self.min_size.unwrap_or(1),
                    max_size: self.max_size,
                    collections: self.collections.clone(),
                    adjustment: self.adjust,
                    per_collection: matches!(self.adjust_scope, Some(OraScope::PerCollection)),
                    alternative: match self.alternative.unwrap_or(Tail::Greater) {
                        Tail::Greater => Alternative::Greater,
                        Tail::Less => Alternative::Less,
                        Tail::TwoSided => Alternative::TwoSided,
                    },
                },
            ))
        };
        let mut ml = gsea::MultilevelOptions::default();
        if !matches!(self.gsea_method, Some(GseaMethod::Multilevel))
            && [
                self.multilevel_particles,
                self.multilevel_replicates,
                self.multilevel_max_evaluations,
            ]
            .iter()
            .any(Option::is_some)
        {
            return Err(bad("multilevel options require --gsea-method multilevel"));
        }
        ml.particles = self.multilevel_particles.unwrap_or(ml.particles);
        ml.replicates = self.multilevel_replicates.unwrap_or(ml.replicates);
        ml.max_evaluations = self
            .multilevel_max_evaluations
            .unwrap_or(ml.max_evaluations);
        let gsea = if self.method == "ora" {
            if self.gsea_method.is_some()
                || self.score.is_some()
                || self.seed.is_some()
                || self.weight.is_some()
                || self.permutations.is_some()
            {
                return Err(bad("GSEA options require --method gsea or both"));
            }
            None
        } else {
            Some(gsea::GseaOptions {
                min_size: self.min_size.unwrap_or(15),
                max_size: self.max_size,
                threads: self.threads,
                collections: self.collections.clone(),
                adjustment: self.adjust,
                seed: self.seed.unwrap_or(42),
                weight: self.weight.unwrap_or(1.),
                permutations: self.permutations.unwrap_or(1000),
                method: match self.gsea_method.unwrap_or(GseaMethod::Simple) {
                    GseaMethod::Simple => gsea::GseaMethod::Simple,
                    GseaMethod::Multilevel => gsea::GseaMethod::Multilevel,
                },
                score_type: match self.score.unwrap_or(ScoreType::Standard) {
                    ScoreType::Standard => gsea::ScoreType::Standard,
                    ScoreType::Positive => gsea::ScoreType::Positive,
                    ScoreType::Negative => gsea::ScoreType::Negative,
                },
                multilevel: ml,
                max_workspace_bytes: rt
                    .memory_limit
                    .checked_mul(1024 * 1024)
                    .ok_or_else(|| bad("memory limit overflow"))?,
            })
        };
        Ok(bundle::Options {
            ora,
            gsea,
            ora_threads: self.threads,
            global,
            strict_universe: self.source.strict_universe,
            contrasts: self.contrast.clone(),
        })
    }
}

fn write_ids(path: &Path, db: &MappedDatabase, ids: &[GeneId]) -> Result<()> {
    let mut w = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(file_writer(path)?);
    w.write_record(["gene_id"])
        .map_err(|e| input::csv_error(path, e))?;
    for &id in ids {
        w.write_record([db.gene(id).unwrap()])
            .map_err(|e| input::csv_error(path, e))?;
    }
    w.flush()?;
    Ok(())
}
struct Output<'a> {
    root: &'a Path,
    db: &'a MappedDatabase,
    args: &'a Run,
    grouped: csv::Writer<BufWriter<fs::File>>,
    occurrence: OccurrenceIndex,
    rt: &'a Runtime,
    index: Vec<Value>,
}
impl Output<'_> {
    fn comparison(&mut self, mut c: Comparison<'_>) -> Result<()> {
        let db = self.db;
        let m = &c.metadata;
        let id = m["id"].as_str().unwrap();
        let dir = c.direction;
        let fdr = self.args.fdr;
        let method = match &c.results {
            Results::Ora(_) => "ora",
            Results::Gsea(_) => "gsea",
        };
        let relative = format!("contrasts/{id}/{method}/{dir}");
        let out = self.root.join(&relative);
        fs::create_dir_all(&out)?;
        let universe = out.join("effective_universe.tsv");
        write_ids(&universe, db, &c.universe)?;
        let mut summary = json!({
            "contrast": id, "group": m["group"], "reference": m["reference"],
            "direction": dir, "method": method, "path": relative,
            "universe_size": c.universe.len(), "universe_sha256": input::digest(&universe)?,
            "threads_requested": self.args.threads, "threads_used": c.threads_used,
            "analysis_seconds": c.seconds, "unavailable_reason": c.unavailable,
            "family_size": c.family_size,
        });
        let mut significant_count = 0;
        let mut unresolved = 0;
        let mut record = |collection: &str,
                          term: &str,
                          raw: Option<f64>,
                          log: Option<f64>,
                          status: &str|
         -> Result<()> {
            let hit = fdr > 0. && log.is_some_and(|v| v <= fdr.ln());
            unresolved += usize::from(log.is_none());
            if hit {
                significant_count += 1;
                let key = ordinal(db, collection, term)?
                    + if method == "ora" { db.sets().len() } else { 0 };
                self.occurrence.push(key, self.index.len())?;
            }
            self.grouped
                .serialize((id, dir, method, collection, term, raw, log, hit, status))
                .map_err(|e| input::csv_error(&self.root.join("pathway_by_group.tsv"), e))?;
            Ok(())
        };
        let tested = match &mut c.results {
            Results::Ora(result) => {
                write_ids(&out.join("foreground.tsv"), db, &c.foreground)?;
                summary["foreground_size"] = json!(c.foreground.len());
                summary["exclusions"] = json!(c.excluded);
                for row in result.iter_mut() {
                    if !self.rt.keep(significant(row, fdr)) {
                        row.genes = Vec::new();
                        row.evidence_omitted = true;
                    }
                    record(
                        row.collection,
                        row.id,
                        Some(row.log_p),
                        Some(row.log_adjusted_p),
                        "defined",
                    )?;
                }
                let group = GroupView {
                    group: id,
                    reference: &m["reference"].to_string(),
                    direction: dir,
                    rows: result,
                };
                write_ora_evidence(
                    &out,
                    db,
                    group,
                    fdr,
                    self.args.similarity_threshold.unwrap_or(0.7),
                )?;
                result.len()
            }
            Results::Gsea(result) => {
                for row in result.iter_mut() {
                    omit_edges(row, self.rt, fdr);
                    record(
                        &row.collection,
                        &row.id,
                        row.log_p_value,
                        row.log_adjusted_p,
                        &row.status.to_string(),
                    )?;
                }
                write_ranked_evidence(&out, db, result, fdr)?;
                summary["diagnostics"] = gsea_diagnostics(result.iter());
                result.len()
            }
        };
        let significant = significant_count;
        let status = if c.unavailable.is_some() {
            "unavailable"
        } else if method == "ora" && c.foreground.is_empty() {
            "empty_foreground"
        } else if tested == 0 {
            "no_eligible_terms"
        } else if unresolved == tested {
            "unresolved"
        } else if significant == 0 {
            "no_significant_terms"
        } else {
            "ok"
        };
        summary["status"] = json!(status);
        summary["tested_terms"] = json!(tested);
        summary["significant_terms"] = json!(significant);
        summary["unresolved_terms"] = json!(unresolved);
        write_json(&out.join("summary.json"), &summary)?;
        self.index.push(summary);
        Ok(())
    }
}

pub(super) fn run(args: Run, rt: &Runtime) -> Result<()> {
    let start = Instant::now();
    let options = args.options(rt)?;
    let exec = rt.execution_at(args.fdr)?;
    let source = &args.source;
    let db = Database::open_budgeted(&source.db, &rt.db_access, exec.available_bytes())?;
    db.validate()?;
    let guard = Publication::new(&args.out)?;
    let path = guard.join("pathway_by_group.tsv");
    let mut grouped = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(file_writer(&path)?);
    grouped
        .write_record([
            "contrast",
            "direction",
            "method",
            "collection",
            "term_id",
            "log_p",
            "log_adjusted_p",
            "significant",
            "status",
        ])
        .map_err(|e| input::csv_error(&path, e))?;
    let mut output = Output {
        root: &guard,
        db: &db,
        args: &args,
        grouped,
        index: vec![],
        occurrence: OccurrenceIndex::new(&exec, db.sets().len() * 2)?,
        rt,
    };
    let audit = bundle::execute_with_execution(&source.bundle, &db, &options, &exec, |c| {
        output.comparison(c)
    })?;
    output.grouped.flush()?;
    drop(output.grouped);
    write_occurrences(
        &guard.join("significant_pathway_occurrence.json"),
        &db,
        output.occurrence,
        |i| json!({"contrast":output.index[i]["contrast"],"direction":output.index[i]["direction"]}),
        true,
    )?;
    write_json(&guard.join("index.json"), &output.index)?;
    let mut info = provenance(
        &Query {
            db: source.db.clone(),
            id_type: Some(audit.manifest.gene_id_namespace.clone()),
        },
        &db,
        &[(
            "manifest",
            &source.bundle.join("manifest.json"),
            Some(&audit.manifest_sha256),
        )],
    )?;
    info["threads"] = json!(args.threads);
    info["database_access"] = json!({"actual":db.access_mode(),"requested":rt.db_access,"fallback":db.access_fallback(),"mapped_bytes":db.mapped_bytes()});
    info["evidence_policy"] = json!(rt.evidence);
    let ora = options.ora.as_ref().map(|(s,o)|json!({
        "selection": s, "min_size": o.min_size, "alternative": format!("{:?}",o.alternative),
        "per_collection": o.per_collection, "similarity_threshold": args.similarity_threshold.unwrap_or(0.7)
    }));
    let gsea = options.gsea.as_ref().map(|o|json!({
        "method": format!("{:?}",o.method), "score":format!("{:?}",o.score_type),
        "min_size":o.min_size, "seed":o.seed, "permutations":o.permutations, "weight":o.weight,
        "screen_permutations": if o.method == gsea::GseaMethod::Multilevel {o.permutations} else {0},
        "screen_min_exceedances":gsea::SCREEN_MIN_EXCEEDANCES,
        "max_levels":o.multilevel.max_levels, "moves":o.multilevel.moves,
        "particles":o.multilevel.particles, "replicates":o.multilevel.replicates,
        "max_evaluations":o.multilevel.max_evaluations, "workspace_limit_bytes":o.max_workspace_bytes,
        "workspace_excludes":["database","ranking","retained results"]
    }));
    info["analysis"] = json!({
        "method": args.method, "contrasts": args.contrast, "adjust":format!("{:?}",args.adjust),
        "fdr":args.fdr, "collections":args.collections, "max_size":args.max_size,
        "testing_family":if options.global{"global within method"}else{"per method, contrast and direction"},
        "ora":ora, "gsea":gsea
    });
    info["validation"] = json!(audit);
    info["comparisons"] = json!(output.index);
    info["warnings"] = json!([
        "Cell-level enrichment is exploratory. Occurrence does not test differences between groups."
    ]);
    info["elapsed_seconds"] = json!(start.elapsed().as_secs_f64());
    write_provenance(&guard, "scg_enrichment", &info)?;
    let unavailable = output
        .index
        .iter()
        .filter(|g| g["status"] == "unavailable")
        .count();
    write_json(
        &guard.join("summary.json"),
        &json!({"comparisons":output.index.len(),"unavailable":unavailable,"index":"index.json","status":if unavailable==output.index.len(){"unavailable"}else{"complete"}}),
    )?;
    rt.profile(json!({"schema":"kira.performance/1","storage":info["database_access"],"execution":exec.profile(),"elapsed_seconds":start.elapsed().as_secs_f64(),"evidence":rt.evidence,"workers":output.index.iter().filter_map(|v|v["threads_used"].as_u64()).max()}))?;
    guard.publish()
}
