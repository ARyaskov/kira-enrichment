//! Process one comparison at a time. Global families retain only sortable
//! probabilities and a bounded replay stream. No estimator is called twice.
use super::*;
use kira_enrichment::execution::AdjustedFamily;
use runtime::AnalysisRun;

fn next_log(family: &mut AdjustedFamily) -> Result<f64> {
    family
        .next_log()?
        .ok_or_else(|| Error::Invalid("incomplete adjusted family".into()))
}

struct Output<'a> {
    db: &'a MappedDatabase,
    destination: Option<Publication>,
    data: Box<dyn Write>,
    table: Option<Table>,
    hits: Option<Table>,
    occurrences: Option<OccurrenceIndex>,
    fdr: f64,
    summary: Value,
}

impl<'a> Output<'a> {
    fn new(args: &CompareArgs, run: &'a AnalysisRun<'_>, ranked: bool) -> Result<Self> {
        let destination = args.out.as_deref().map(Publication::new).transpose()?;
        let mut result = Self {
            db: &run.db,
            data: Box::new(io::sink()),
            table: None,
            hits: None,
            occurrences: None,
            fdr: args.options.fdr,
            summary: if ranked {
                gsea_diagnostics([])
            } else {
                json!({})
            },
            destination,
        };
        if let Some(out) = &result.destination {
            result.data = Box::new(file_writer(&out.join("results.json"))?);
            let path = out.join("pathway_by_group.tsv");
            if ranked {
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
                        "inference_route",
                        "computation_outcome",
                        "uncertainty_reliability",
                        "adjusted_probability_underflow",
                    ])
                    .map_err(|e| input::csv_error(&path, e))?;
                result.table = Some(writer);
            } else {
                result.table = Some(ora_header(&path)?);
                result.hits = Some(ora_header(&out.join("significant_terms.tsv"))?);
                result.occurrences = Some(OccurrenceIndex::new(&run.exec, run.db.sets().len())?);
            }
        } else {
            result.data = Box::new(BufWriter::new(io::stdout()));
            result.data.write_all(b"{\"groups\":")?;
        }
        result.data.write_all(b"[")?;
        Ok(result)
    }
    fn begin(&mut self, index: usize, name: &str, ranked: bool) -> Result<()> {
        if index > 0 {
            self.data.write_all(b",")?;
        }
        self.data.write_all(b"{\"group\":")?;
        serde_json::to_writer(&mut self.data, name)?;
        if !ranked {
            self.data
                .write_all(b",\"reference\":\"\",\"direction\":\"\"")?;
        }
        self.data.write_all(b",\"results\":")?;
        Ok(())
    }
    fn ora(&mut self, index: usize, name: &str, rows: &[OraResult<'_>]) -> Result<()> {
        self.begin(index, name, false)?;
        let db = self.db;
        write_array(&mut self.data, rows.iter().map(|row| Ok(ora_row(db, row))))?;
        self.data.write_all(b"}")?;
        if let (Some(table), Some(hits), Some(occ)) =
            (&mut self.table, &mut self.hits, &mut self.occurrences)
        {
            let views = [GroupView {
                group: name,
                reference: "",
                direction: "",
                rows,
            }];
            append_ora(table, Path::new("pathway_by_group.tsv"), db, &views, None)?;
            append_ora(
                hits,
                Path::new("significant_terms.tsv"),
                db,
                &views,
                Some(self.fdr),
            )?;
            for row in rows.iter().filter(|row| significant(row, self.fdr)) {
                occ.push(ordinal(db, row.collection, row.id)?, index)?;
            }
        }
        Ok(())
    }
    fn ranked(&mut self, index: usize, name: &str, rows: &[gsea::GseaResult]) -> Result<()> {
        self.begin(index, name, true)?;
        let db = self.db;
        write_array(&mut self.data, rows.iter().map(|row| gsea_row(db, row)))?;
        self.data.write_all(b"}")?;
        let delta = gsea_diagnostics(rows);
        for (key, value) in delta.as_object().unwrap() {
            if let Some(items) = value.as_object() {
                for (name, count) in items {
                    self.summary[key][name] = json!(
                        self.summary[key][name].as_u64().unwrap_or(0) + count.as_u64().unwrap()
                    );
                }
            } else {
                self.summary[key] =
                    json!(self.summary[key].as_u64().unwrap() + value.as_u64().unwrap());
            }
        }
        if let Some(writer) = &mut self.table {
            for r in rows {
                let hit = self.fdr > 0. && r.log_adjusted_p.is_some_and(|p| p <= self.fdr.ln());
                writer
                    .serialize((
                        name,
                        &r.collection,
                        &r.id,
                        r.es,
                        r.nes,
                        r.log_p_value,
                        r.log_adjusted_p,
                        hit,
                        r.status.to_string(),
                        r.inference_route,
                        r.computation_outcome,
                        r.uncertainty_reliability,
                        r.adjusted_probability_underflow(),
                    ))
                    .map_err(|e| input::csv_error(Path::new("pathway_by_group.tsv"), e))?;
            }
        }
        Ok(())
    }
    fn finish(
        mut self,
        groups: &[ManifestGroup],
        info: &Value,
        ranked: bool,
    ) -> Result<Option<Publication>> {
        self.summary["groups"] = json!(groups.len());
        self.data.write_all(b"]")?;
        if let Some(out) = &self.destination {
            if let Some(occ) = self.occurrences.take() {
                write_occurrences(
                    &out.join("significant_pathway_occurrence.json"),
                    self.db,
                    occ,
                    |i| json!({"group":groups[i].name,"reference":"","direction":""}),
                    false,
                )?;
            }
            for writer in [&mut self.table, &mut self.hits].into_iter().flatten() {
                writer.flush()?;
            }
            write_provenance(
                out,
                if ranked {
                    "comparative_gsea"
                } else {
                    "comparative_enrichment"
                },
                info,
            )?;
            write_json(&out.join("summary.json"), &self.summary)?;
        } else {
            self.data.write_all(b",\"provenance\":")?;
            serde_json::to_writer(&mut self.data, info)?;
            if ranked {
                self.data.write_all(b",\"summary\":")?;
                serde_json::to_writer(&mut self.data, &self.summary)?;
            }
            self.data.write_all(b"}\n")?;
        }
        self.data.flush()?;
        Ok(self.destination)
    }
}

pub(super) fn run(args: CompareArgs, rt: &Runtime) -> Result<()> {
    args.options.check()?;
    let global = matches!(args.scope, CompareScope::Global);
    let ranked = !matches!(args.method, CompareMethod::Ora);
    if !ranked && (args.seed.is_some() || args.permutations.is_some() || args.weight.is_some()) {
        return Err(Error::Invalid(
            "seed, permutations and weight apply only to ranked comparisons".into(),
        ));
    }
    if ranked
        && (matches!(args.options.adjust_scope, OraScope::PerCollection)
            || !matches!(args.options.alternative, Tail::Greater))
    {
        return Err(Error::Invalid(
            "ranked comparison uses joint families and standard signed GSEA scores".into(),
        ));
    }
    if global && matches!(args.options.adjust_scope, OraScope::PerCollection) {
        return Err(Error::Invalid(
            "global comparison cannot use per-collection adjustment".into(),
        ));
    }
    let run = rt.open(&args.query.db)?;
    let db = &run.db;
    let ns = namespace(&args.query, db);
    let signal = if ranked { "ranking" } else { "genes" };
    let manifest = read_manifest(&args.manifest, signal, &run.exec)?;
    let groups = manifest.rows;
    let mut info = provenance(
        &args.query,
        db,
        &[("manifest", &args.manifest, manifest.sha256.as_deref())],
    )?;
    run.annotate(&mut info);
    let mut output = Output::new(&args, &run, ranked)?;
    let mut family = global
        .then(|| AdjustmentFamily::new(&run.exec, args.options.adjust))
        .transpose()?;
    let mut audit = BTreeMap::new();
    let mut workers = BTreeMap::new();
    let mut gsea_opts = gsea::GseaOptions {
        method: if matches!(args.method, CompareMethod::GseaMultilevel) {
            gsea::GseaMethod::Multilevel
        } else {
            gsea::GseaMethod::Simple
        },
        min_size: args.options.min_size,
        max_size: args.options.max_size,
        collections: args.options.collections.clone(),
        adjustment: if global {
            Adjustment::None
        } else {
            args.options.adjust
        },
        threads: args.options.threads,
        seed: args.seed.unwrap_or(42),
        weight: args.weight.unwrap_or(1.),
        permutations: args.permutations.unwrap_or(1000),
        ..Default::default()
    };
    let ora_opts = args.options.options();
    let mut ora = if global && !ranked {
        Some(Spool::<Vec<OraRecord>>::new(&run.exec)?)
    } else {
        None
    };
    let mut gsea = if global && ranked {
        Some(Spool::<Vec<gsea::GseaResult>>::new(&run.exec)?)
    } else {
        None
    };
    let cache_limit = if ranked {
        0
    } else {
        run.exec.available_bytes() / 8
    };
    let _cache = run.exec.reserve("projection cache", cache_limit)?;
    let mut cache = OraProjectionCache::new(cache_limit);
    let mut prior = None;
    let mut workspace = kira_enrichment::OraWorkspace::default();
    let mut stats = Diagnostics::default();
    for (i, g) in groups.iter().enumerate() {
        // Consecutive references to one pathname use the same input
        // snapshot. Other paths go through exact sorted projection keys.
        if !matches!(&prior,Some((old,_,_,_)) if *old==&g.universe) {
            drop(prior.take());
            let bg = load_genes(&run, ns, &g.universe)?;
            prior = Some((
                &g.universe,
                GeneUniverse::new(db, bg.rows)?,
                bg.sha256,
                bg.allocation,
            ));
        }
        let (_, universe, background_hash, _) = prior.as_ref().unwrap();
        let mut record = |hash: &Option<String>| {
            audit.insert(
                &g.name,
                json!({
                    signal: {"path": g.signal, "sha256": hash},
                    "universe": {"path": g.universe, "sha256": background_hash},
                }),
            );
        };
        if ranked {
            let ranks = load_ranking(&run, ns, &g.signal)?;
            record(&ranks.sha256);
            let ranking = ranks.rows;
            let _reservation = run.ranked_reservation(&gsea_opts, ranking.len())?;
            gsea_opts.max_workspace_bytes = run.exec.available_bytes();
            let (rows, p) = gsea::gsea_profiled(
                db,
                &ranking,
                universe.genes(),
                &gsea_opts,
                gsea::Projection::Auto,
                rt.edges(global, args.options.fdr),
            )?;
            drop(run.exec.reserve(
                "GSEA scratch",
                p.projection_scratch_bytes.max(p.worker_scratch_bytes),
            )?);
            workers.insert(&g.name, p.workers);
            stats.postings_scanned += p.postings_scanned;
            stats.eligible_terms += p.eligible_terms;
            stats.inference_seconds += p.inference_seconds;
            stats.projection_seconds += p.projection_seconds;
            if let (Some(f), Some(spool)) = (&mut family, &mut gsea) {
                for row in &rows {
                    f.push(row.log_p_value.unwrap_or(0.))?;
                }
                spool.push(&rows)?;
            } else {
                output.ranked(i, &g.name, &rows)?;
            }
        } else {
            let loaded = load_genes(&run, ns, &g.signal)?;
            record(&loaded.sha256);
            let fg = loaded.rows;
            let start = Instant::now();
            let plan = cache.get(universe, &ora_opts)?;
            stats.projection_seconds += start.elapsed().as_secs_f64();
            let opts = rt.ora(
                args.options.threads,
                run.exec.available_bytes() + db.resident_bytes(),
                global,
                args.options.fdr,
            );
            let (rows, p) = plan.analyze_reusing(
                &fg,
                &ora_opts,
                &opts,
                kira_enrichment::OraCounting::Auto,
                &mut workspace,
            )?;
            let _work = run.exec.reserve(
                "ORA query",
                p.estimated_peak_bytes.saturating_sub(db.resident_bytes()),
            )?;
            workers.insert(&g.name, p.workers);
            stats.eligible_terms += p.eligible_terms;
            stats.postings_scanned += p.postings_scanned;
            stats.bitmap_terms += p.bitmap_terms;
            stats.sorted_terms += p.sorted_terms;
            stats.counting_seconds += p.counting_seconds;
            stats.fisher_seconds += p.fisher_seconds;
            stats.evidence_seconds += p.evidence_seconds;
            if let (Some(f), Some(spool)) = (&mut family, &mut ora) {
                for r in &rows {
                    f.push(r.log_p)?;
                }
                spool.push(
                    &rows
                        .into_iter()
                        .map(OraRecord::from_row)
                        .collect::<Vec<_>>(),
                )?;
            } else {
                output.ora(i, &g.name, &rows)?;
            }
        }
    }
    let cache_stats = cache.profile();
    drop(cache);
    drop(_cache);
    drop(prior);
    if let Some(family) = family {
        let start = Instant::now();
        let mut family = family.finish()?;
        stats.adjustment_seconds = start.elapsed().as_secs_f64();
        if let Some(spool) = ora {
            let mut replay = spool.finish()?;
            for (i, g) in groups.iter().enumerate() {
                let records = replay
                    .next_record()?
                    .ok_or_else(|| Error::Invalid("missing ORA group".into()))?;
                let mut rows = Vec::with_capacity(records.len());
                for r in records {
                    let mut row = r.into_row(db)?;
                    row.family_size = family.len();
                    row.log_adjusted_p = next_log(&mut family)?;
                    row.adjusted_p = row.log_adjusted_p.exp();
                    if !rt.keep(significant(&row, args.options.fdr)) {
                        row.genes = Vec::new();
                        row.evidence_omitted = true;
                    }
                    rows.push(row);
                }
                rows.sort_by(|a, b| {
                    a.log_adjusted_p
                        .total_cmp(&b.log_adjusted_p)
                        .then(a.log_p.total_cmp(&b.log_p))
                        .then((a.collection, a.id).cmp(&(b.collection, b.id)))
                });
                output.ora(i, &g.name, &rows)?;
            }
        }
        if let Some(spool) = gsea {
            let mut replay = spool.finish()?;
            for (i, g) in groups.iter().enumerate() {
                let mut rows = replay
                    .next_record()?
                    .ok_or_else(|| Error::Invalid("missing GSEA group".into()))?;
                for row in &mut rows {
                    let log = next_log(&mut family)?;
                    row.log_adjusted_p = row.log_p_value.map(|_| log);
                    row.adjusted_p = row.log_adjusted_p.map(f64::exp).filter(|&p| p > 0.);
                    omit_edges(row, rt, args.options.fdr);
                }
                output.ranked(i, &g.name, &rows)?;
            }
        }
        if family.next_log()?.is_some() {
            return Err(Error::Invalid("unconsumed adjustment records".into()));
        }
    }
    info["threads"] = json!(args.options.threads);
    info["group_inputs"] = json!(audit);
    info["analysis"] = if ranked {
        json!({
            "method":format!("{:?}",gsea_opts.method),"requested_threads":args.options.threads,
            "adjustment":format!("{:?}",args.options.adjust),"adjustment_scope":if global{"global"}else{"per-group"},
            "testing_family":"projected eligible term and group pairs, retaining unresolved hypotheses",
            "min_size":gsea_opts.min_size,"max_size":gsea_opts.max_size,"collections":gsea_opts.collections,
            "weight":gsea_opts.weight,"permutations":gsea_opts.permutations,"seed":gsea_opts.seed,"fdr":args.options.fdr,
            "inference_score_order":if gsea_opts.weight==0.0{"integer-scaled running-sum order"}else{"weighted ES rounded to 2^-42"}
        })
    } else {
        ora_metadata(&args.options)
    };
    if global {
        info["analysis"]["adjustment_scope"] = json!("global");
    }
    info["analysis"]["actual_threads_by_group"] = json!(workers);
    let publication = output.finish(&groups, &info, ranked)?;
    run.report(json!({"groups":groups.len(),"workers":workers.values().max(),"projection_cache":cache_stats,"totals":stats}))?;
    if let Some(dir) = publication {
        dir.publish()?;
    }
    Ok(())
}

#[derive(Default, Serialize)]
struct Diagnostics {
    eligible_terms: usize,
    postings_scanned: usize,
    bitmap_terms: usize,
    sorted_terms: usize,
    projection_seconds: f64,
    counting_seconds: f64,
    fisher_seconds: f64,
    evidence_seconds: f64,
    inference_seconds: f64,
    adjustment_seconds: f64,
}
