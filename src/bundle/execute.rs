use super::*;
use crate::{
    GeneUniverse, OraEvidence, OraExecution, OraOptions, OraProjectionCache, OraResult,
    execution::{EvidencePolicy, Execution, ExecutionOptions},
    gsea::{self, GseaOptions, GseaResult},
};
use std::time::Instant;

#[derive(Clone, Copy, PartialEq, Eq, Serialize, Debug)]
#[serde(rename_all = "snake_case")]
pub enum Direction {
    Up,
    Down,
    Both,
    Split,
}
#[derive(Clone, Copy, Serialize)]
pub struct Selection {
    pub max_marker_padj: f64,
    pub min_abs_log2fc: Option<f64>,
    pub direction: Direction,
    pub exclude_undefined: bool,
}
pub struct Options {
    pub ora: Option<(Selection, OraOptions)>,
    pub gsea: Option<GseaOptions>,
    pub ora_threads: usize,
    pub global: bool,
    pub strict_universe: bool,
    pub contrasts: Vec<String>,
}

pub enum Results<'a> {
    Ora(Vec<OraResult<'a>>),
    Gsea(Vec<GseaResult>),
}
pub struct Comparison<'a> {
    pub metadata: Value,
    pub direction: &'static str,
    pub unavailable: Option<String>,
    pub universe: Vec<GeneId>,
    pub foreground: Vec<GeneId>,
    pub excluded: BTreeMap<&'static str, usize>,
    pub threads_used: usize,
    pub seconds: f64,
    pub family_size: usize,
    pub results: Results<'a>,
}
impl Selection {
    fn select(
        self,
        genes: &[Candidate],
        direction: &str,
    ) -> Result<(Vec<GeneId>, BTreeMap<&'static str, usize>)> {
        let needs_effect = direction != "both" || self.min_abs_log2fc.is_some();
        require(
            !needs_effect || genes.is_empty() || genes.iter().any(|g| g.effect.is_some()),
            "requested effect filter needs log2_fold_change evidence",
        )?;
        require(
            genes.is_empty() || genes.iter().any(|g| g.adjusted.is_some()),
            "no adjusted marker probabilities available",
        )?;
        let mut foreground = vec![];
        let mut excluded = BTreeMap::new();
        for g in genes {
            let reason = if g.adjusted.is_none() {
                Some("missing_adjusted_p")
            } else if needs_effect && g.effect.is_none() {
                Some("missing_log2_fold_change")
            } else if g
                .adjusted
                .is_some_and(|log| log > self.max_marker_padj.ln())
            {
                Some("above_max_marker_padj")
            } else if self
                .min_abs_log2fc
                .is_some_and(|min| g.effect.unwrap().abs() < min)
            {
                Some("below_min_abs_log2fc")
            } else if (direction == "up" && g.effect.unwrap() <= 0.)
                || (direction == "down" && g.effect.unwrap() >= 0.)
            {
                Some("direction")
            } else {
                None
            };
            if let Some(reason) = reason {
                if reason.starts_with("missing_") && !self.exclude_undefined {
                    return Err(invalid(format!(
                        "{reason} for gene key {}, use --exclude-undefined to exclude",
                        g.id
                    )));
                }
                *excluded.entry(reason).or_default() += 1;
            } else {
                foreground.push(g.id);
            }
        }
        foreground.sort_unstable();
        Ok((foreground, excluded))
    }
}

impl Options {
    fn check(&self, db: &Database<impl AsRef<[GeneId]>>) -> Result<()> {
        require(
            self.ora.is_some() || self.gsea.is_some(),
            "select at least one method",
        )?;
        if let Some((s, o)) = &self.ora {
            require(
                (0.0..=1.).contains(&s.max_marker_padj)
                    && s.min_abs_log2fc.is_none_or(|v| v.is_finite() && v >= 0.),
                "invalid --max-marker-padj or --min-abs-log2fc",
            )?;
            require(
                (1..=64).contains(&self.ora_threads) && o.min_size > 0 && o.min_size <= o.max_size,
                "invalid ORA size or thread limit",
            )?;
            require(
                !(self.global && o.per_collection),
                "global and per-collection adjustment are incompatible",
            )?;
        }
        if let Some(o) = &self.gsea {
            gsea::validate_options(o)?;
        }
        for name in self
            .ora
            .iter()
            .flat_map(|(_, o)| &o.collections)
            .chain(self.gsea.iter().flat_map(|o| &o.collections))
        {
            if db.collection_range(name).is_empty() {
                return Err(invalid(format!("unknown collection {name}")));
            }
        }
        Ok(())
    }
}

/// Emit complete comparisons in manifest order. A sink must stage writes
/// until success. Uses default request-local resource limits.
pub fn execute<'db, M: AsRef<[GeneId]> + Send + Sync>(
    root: &Path,
    db: &'db Database<M>,
    options: &Options,
    emit: impl FnMut(Comparison<'db>) -> Result<()>,
) -> Result<Validation> {
    execute_with_execution(
        root,
        db,
        options,
        &Execution::new(&ExecutionOptions::default())?,
        emit,
    )
}

/// Stream local results and use bounded result replay for global adjustment.
pub fn execute_with_execution<'db, M: AsRef<[GeneId]> + Send + Sync>(
    root: &Path,
    db: &'db Database<M>,
    options: &Options,
    execution: &Execution,
    mut emit: impl FnMut(Comparison<'db>) -> Result<()>,
) -> Result<Validation> {
    options.check(db)?;
    db.validate()?;
    let resident = db.resident_bytes();
    let _database = execution.reserve("database resident index", resident)?;
    let cache_limit = ((execution.available_bytes() / 16).min(8 * 1024 * 1024))
        * usize::from(options.ora.is_some());
    let projection_budget = execution.reserve("projection cache", cache_limit)?;
    let mut cache = OraProjectionCache::new(cache_limit);
    let mut global = options
        .global
        .then(|| global::Global::new(execution, options))
        .transpose()?;
    let policy = execution.options().evidence;
    let cutoff = execution.options().significant_cutoff;
    let mut publish = |group| match &mut global {
        Some(global) => global.push(group),
        None => emit(group),
    };
    let report = walk(
        root,
        db,
        options.strict_universe,
        &options.contrasts,
        execution,
        |audit, genes, ranking| {
            let m = &audit.metadata;
            if let Some((selection, o)) = &options.ora {
                let start = Instant::now();
                require(
                    m["adjustment"] != "none",
                    "ORA requires adjusted marker probabilities",
                )?;
                let directions: &[&str] = match selection.direction {
                    Direction::Both => &["both"],
                    Direction::Up => &["up"],
                    Direction::Down => &["down"],
                    Direction::Split => &["up", "down"],
                };
                let mut ids: Vec<_> = genes.iter().map(|g| g.id).collect();
                ids.sort_unstable();
                let universe = if ids.is_empty() {
                    None
                } else {
                    Some(GeneUniverse::new(db, ids.clone())?)
                };
                let mut projection = None;
                let mut built_projection = false;
                for &direction in directions {
                    let (foreground, excluded) = selection.select(&genes, direction)?;
                    let (rows, threads_used) = match &universe {
                        Some(universe) if !foreground.is_empty() => {
                            if projection.is_none() {
                                let misses = cache.profile().misses;
                                projection = Some(cache.get(universe, o)?);
                                built_projection = cache.profile().misses != misses;
                            }
                            let ora_execution = OraExecution {
                                threads: options.ora_threads,
                                memory_limit_bytes: execution
                                    .available_bytes()
                                    .saturating_add(resident),
                                evidence: match policy {
                                    EvidencePolicy::None => OraEvidence::None,
                                    EvidencePolicy::Significant if !options.global => {
                                        OraEvidence::Significant
                                    }
                                    _ => OraEvidence::All,
                                },
                                significant_cutoff: cutoff,
                            };
                            let (rows, profile) = projection.as_ref().unwrap().analyze(
                                &foreground,
                                o,
                                &ora_execution,
                            )?;
                            execution.record_ora(&profile);
                            if built_projection {
                                execution.record_ora_projection(&profile);
                                built_projection = false;
                            }
                            (rows, profile.workers)
                        }
                        _ => (Vec::new(), 0),
                    };
                    publish(Comparison {
                        metadata: m.clone(),
                        direction,
                        unavailable: m["availability"]["ora"]["reason"]
                            .as_str()
                            .map(str::to_owned),
                        universe: ids.clone(),
                        foreground,
                        excluded,
                        threads_used,
                        seconds: start.elapsed().as_secs_f64(),
                        family_size: rows.len(),
                        results: Results::Ora(rows),
                    })?;
                }
            }
            if let Some(o) = &options.gsea {
                let start = Instant::now();
                let unavailable = m["availability"]["gsea"]["reason"]
                    .as_str()
                    .map(str::to_owned);
                let mut universe: Vec<_> = ranking.iter().map(|r| r.0).collect();
                universe.sort_unstable();
                let (rows, threads_used) = if unavailable.is_some() {
                    (Vec::new(), 0)
                } else {
                    let mut budgeted = o.clone();
                    budgeted.max_workspace_bytes = budgeted
                        .max_workspace_bytes
                        .min(execution.available_bytes());
                    let evidence = match policy {
                        EvidencePolicy::None => gsea::EdgePolicy::None,
                        EvidencePolicy::Significant if !options.global => {
                            gsea::EdgePolicy::Significant(cutoff)
                        }
                        _ => gsea::EdgePolicy::All,
                    };
                    let (rows, profile) = gsea::gsea_profiled(
                        db,
                        &ranking,
                        &universe,
                        &budgeted,
                        gsea::Projection::Auto,
                        evidence,
                    )?;
                    execution.record_gsea(&profile);
                    (rows, profile.workers)
                };
                publish(Comparison {
                    metadata: m.clone(),
                    direction: "signed",
                    unavailable,
                    universe,
                    foreground: vec![],
                    excluded: BTreeMap::new(),
                    threads_used,
                    seconds: start.elapsed().as_secs_f64(),
                    family_size: rows.len(),
                    results: Results::Gsea(rows),
                })?;
            }
            Ok(())
        },
    )?;
    let profile = cache.profile();
    execution.record_projection_cache(
        profile.hits,
        profile.misses,
        profile.evictions,
        profile.bytes,
    );
    drop(cache);
    drop(projection_budget);
    if let Some(global) = global {
        global.emit(db, |mut group| {
            if policy == EvidencePolicy::Significant {
                retain_significant_evidence(&mut group.results, cutoff);
            }
            emit(group)
        })?;
    }
    Ok(report)
}

fn retain_significant_evidence(results: &mut Results<'_>, cutoff: f64) {
    let significant = |log: f64| cutoff > 0.0 && log <= cutoff.ln();
    match results {
        Results::Ora(rows) => {
            for row in rows {
                if !significant(row.log_adjusted_p) {
                    row.genes.clear();
                    row.evidence_omitted = true;
                }
            }
        }
        Results::Gsea(rows) => {
            for row in rows {
                if !row.log_adjusted_p.is_some_and(significant) {
                    row.leading_edge.clear();
                    row.leading_edge_details.clear();
                    row.evidence_omitted = true;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn selection_preserves_boundaries_underflow_and_missing_effects() {
        let mut s = Selection {
            max_marker_padj: 0.,
            min_abs_log2fc: None,
            direction: Direction::Split,
            exclude_undefined: false,
        };
        let genes = [
            (Some(0.), Some(-900.)),
            (Some(1.), Some(f64::NEG_INFINITY)),
            (Some(-1.), Some(0.)),
            (None, None),
        ]
        .into_iter()
        .enumerate()
        .map(|(i, (effect, adjusted))| Candidate {
            id: i as u32,
            effect,
            adjusted,
        })
        .collect::<Vec<_>>();
        assert!(s.select(&genes, "up").is_err());
        s.exclude_undefined = true;
        let (fg, excluded) = s.select(&genes, "both").unwrap();
        assert_eq!(fg, [1]);
        assert_eq!(excluded["missing_adjusted_p"], 1);
        s.max_marker_padj = 1.;
        assert_eq!(s.select(&genes, "both").unwrap().0, [0, 1, 2]);
        assert_eq!(s.select(&genes, "up").unwrap().0, [1]);
        assert_eq!(s.select(&genes, "down").unwrap().0, [2]);
        s.min_abs_log2fc = Some(1.);
        assert_eq!(s.select(&genes, "both").unwrap().0, [1, 2]);
    }
}
