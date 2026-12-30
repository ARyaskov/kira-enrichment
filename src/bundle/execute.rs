use super::*;
use crate::{
    GeneUniverse, OraOptions, OraResult,
    gsea::{self, GseaOptions, GseaResult},
    ora_batch, stats,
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
            if !db.sets().iter().any(|s| &s.collection == name) {
                return Err(invalid(format!("unknown collection {name}")));
            }
        }
        Ok(())
    }
}

fn correct(groups: &mut [Comparison<'_>], options: &Options) -> Result<()> {
    let mut ora = vec![];
    let mut ranked = vec![];
    for group in groups.iter() {
        match &group.results {
            Results::Ora(rows) => ora.extend(rows.iter().map(|r| r.log_p)),
            Results::Gsea(rows) => ranked.extend(rows.iter().map(|r| r.log_p_value.unwrap_or(0.))),
        }
    }
    if let Some((_, o)) = &options.ora {
        stats::adjust(&mut ora, o.adjustment)?;
    }
    if let Some(o) = &options.gsea {
        stats::adjust(&mut ranked, o.adjustment)?;
    }
    let (mut i, mut j) = (0, 0);
    for group in groups {
        match &mut group.results {
            Results::Ora(rows) => {
                group.family_size = ora.len();
                for r in rows {
                    r.log_adjusted_p = ora[i];
                    r.adjusted_p = ora[i].exp();
                    r.family_size = ora.len();
                    i += 1;
                }
            }
            Results::Gsea(rows) => {
                group.family_size = ranked.len();
                for r in rows {
                    r.log_adjusted_p = r.log_p_value.map(|_| ranked[j]);
                    r.adjusted_p = r.log_adjusted_p.map(f64::exp);
                    j += 1;
                }
            }
        }
    }
    Ok(())
}

/// Emit complete comparisons in manifest order. A sink must stage writes until success.
/// Global adjustment delays emission and retains the selected results across contrasts.
pub fn execute<'db, M: AsRef<[GeneId]> + Sync>(
    root: &Path,
    db: &'db Database<M>,
    options: &Options,
    mut emit: impl FnMut(Comparison<'db>) -> Result<()>,
) -> Result<Validation> {
    options.check(db)?;
    let mut pending = vec![];
    let mut publish = |group| {
        if options.global {
            pending.push(group);
            Ok(())
        } else {
            emit(group)
        }
    };
    let report = walk(
        root,
        db,
        options.strict_universe,
        &options.contrasts,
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
                let mut groups = vec![];
                let mut ids: Vec<_> = genes.iter().map(|g| g.id).collect();
                ids.sort_unstable();
                for &direction in directions {
                    let (foreground, excluded) = selection.select(&genes, direction)?;
                    groups.push(Comparison {
                        metadata: m.clone(),
                        direction,
                        unavailable: m["availability"]["ora"]["reason"]
                            .as_str()
                            .map(str::to_owned),
                        universe: ids.clone(),
                        foreground,
                        excluded,
                        threads_used: 0,
                        seconds: 0.,
                        family_size: 0,
                        results: Results::Ora(vec![]),
                    });
                }
                if !ids.is_empty() {
                    let universe = GeneUniverse::new(db, ids)?;
                    let jobs: Vec<_> = groups
                        .iter()
                        .filter(|g| !g.foreground.is_empty())
                        .map(|g| (&universe, g.foreground.as_slice()))
                        .collect();
                    let workers = jobs.len().min(options.ora_threads);
                    let rows = ora_batch(&jobs, o, options.ora_threads)?;
                    for (group, rows) in groups
                        .iter_mut()
                        .filter(|g| !g.foreground.is_empty())
                        .zip(rows)
                    {
                        group.family_size = rows.len();
                        group.results = Results::Ora(rows);
                        group.threads_used = workers;
                    }
                }
                let seconds = start.elapsed().as_secs_f64();
                for mut g in groups {
                    g.seconds = seconds;
                    publish(g)?;
                }
            }
            if let Some(o) = &options.gsea {
                let start = Instant::now();
                let unavailable = m["availability"]["gsea"]["reason"]
                    .as_str()
                    .map(str::to_owned);
                let mut universe: Vec<_> = ranking.iter().map(|r| r.0).collect();
                universe.sort_unstable();
                let rows = if unavailable.is_some() {
                    vec![]
                } else {
                    gsea::gsea(db, &ranking, &universe, o)?
                };
                let count = rows
                    .iter()
                    .map(|r| r.effective_size)
                    .collect::<BTreeSet<_>>()
                    .len();
                let threads_used = count.min(o.threads);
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
    if options.global {
        correct(&mut pending, options)?;
        for group in pending {
            emit(group)?;
        }
    }
    Ok(report)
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
