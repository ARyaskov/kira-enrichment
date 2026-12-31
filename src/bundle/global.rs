//! Typed comparison replay and separate global correction families.
use super::{Comparison, Options, Results, invalid};
use crate::{
    Database, GeneId, Result,
    execution::{AdjustedFamily, AdjustmentFamily, Execution, OraRecord, Spool},
    gsea::GseaResult,
};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::{collections::BTreeMap, time::Instant};

#[derive(Serialize, Deserialize)]
enum StoredRows {
    Ora(Vec<OraRecord>),
    Gsea(Vec<GseaResult>),
}

#[derive(Serialize, Deserialize)]
struct Record {
    metadata: Value,
    direction: String,
    unavailable: Option<String>,
    universe: Vec<GeneId>,
    foreground: Vec<GeneId>,
    excluded: BTreeMap<String, usize>,
    threads_used: usize,
    seconds: f64,
    rows: StoredRows,
}

pub(super) struct Global {
    execution: Execution,
    spool: Spool<Record>,
    ora: Option<AdjustmentFamily>,
    gsea: Option<AdjustmentFamily>,
}

impl Global {
    pub(super) fn new(execution: &Execution, options: &Options) -> Result<Self> {
        Ok(Self {
            execution: execution.clone(),
            spool: Spool::new(execution)?,
            ora: options
                .ora
                .as_ref()
                .map(|(_, o)| AdjustmentFamily::new(execution, o.adjustment))
                .transpose()?,
            gsea: options
                .gsea
                .as_ref()
                .map(|o| AdjustmentFamily::new(execution, o.adjustment))
                .transpose()?,
        })
    }

    pub(super) fn push(&mut self, group: Comparison<'_>) -> Result<()> {
        let rows = match group.results {
            Results::Ora(rows) => {
                let family = self.ora.as_mut().expect("ORA family");
                for row in &rows {
                    family.push(row.log_p)?;
                }
                StoredRows::Ora(rows.into_iter().map(OraRecord::from_row).collect())
            }
            Results::Gsea(rows) => {
                let family = self.gsea.as_mut().expect("GSEA family");
                for row in &rows {
                    family.push(row.log_p_value.unwrap_or(0.))?;
                }
                StoredRows::Gsea(rows)
            }
        };
        self.spool.push(&Record {
            metadata: group.metadata,
            direction: group.direction.into(),
            unavailable: group.unavailable,
            universe: group.universe,
            foreground: group.foreground,
            excluded: group
                .excluded
                .into_iter()
                .map(|(key, count)| (key.to_owned(), count))
                .collect(),
            threads_used: group.threads_used,
            seconds: group.seconds,
            rows,
        })
    }

    pub(super) fn emit<'db, M: AsRef<[GeneId]>>(
        self,
        db: &'db Database<M>,
        mut emit: impl FnMut(Comparison<'db>) -> Result<()>,
    ) -> Result<()> {
        let start = Instant::now();
        let mut ora = self.ora.map(AdjustmentFamily::finish).transpose()?;
        let mut gsea = self.gsea.map(AdjustmentFamily::finish).transpose()?;
        self.execution
            .record_global_correction(start.elapsed().as_secs_f64());
        let mut replay = self.spool.finish()?;
        while let Some(record) = replay.next_record()? {
            emit(record.restore(db, &mut ora, &mut gsea)?)?;
        }
        for mut family in [ora, gsea].into_iter().flatten() {
            if family.next_log()?.is_some() {
                return Err(invalid("unused correction values after replay"));
            }
        }
        Ok(())
    }
}

impl Record {
    fn restore<'db, M: AsRef<[GeneId]>>(
        self,
        db: &'db Database<M>,
        ora: &mut Option<AdjustedFamily>,
        gsea: &mut Option<AdjustedFamily>,
    ) -> Result<Comparison<'db>> {
        let (results, family_size) = match self.rows {
            StoredRows::Ora(rows) => {
                let family = ora.as_mut().expect("ORA family");
                let size = family.len();
                let rows = rows
                    .into_iter()
                    .map(|record| {
                        let mut row = record.into_row(db)?;
                        row.log_adjusted_p = next(family)?;
                        row.adjusted_p = row.log_adjusted_p.exp();
                        row.family_size = size;
                        Ok(row)
                    })
                    .collect::<Result<Vec<_>>>()?;
                (Results::Ora(rows), size)
            }
            StoredRows::Gsea(mut rows) => {
                let family = gsea.as_mut().expect("GSEA family");
                for row in &mut rows {
                    let corrected = next(family)?;
                    row.log_adjusted_p = row.log_p_value.map(|_| corrected);
                    // A finite log that exponentiates to zero remains
                    // resolved under the bundle's output convention.
                    row.adjusted_p = row.log_adjusted_p.map(f64::exp);
                }
                (Results::Gsea(rows), family.len())
            }
        };
        let direction = match self.direction.as_str() {
            "both" => "both",
            "up" => "up",
            "down" => "down",
            "signed" => "signed",
            _ => return Err(invalid("invalid replay direction")),
        };
        let excluded = self
            .excluded
            .into_iter()
            .map(|(key, count)| {
                let key = match key.as_str() {
                    "missing_adjusted_p" => "missing_adjusted_p",
                    "missing_log2_fold_change" => "missing_log2_fold_change",
                    "above_max_marker_padj" => "above_max_marker_padj",
                    "below_min_abs_log2fc" => "below_min_abs_log2fc",
                    "direction" => "direction",
                    _ => return Err(invalid("invalid replay exclusion")),
                };
                Ok((key, count))
            })
            .collect::<Result<_>>()?;
        Ok(Comparison {
            metadata: self.metadata,
            direction,
            unavailable: self.unavailable,
            universe: self.universe,
            foreground: self.foreground,
            excluded,
            threads_used: self.threads_used,
            seconds: self.seconds,
            family_size,
            results,
        })
    }
}

fn next(family: &mut AdjustedFamily) -> Result<f64> {
    family
        .next_log()?
        .ok_or_else(|| invalid("truncated correction family"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        DatabaseBuilder, Species,
        execution::{Execution, ExecutionOptions},
        gsea::{self, GseaOptions},
        stats::Adjustment,
    };

    #[test]
    fn replay_keeps_zero_representation_distinct_from_unavailable() {
        let mut build = DatabaseBuilder::new(Species {
            taxonomy_id: 9606,
            name: "Synthetic".into(),
            canonical_namespace: "fixture".into(),
        });
        build.add_gene("a");
        build.add_gene("b");
        build.add_set("fixture", "A", "First", "", ["a"]);
        build.add_set("fixture", "B", "Last", "", ["b"]);
        let db = build.build().unwrap();
        let direction = GseaOptions {
            adjustment: Adjustment::Bonferroni,
            ..GseaOptions::default()
        };
        let mut rows = gsea::gsea(&db, &[(0, 1.0), (1, -1.0)], &[0, 1], &direction).unwrap();
        rows[0].log_p_value = Some(-900.);
        rows[0].p_value = None;
        rows[1].log_p_value = None;
        rows[1].p_value = None;
        let execution = Execution::new(&ExecutionOptions {
            adjustment_buffer_bytes: Some(16),
            ..ExecutionOptions::default()
        })
        .unwrap();
        let mut global = Global::new(
            &execution,
            &Options {
                ora: None,
                gsea: Some(direction),
                ora_threads: 1,
                global: true,
                strict_universe: true,
                contrasts: Vec::new(),
            },
        )
        .unwrap();
        global
            .push(Comparison {
                metadata: Value::Null,
                direction: "signed",
                unavailable: None,
                universe: vec![0, 1],
                foreground: Vec::new(),
                excluded: BTreeMap::new(),
                threads_used: 1,
                seconds: 0.,
                family_size: 2,
                results: Results::Gsea(rows),
            })
            .unwrap();
        global
            .emit(&db, |group| {
                let Results::Gsea(rows) = group.results else {
                    panic!("expected ranked replay");
                };
                assert_eq!(rows[0].log_adjusted_p, Some(-900. + 2_f64.ln()));
                assert_eq!(rows[0].adjusted_p, Some(0.));
                assert_eq!(rows[1].log_adjusted_p, None);
                assert_eq!(rows[1].adjusted_p, None);
                assert_eq!(group.family_size, 2);
                Ok(())
            })
            .unwrap();
        assert_eq!(execution.profile().spilled_families, 1);
    }
}
