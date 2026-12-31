use std::{collections::BTreeMap, sync::Arc, time::Instant};

use serde::Serialize;

use crate::{
    Database, Error, GeneId, Result, hardware,
    stats::{Adjustment, Alternative, adjust, fisher},
};

mod batch;
mod projection;
pub use batch::{ora_batch, ora_batch_profiled};
pub use projection::{OraProjection, OraProjectionCache, OraProjectionCacheProfile};

#[cfg(test)]
mod tests;

const DEFAULT_BUDGET: usize = 512 * 1024 * 1024;
const FISHER_CACHE_KEYS: usize = 1024;
const MIN_TERMS_PER_WORKER: usize = 512;

/// An explicit experimental universe, bound to the database that assigned its keys.
pub struct GeneUniverse<'a, M = crate::Memberships> {
    database: &'a Database<M>,
    genes: Arc<Vec<GeneId>>,
    identity: u64,
}

impl<M> Clone for GeneUniverse<'_, M> {
    fn clone(&self) -> Self {
        Self {
            database: self.database,
            genes: Arc::clone(&self.genes),
            identity: self.identity,
        }
    }
}

impl<'a, M: AsRef<[GeneId]>> GeneUniverse<'a, M> {
    pub fn new(database: &'a Database<M>, mut genes: Vec<GeneId>) -> Result<Self> {
        normalize(database, &mut genes)?;
        if genes.is_empty() {
            return Err(Error::Invalid("gene universe is empty".into()));
        }
        Ok(Self {
            database,
            identity: projection::identity(&genes),
            genes: Arc::new(genes),
        })
    }

    pub fn genes(&self) -> &[GeneId] {
        self.genes.as_slice()
    }

    fn normalize_foreground(&self, foreground: &[GeneId]) -> Result<Vec<GeneId>> {
        let mut selected = reserve(foreground.len(), "foreground keys")?;
        selected.extend_from_slice(foreground);
        normalize(self.database, &mut selected)?;
        if selected.is_empty() {
            return Err(Error::Invalid("foreground is empty".into()));
        }
        let mut remaining = self.genes();
        for &gene in &selected {
            let index = remaining.partition_point(|&id| id < gene);
            if remaining.get(index) != Some(&gene) {
                return Err(Error::Invalid(format!(
                    "foreground gene {:?} is outside the universe",
                    self.database.gene(gene).expect("normalized database key")
                )));
            }
            remaining = &remaining[index + 1..];
        }
        Ok(selected)
    }
}

fn normalize(database: &Database<impl AsRef<[GeneId]>>, genes: &mut Vec<GeneId>) -> Result<()> {
    genes.sort_unstable();
    genes.dedup();
    if genes
        .last()
        .is_some_and(|&id| id as usize >= database.gene_count())
    {
        return Err(Error::Invalid(
            "gene key is outside the database dictionary".into(),
        ));
    }
    Ok(())
}

#[derive(Clone, Debug)]
pub struct OraOptions {
    pub min_size: usize,
    pub max_size: usize,
    pub collections: Vec<String>,
    pub alternative: Alternative,
    pub adjustment: Adjustment,
    /// If false, a single family contains every eligible term in the selected collections.
    pub per_collection: bool,
}

impl Default for OraOptions {
    fn default() -> Self {
        Self {
            min_size: 1,
            max_size: 500,
            collections: Vec::new(),
            alternative: Alternative::Greater,
            adjustment: Adjustment::Bh,
            per_collection: false,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum OraEvidence {
    #[default]
    All,
    Significant,
    None,
}

#[derive(Clone, Copy, Debug)]
pub struct OraExecution {
    pub threads: usize,
    pub memory_limit_bytes: usize,
    pub evidence: OraEvidence,
    pub significant_cutoff: f64,
}

impl Default for OraExecution {
    fn default() -> Self {
        Self {
            threads: 1,
            memory_limit_bytes: DEFAULT_BUDGET,
            evidence: OraEvidence::All,
            significant_cutoff: 0.05,
        }
    }
}

impl OraExecution {
    fn validate(&self) -> Result<()> {
        if !(1..=64).contains(&self.threads) {
            return Err(Error::Invalid(
                "ORA requires between 1 and 64 threads".into(),
            ));
        }
        if self.memory_limit_bytes == 0 {
            return Err(Error::Invalid("ORA memory limit must be positive".into()));
        }
        if !(0.0..=1.0).contains(&self.significant_cutoff) {
            return Err(Error::Invalid(
                "ORA significance cutoff must belong to [0, 1]".into(),
            ));
        }
        Ok(())
    }
}

/// Alternate counting strategies for reproducible tests and comparisons.
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OraCounting {
    Auto,
    Postings,
    Sorted,
    Bitmap,
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct OraProfile {
    pub workers: usize,
    pub eligible_terms: usize,
    pub postings_scanned: usize,
    pub posting_terms_touched: usize,
    pub sorted_terms: usize,
    pub bitmap_terms: usize,
    pub projected_postings_scanned: usize,
    pub projected_sorted_terms: usize,
    pub projected_bitmap_terms: usize,
    pub estimated_peak_bytes: usize,
    pub projection_seconds: f64,
    pub counting_seconds: f64,
    pub fisher_seconds: f64,
    pub correction_seconds: f64,
    pub evidence_seconds: f64,
}

/// Reusable private storage for the foreground posting strategy. A caller may
/// use one workspace per worker with independent immutable projections.
#[derive(Default)]
pub struct OraWorkspace {
    counters: Vec<u32>,
    touched: Vec<u32>,
}

#[derive(Debug, Default, Serialize)]
pub struct OraBatchProfile {
    pub workers: usize,
    pub cache: OraProjectionCacheProfile,
    pub jobs: Vec<OraProfile>,
}

#[derive(Debug, Serialize)]
pub struct OraResult<'a> {
    pub collection: &'a str,
    pub id: &'a str,
    pub name: &'a str,
    pub population: usize,
    pub foreground: usize,
    pub original_size: usize,
    pub effective_size: usize,
    pub overlap: usize,
    pub expected_overlap: f64,
    pub gene_ratio: f64,
    pub background_ratio: f64,
    pub fold_enrichment: f64,
    pub rich_factor: f64,
    pub odds_ratio: Option<f64>,
    pub odds_ratio_infinite: bool,
    pub p_value: f64,
    pub log_p: f64,
    pub adjusted_p: f64,
    pub log_adjusted_p: f64,
    pub family_size: usize,
    pub genes: Vec<GeneId>,
    #[serde(skip_serializing_if = "is_false")]
    pub evidence_omitted: bool,
}

fn is_false(value: &bool) -> bool {
    !value
}

pub fn ora<'a, M: AsRef<[GeneId]> + Send + Sync>(
    universe: &GeneUniverse<'a, M>,
    foreground: &[GeneId],
    options: &OraOptions,
) -> Result<Vec<OraResult<'a>>> {
    Ok(ora_profiled(universe, foreground, options, &OraExecution::default())?.0)
}

pub fn ora_profiled<'a, M: AsRef<[GeneId]> + Send + Sync>(
    universe: &GeneUniverse<'a, M>,
    foreground: &[GeneId],
    options: &OraOptions,
    execution: &OraExecution,
) -> Result<(Vec<OraResult<'a>>, OraProfile)> {
    execution.validate()?;
    check_budget(
        projection_work(universe),
        execution.memory_limit_bytes,
        "projection",
    )?;
    OraProjection::new(universe, options)?.analyze(foreground, options, execution)
}

impl<'a, M: AsRef<[GeneId]> + Send + Sync> OraProjection<'a, M> {
    pub fn analyze(
        &self,
        foreground: &[GeneId],
        options: &OraOptions,
        execution: &OraExecution,
    ) -> Result<(Vec<OraResult<'a>>, OraProfile)> {
        self.analyze_with_strategy(foreground, options, execution, OraCounting::Auto)
    }

    #[doc(hidden)]
    pub fn analyze_with_strategy(
        &self,
        foreground: &[GeneId],
        options: &OraOptions,
        execution: &OraExecution,
        strategy: OraCounting,
    ) -> Result<(Vec<OraResult<'a>>, OraProfile)> {
        self.analyze_reusing(
            foreground,
            options,
            execution,
            strategy,
            &mut OraWorkspace::default(),
        )
    }

    pub fn analyze_reusing(
        &self,
        foreground: &[GeneId],
        options: &OraOptions,
        execution: &OraExecution,
        strategy: OraCounting,
        workspace: &mut OraWorkspace,
    ) -> Result<(Vec<OraResult<'a>>, OraProfile)> {
        self.check_options(options)?;
        execution.validate()?;
        let db = self.universe.database;
        let evidence_bound = posting_degree(db, foreground).saturating_mul(4);
        let mut memory = db
            .resident_bytes()
            .saturating_add(self.resident_bytes())
            .saturating_add(query_work(
                db.sets().len(),
                &self.eligible,
                foreground.len(),
                execution.evidence,
                evidence_bound,
            ))
            .saturating_add(db.gene_count().div_ceil(64).saturating_mul(8))
            .saturating_add(
                workspace
                    .counters
                    .capacity()
                    .saturating_sub(db.sets().len())
                    .saturating_mul(4),
            )
            .saturating_add(
                workspace
                    .touched
                    .capacity()
                    .saturating_sub(db.sets().len())
                    .saturating_mul(4),
            );
        let worker_cost = FISHER_CACHE_KEYS * 128;
        check_budget(memory, execution.memory_limit_bytes, "counting and results")?;
        let spare = execution.memory_limit_bytes - memory;
        // Reduce degree of parallelism before allocating per-worker caches.
        let workers = execution
            .threads
            .min(self.eligible.len().div_ceil(MIN_TERMS_PER_WORKER))
            .min((spare / worker_cost).max(1));
        let cache_keys = (spare / 128)
            .checked_div(workers)
            .unwrap_or(0)
            .min(FISHER_CACHE_KEYS);
        memory += cache_keys * workers * 128;
        let backend = hardware::detect()?;
        let selected = self.universe.normalize_foreground(foreground)?;
        let mut profile = self.projection;
        profile.workers = workers;
        profile.estimated_peak_bytes = memory;
        let started = Instant::now();
        let (counts, mut selected_bitmap) =
            self.count_overlaps(&selected, backend, strategy, &mut profile, workspace)?;
        profile.counting_seconds = started.elapsed().as_secs_f64();

        let started = Instant::now();
        let rows = |terms, overlaps| {
            evaluate(
                db,
                terms,
                overlaps,
                self.universe.genes.len(),
                selected.len(),
                options,
                cache_keys,
            )
        };
        let mut results = if workers <= 1 {
            rows(self.eligible.as_slice(), counts.as_slice())?
        } else {
            std::thread::scope(|scope| {
                let mut handlers = Vec::with_capacity(workers);
                let mut start = 0;
                for index in 0..workers {
                    let count = self.eligible.len() / workers
                        + usize::from(index < self.eligible.len() % workers);
                    let end = start + count;
                    let terms = &self.eligible[start..end];
                    let overlaps = &counts[start..end];
                    handlers.push(
                        std::thread::Builder::new()
                            .spawn_scoped(scope, move || rows(terms, overlaps))?,
                    );
                    start = end;
                }
                let mut results = reserve(self.eligible.len(), "ordered results")?;
                for worker in handlers {
                    let batch = worker
                        .join()
                        .map_err(|_| Error::Invalid("ORA worker panicked".into()))??;
                    results.extend(batch);
                }
                Ok::<_, Error>(results)
            })?
        };
        profile.fisher_seconds = started.elapsed().as_secs_f64();

        let started = Instant::now();
        if options.per_collection {
            for family in results.chunk_by_mut(|a, b| a.collection == b.collection) {
                adjust_family(family, options.adjustment)?;
            }
        } else {
            adjust_family(&mut results, options.adjustment)?;
        }
        profile.correction_seconds = started.elapsed().as_secs_f64();

        let started = Instant::now();
        let limit = execution.significant_cutoff.ln();
        let keep_evidence = |row: &OraResult<'_>| match execution.evidence {
            OraEvidence::All => true,
            OraEvidence::Significant => row.log_adjusted_p <= limit,
            OraEvidence::None => false,
        };
        // Posting accumulation and bitmap evidence have different costs.
        // Reuse the selection mask for dense output even when postings won
        // the count phase. Build it only if a retained nonzero row needs it.
        let words = db.gene_count().div_ceil(64);
        if strategy != OraCounting::Sorted
            && selected_bitmap.is_none()
            && self.eligible.iter().zip(&results).any(|(term, row)| {
                row.overlap != 0
                    && keep_evidence(row)
                    && bitmap_worthwhile(db, term.ordinal, selected.len(), words)
            })
        {
            selected_bitmap = Some(bitmap(words, &selected)?);
        }
        for (term, row) in self.eligible.iter().zip(&mut results) {
            let keep = keep_evidence(row);
            row.evidence_omitted = !keep;
            if keep && row.overlap != 0 {
                row.genes = reserve(row.overlap, "gene evidence")?;
                if let Some((bits, mask)) = selected_bitmap.as_ref().zip(db.bitmap(term.ordinal)) {
                    row.genes.extend(
                        hardware::bitmap_intersection_ids(bits, mask, db.gene_count())?
                            .map(|gene| gene as GeneId),
                    );
                } else {
                    row.genes.extend(intersect(
                        db.sets()[term.ordinal].members.as_ref(),
                        &selected,
                    ));
                }
                if row.genes.len() != row.overlap {
                    return Err(Error::Invalid(
                        "ORA count differs from supporting genes".into(),
                    ));
                }
            }
        }
        profile.evidence_seconds = started.elapsed().as_secs_f64();
        results.sort_unstable_by(|a, b| {
            a.log_adjusted_p
                .total_cmp(&b.log_adjusted_p)
                .then(a.log_p.total_cmp(&b.log_p))
                .then((a.collection, a.id).cmp(&(b.collection, b.id)))
        });
        Ok((results, profile))
    }

    fn count_overlaps(
        &self,
        selection: &[GeneId],
        backend: hardware::Backend,
        strategy: OraCounting,
        profile: &mut OraProfile,
        workspace: &mut OraWorkspace,
    ) -> Result<(Vec<u32>, Option<Vec<u64>>)> {
        let db = self.universe.database;
        let words = db.gene_count().div_ceil(64);
        let mut counts = reserve(self.eligible.len(), "overlap counts")?;
        if self.eligible.is_empty() {
            return Ok((counts, None));
        }
        let direct = self
            .eligible
            .iter()
            .map(|term| direct_cost(db, term.ordinal, selection.len(), words))
            .fold(0usize, usize::saturating_add);
        let use_postings = strategy == OraCounting::Postings
            || strategy == OraCounting::Auto
                && posting_degree(db, selection).saturating_add(db.sets().len()) <= direct;
        if use_postings {
            let total = db.sets().len();
            if workspace.counters.len() < total {
                workspace
                    .counters
                    .try_reserve_exact(total - workspace.counters.len())
                    .map_err(|_| Error::Invalid("could not reserve ORA posting counts".into()))?;
                workspace.counters.resize(total, 0);
            }
            let touched_bound = total.min(posting_degree(db, selection));
            workspace
                .touched
                .try_reserve_exact(touched_bound)
                .map_err(|_| Error::Invalid("could not reserve ORA touched ordinals".into()))?;
            for &gene in selection {
                let postings = db.postings(gene);
                profile.postings_scanned += postings.len();
                for &ordinal in postings {
                    let count = &mut workspace.counters[ordinal as usize];
                    if *count == 0 {
                        workspace.touched.push(ordinal);
                    }
                    *count += 1;
                }
            }
            counts.extend(
                self.eligible
                    .iter()
                    .map(|term| workspace.counters[term.ordinal]),
            );
            profile.posting_terms_touched = workspace.touched.len();
            for ordinal in workspace.touched.drain(..) {
                workspace.counters[ordinal as usize] = 0;
            }
            return Ok((counts, None));
        }

        let use_mask = |ordinal| match strategy {
            OraCounting::Sorted => false,
            OraCounting::Bitmap => db.bitmap(ordinal).is_some(),
            _ => bitmap_worthwhile(db, ordinal, selection.len(), words),
        };
        let selection_bitmap = self
            .eligible
            .iter()
            .any(|term| use_mask(term.ordinal))
            .then(|| bitmap(words, selection))
            .transpose()?;
        let mut i = 0;
        while i < self.eligible.len() {
            let term = self.eligible[i];
            if !use_mask(term.ordinal) {
                profile.sorted_terms += 1;
                counts.push(
                    intersect(db.sets()[term.ordinal].members.as_ref(), selection).count() as u32,
                );
                i += 1;
                continue;
            }
            let mask = selection_bitmap.as_ref().expect("selection bitmap exists");
            // Consecutive dense terms share one contiguous descriptor span.
            // Keep the batch scratch small even for an all-dense collection.
            let mut end = i + 1;
            let mut batch = [0_usize; 32];
            while end < self.eligible.len()
                && end - i < batch.len()
                && self.eligible[end].ordinal == term.ordinal + (end - i)
                && use_mask(self.eligible[end].ordinal)
            {
                end += 1;
            }
            let count = end - i;
            if let Some(span) = db.bitmap_span(term.ordinal, term.ordinal + count) {
                hardware::bitmap_overlap_many(backend, mask, span, &mut batch[..count])?;
                counts.extend(batch[..count].iter().map(|&overlap| overlap as u32));
            } else {
                for ordinal in term.ordinal..term.ordinal + count {
                    counts.push(hardware::bitmap_overlap_detected(
                        backend,
                        mask,
                        db.bitmap(ordinal).expect("selected mask exists"),
                    )? as u32);
                }
            }
            profile.bitmap_terms += count;
            i = end;
        }
        Ok((counts, selection_bitmap))
    }
}

fn evaluate<'a>(
    db: &'a Database<impl AsRef<[GeneId]>>,
    terms: &[projection::Eligible],
    overlaps: &[u32],
    n: usize,
    draws: usize,
    options: &OraOptions,
    cache_keys: usize,
) -> Result<Vec<OraResult<'a>>> {
    let mut results = reserve(terms.len(), "exact tests")?;
    let mut cache = BTreeMap::new();
    for (term, &overlap) in terms.iter().zip(overlaps) {
        let set = &db.sets()[term.ordinal];
        let key = (term.size, overlap);
        let probability = if let Some(&value) = cache.get(&key) {
            value
        } else {
            let value = fisher(
                n as u32,
                term.size,
                draws as u32,
                overlap,
                options.alternative,
            )?;
            if cache.len() < cache_keys {
                cache.insert(key, value);
            }
            value
        };
        let overlap = overlap as usize;
        let effective = term.size as usize;
        let gene_ratio = overlap as f64 / draws as f64;
        let background_ratio = effective as f64 / n as f64;
        results.push(OraResult {
            collection: set.collection.as_str(),
            id: set.id.as_str(),
            name: set.name.as_str(),
            population: n,
            foreground: draws,
            original_size: set.members.as_ref().len(),
            effective_size: effective,
            overlap,
            expected_overlap: draws as f64 * background_ratio,
            gene_ratio,
            background_ratio,
            fold_enrichment: gene_ratio / background_ratio,
            rich_factor: overlap as f64 / effective as f64,
            odds_ratio: probability.odds_ratio.filter(|ratio| ratio.is_finite()),
            odds_ratio_infinite: probability.odds_ratio.is_some_and(f64::is_infinite),
            p_value: probability.p_value(),
            log_p: probability.log_p,
            adjusted_p: 0.0,
            log_adjusted_p: 0.0,
            family_size: 0,
            genes: Vec::new(),
            evidence_omitted: false,
        });
    }
    Ok(results)
}

fn adjust_family(rows: &mut [OraResult<'_>], method: Adjustment) -> Result<()> {
    let count = rows.len();
    let mut logs = reserve(count, "correction family")?;
    logs.extend(rows.iter().map(|row| row.log_p));
    adjust(&mut logs, method)?;
    for (row, log) in rows.iter_mut().zip(logs) {
        row.log_adjusted_p = log;
        row.adjusted_p = log.exp();
        row.family_size = count;
    }
    Ok(())
}

fn reserve<T>(len: usize, phase: &str) -> Result<Vec<T>> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(len)
        .map_err(|_| Error::Invalid(format!("could not reserve ORA {phase} ({len} elements)")))?;
    Ok(values)
}

fn exhausted_space(count: usize, element: usize, phase: &str) -> Result<usize> {
    count
        .checked_mul(element)
        .filter(|&size| size <= isize::MAX as usize)
        .ok_or_else(|| Error::Invalid(format!("ORA {phase} exceeds addressable space")))
}

fn zeros(len: usize, phase: &str) -> Result<Vec<u32>> {
    let mut words = reserve(len, phase)?;
    words.resize(len, 0);
    Ok(words)
}

fn bitmap(words: usize, genes: &[GeneId]) -> Result<Vec<u64>> {
    let mut bits = reserve(words, "bitmap")?;
    bits.resize(words, 0);
    for &id in genes {
        bits[id as usize / 64] |= 1 << (id % 64);
    }
    Ok(bits)
}

fn posting_degree(db: &Database<impl AsRef<[GeneId]>>, selected: &[GeneId]) -> usize {
    selected
        .iter()
        .map(|&gene| db.postings(gene).len())
        .fold(0usize, usize::saturating_add)
}

fn add_postings(
    db: &Database<impl AsRef<[GeneId]>>,
    gene: GeneId,
    counters: &mut [u32],
    scanned: &mut usize,
) {
    let postings = db.postings(gene);
    *scanned += postings.len();
    for &ordinal in postings {
        // Each selected gene is unique. Each posting list is unique and
        // already bounded by the snapshot term count. A term can receive
        // at most one hit per selected gene and the dictionary fits u32.
        counters[ordinal as usize] += 1;
    }
}

fn sorted_cost(left: usize, right: usize) -> usize {
    let (small, large) = (left.min(right), left.max(right));
    if large / 8 > small {
        small.saturating_mul(large.max(1).ilog2() as usize + 1)
    } else {
        small.saturating_add(large)
    }
}

fn bitmap_worthwhile(
    db: &Database<impl AsRef<[GeneId]>>,
    term: usize,
    query: usize,
    words: usize,
) -> bool {
    db.bitmap(term).is_some()
        && sorted_cost(db.sets()[term].members.as_ref().len(), query) >= words.saturating_mul(2)
}

fn direct_cost(
    db: &Database<impl AsRef<[GeneId]>>,
    term: usize,
    query: usize,
    words: usize,
) -> usize {
    let sorted = sorted_cost(db.sets()[term].members.as_ref().len(), query);
    if db.bitmap(term).is_some() {
        sorted.min(words.saturating_mul(2))
    } else {
        sorted
    }
}

pub(crate) fn intersect<'a>(
    mut left: &'a [GeneId],
    mut right: &'a [GeneId],
) -> impl Iterator<Item = GeneId> + 'a {
    if left.len() > right.len() {
        std::mem::swap(&mut left, &mut right);
    }
    let asymmetric = right.len() / 8 > left.len();
    left.iter().copied().filter(move |gene| {
        let index = if asymmetric {
            right.partition_point(|candidate| candidate < gene)
        } else {
            right
                .iter()
                .take_while(|&candidate| candidate < gene)
                .count()
        };
        right = &right[index..];
        if right.first() == Some(gene) {
            right = &right[1..];
            true
        } else {
            false
        }
    })
}

fn query_work(
    term_count: usize,
    eligible: &[projection::Eligible],
    foreground: usize,
    evidence: OraEvidence,
    evidence_bound: usize,
) -> usize {
    let rows = eligible
        .len()
        .saturating_mul(2 * size_of::<OraResult<'_>>() + 4 * size_of::<usize>());
    let evidence = if evidence == OraEvidence::None {
        0
    } else {
        eligible
            .iter()
            .map(|term| (term.size as usize).min(foreground).saturating_mul(4))
            .fold(0usize, usize::saturating_add)
            .min(evidence_bound)
    };
    rows.saturating_add(evidence)
        .saturating_add(foreground.saturating_mul(4))
        .saturating_add(term_count.saturating_mul(8))
}

fn projection_work(universe: &GeneUniverse<'_, impl AsRef<[GeneId]>>) -> usize {
    universe
        .database
        .resident_bytes()
        .saturating_add(
            universe
                .genes
                .capacity()
                .saturating_mul(size_of::<GeneId>()),
        )
        .saturating_add(
            universe
                .database
                .sets()
                .len()
                .saturating_mul(size_of::<projection::Eligible>() + 4),
        )
        .saturating_add(
            universe
                .database
                .gene_count()
                .div_ceil(64)
                .saturating_mul(8),
        )
}

fn check_budget(required: usize, limit: usize, phase: &str) -> Result<()> {
    if required <= limit {
        Ok(())
    } else {
        Err(Error::Invalid(format!(
            "ORA {phase} requires {required} managed bytes with a {limit}-byte limit. Increase the memory limit or reduce the selected workload"
        )))
    }
}
