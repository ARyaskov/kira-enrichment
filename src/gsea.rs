//! Weighted preranked gene set enrichment under a size-matched competitive null.

mod interval;

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashSet};
use std::fmt;

use serde::{Deserialize, Serialize};
use std::time::Instant;

use crate::stats::{Adjustment, adjust};
use crate::{Database, Error, GeneId, Result};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum GseaMethod {
    Simple,
    Multilevel,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ScoreType {
    #[default]
    Standard,
    Positive,
    Negative,
}

/// Multilevel uses an independent adaptive pilot and either edge strata or
/// fixed-level sequential Monte Carlo replicates. Results carry a separate status and uncertainty.
#[derive(Clone, Debug)]
pub struct GseaOptions {
    pub min_size: usize,
    pub max_size: usize,
    pub weight: f64,
    pub permutations: usize,
    pub seed: u64,
    pub collections: Vec<String>,
    pub adjustment: Adjustment,
    pub method: GseaMethod,
    pub score_type: ScoreType,
    pub threads: usize,
    /// Budget for estimated aggregate private null sampling scratch.
    pub max_workspace_bytes: usize,
    pub multilevel: MultilevelOptions,
}

impl Default for GseaOptions {
    fn default() -> Self {
        Self {
            min_size: 1,
            max_size: 500,
            weight: 1.0,
            permutations: 1_000,
            seed: 0,
            collections: Vec::new(),
            adjustment: Adjustment::Bh,
            method: GseaMethod::Simple,
            score_type: ScoreType::Standard,
            threads: 1,
            max_workspace_bytes: 512 * 1024 * 1024,
            multilevel: MultilevelOptions::default(),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct MultilevelOptions {
    /// Population size for the pilot and each fixed-level replicate.
    pub particles: usize,
    /// Number of independent fixed-level replicates.
    pub replicates: usize,
    /// Swaps per particle per level or independent samples per particle per stratum.
    pub moves: usize,
    pub max_levels: usize,
    /// Bound on scoring evaluations per tested gene set.
    pub max_evaluations: usize,
    /// Bound on particle memberships per tested gene set.
    pub max_particle_memberships: usize,
}

/// Minimum independent screen exceedances to retain permutation inference.
pub const SCREEN_MIN_EXCEEDANCES: usize = 25;

impl Default for MultilevelOptions {
    fn default() -> Self {
        Self {
            particles: 128,
            replicates: 8,
            moves: 12,
            max_levels: 100,
            max_evaluations: 2_000_000,
            max_particle_memberships: 8_000_000,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GseaStatus {
    Simple,
    PermutationResolutionLimit,
    Multilevel,
    NoScoreDirection,
    InsufficientNullTail,
    MultilevelBudget,
    MultilevelPilotStalled,
    MultilevelUncertain,
}

/// The algorithm selected for this hypothesis.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GseaInferenceRoute {
    None,
    Permutation,
    Multilevel,
}

/// Outcome independent of the selected algorithm and its uncertainty model.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GseaComputationOutcome {
    Estimated,
    UnavailableDirection,
    InsufficientTailDraws,
    PermutationResolution,
    EvaluationBudgetExhausted,
    LevelBudgetExhausted,
    ParticleMembershipBudgetExhausted,
    PilotStalled,
    InsufficientPrecision,
    RepresentationalUnderflow,
}

/// Interpretation of the reported numerical uncertainty.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GseaUncertaintyReliability {
    Unavailable,
    BinomialDiagnostic,
    ExperimentalDeltaMethod,
}

impl fmt::Display for GseaStatus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Simple => "simple",
            Self::PermutationResolutionLimit => "permutation_resolution_limit",
            Self::Multilevel => "multilevel",
            Self::NoScoreDirection => "no_score_direction",
            Self::InsufficientNullTail => "insufficient_null_tail",
            Self::MultilevelBudget => "multilevel_budget",
            Self::MultilevelPilotStalled => "multilevel_pilot_stalled",
            Self::MultilevelUncertain => "multilevel_uncertain",
        })
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct LeadingEdgeGene {
    pub id: GeneId,
    /// One-based position in the sorted ranking.
    pub rank: usize,
    pub score: f64,
    /// Positive increment of the running sum.
    pub contribution: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct GseaResult {
    pub id: String,
    pub collection: String,
    pub original_size: usize,
    pub effective_size: usize,
    pub ranking_size: usize,
    pub es: f64,
    pub nes: Option<f64>,
    pub normalization_denominator: Option<f64>,
    pub p_value: Option<f64>,
    pub log_p_value: Option<f64>,
    pub adjusted_p: Option<f64>,
    /// Preserves an adjusted probability below the representable f64 range.
    pub log_adjusted_p: Option<f64>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub evidence_omitted: bool,
    pub leading_edge: Vec<GeneId>,
    pub leading_edge_details: Vec<LeadingEdgeGene>,
    pub permutations: usize,
    pub tail_samples: usize,
    pub extreme_samples: usize,
    /// Exceedances in the independent adaptive screen, absent for forced and simple runs.
    pub screen_extreme_samples: Option<usize>,
    /// True when the lognormal mean interval used conditional inversion.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub conditional_lognormal: bool,
    /// Applied the leading skew correction for products of survival fractions.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub product_skew_adjusted: bool,
    /// Sample mean and variance of finite log replicates.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub replicate_log_moments: Option<[f64; 2]>,
    /// Independent auxiliary draw for randomized binomial inversion.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diagnostic_uniform: Option<f64>,
    /// Number of disjoint edge strata, zero for ordinary particle splitting.
    #[serde(default)]
    pub edge_strata: usize,
    /// Experimental two-sided 95% Monte Carlo diagnostics on the natural log scale.
    pub diagnostic_log_lower: Option<f64>,
    pub diagnostic_log_upper: Option<f64>,
    /// Standard error on the probability scale.
    pub monte_carlo_se: Option<f64>,
    /// Delta-method standard error on the natural-log probability scale.
    pub log_monte_carlo_se: Option<f64>,
    /// One-sided 95% upper bound on a zero-exceedance conditional probability.
    pub zero_exceedance_upper_bound: Option<f64>,
    pub levels: usize,
    pub evaluations: usize,
    /// Completed independent replicates, including zero-survival estimates.
    pub multilevel_replicates_completed: usize,
    /// Completed replicates that reached the final event with positive mass.
    pub multilevel_replicates_nonzero: usize,
    /// The estimate was shared with an equally extreme set of the same size and direction.
    pub reused_multilevel_estimate: bool,
    pub tied_adjacent_ranks: usize,
    /// All hits had statistic zero with a positive exponent, so uniform hit weights were used.
    pub zero_weight_fallback: bool,
    pub inference_route: GseaInferenceRoute,
    pub computation_outcome: GseaComputationOutcome,
    pub uncertainty_reliability: GseaUncertaintyReliability,
    pub status: GseaStatus,
}

impl GseaResult {
    /// Experimental interval for the raw probability, conditional on a completed run.
    pub fn diagnostic_interval_method(&self) -> Option<&'static str> {
        self.diagnostic_log_lower.map(|_| {
            if self.diagnostic_uniform.is_some() {
                "randomized_conditional_binomial"
            } else if self.levels == 0 {
                "wilson"
            } else if self.product_skew_adjusted {
                "replicate_skew_adjusted_lognormal"
            } else if self.conditional_lognormal {
                "replicate_conditional_lognormal"
            } else if self.replicate_log_moments.is_some() {
                "replicate_modified_cox_t"
            } else {
                "replicate_jackknife_log_t"
            }
        })
    }

    /// A finite adjusted log probability is present, but its exponential underflowed.
    pub fn adjusted_probability_underflow(&self) -> bool {
        self.log_adjusted_p.is_some() && self.adjusted_p.is_none()
    }

    fn set_log_p(&mut self, log_p: f64) {
        self.log_p_value = Some(log_p);
        let p = log_p.exp();
        self.p_value = (p > 0.0).then_some(p);
        if self.p_value.is_none() {
            self.computation_outcome = GseaComputationOutcome::RepresentationalUnderflow;
        }
    }
}

#[derive(Clone, Copy)]
enum MultilevelRouting {
    Adaptive,
    Diagnostic { fixed_pilot_seed: Option<u64> },
}

/// Analyze exactly the declared eligible genes. The ranking must contain each
/// universe member once and every supplied statistic must be finite.
pub fn gsea(
    db: &Database<impl AsRef<[GeneId]>>,
    ranking: &[(GeneId, f64)],
    universe: &[GeneId],
    options: &GseaOptions,
) -> Result<Vec<GseaResult>> {
    gsea_profiled(
        db,
        ranking,
        universe,
        options,
        Projection::Auto,
        EdgePolicy::All,
    )
    .map(|v| v.0)
}

/// Run multilevel estimation for every score with a usable direction.
///
/// This experimental route bypasses the permutation screen for calibration
/// studies. Initial permutations still determine NES. A fixed pilot seed can
/// hold the thresholds constant while independent replicate seeds vary. A fixed
/// pilot is comparable only within the same ranking, target, and configuration.
pub fn diagnose_multilevel(
    db: &Database<impl AsRef<[GeneId]>>,
    ranking: &[(GeneId, f64)],
    universe: &[GeneId],
    options: &GseaOptions,
    fixed_pilot_seed: Option<u64>,
) -> Result<Vec<GseaResult>> {
    if options.method != GseaMethod::Multilevel {
        return Err(Error::Invalid(
            "multilevel diagnostics require the multilevel GSEA method".into(),
        ));
    }
    gsea_impl(
        db,
        ranking,
        universe,
        options,
        MultilevelRouting::Diagnostic { fixed_pilot_seed },
        Projection::Auto,
        EdgePolicy::All,
    )
    .map(|v| v.0)
}

/// Force either exact projection for differential testing or use the work model.
#[derive(Clone, Copy, Debug, Default, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Projection {
    #[default]
    Auto,
    Forward,
    Postings,
}

#[derive(Clone, Copy, Debug)]
pub enum EdgePolicy {
    All,
    None,
    Significant(f64),
}

#[derive(Default, Serialize)]
pub struct GseaProfile {
    pub projection: Projection,
    pub postings_scanned: usize,
    pub projection_scratch_bytes: usize,
    pub ranking_seconds: f64,
    pub projection_seconds: f64,
    pub inference_seconds: f64,
    pub correction_seconds: f64,
    pub evidence_seconds: f64,
    pub workers: usize,
    pub worker_scratch_bytes: usize,
    pub eligible_terms: usize,
}

pub fn gsea_profiled(
    db: &Database<impl AsRef<[GeneId]>>,
    ranking: &[(GeneId, f64)],
    universe: &[GeneId],
    options: &GseaOptions,
    projection: Projection,
    evidence: EdgePolicy,
) -> Result<(Vec<GseaResult>, GseaProfile)> {
    if let EdgePolicy::Significant(p) = evidence
        && !(0.0..=1.0).contains(&p)
    {
        return Err(Error::Invalid("invalid GSEA significance threshold".into()));
    }
    gsea_impl(
        db,
        ranking,
        universe,
        options,
        MultilevelRouting::Adaptive,
        projection,
        evidence,
    )
}

// Count eligible spans, prefix-sum and fill in rank order. Reuse the end
// offsets as write cursors, filling backwards to avoid a second cursor table.
struct RankIndex {
    offsets: Vec<usize>,
    positions: Vec<usize>,
}
impl RankIndex {
    fn project(
        db: &Database<impl AsRef<[GeneId]>>,
        rank: &Ranking,
        opts: &GseaOptions,
        choice: Projection,
        profile: &mut GseaProfile,
    ) -> Result<Option<Self>> {
        let terms = db.sets();
        let select = |i: usize| {
            opts.collections.is_empty()
                || opts
                    .collections
                    .iter()
                    .any(|c| c == terms[i].collection.as_str())
        };
        let edges: usize = rank
            .genes
            .iter()
            .map(|&(id, _)| db.postings(id).len())
            .sum();
        let forward: usize = terms
            .iter()
            .enumerate()
            .filter(|&(i, _)| select(i))
            .map(|(_, s)| s.members.as_ref().len())
            .sum();
        let bytes = edges
            .saturating_add(terms.len() + 1)
            .saturating_mul(size_of::<usize>());
        if matches!(choice, Projection::Forward)
            || (matches!(choice, Projection::Auto)
                && (bytes > opts.max_workspace_bytes / 2
                    || edges > forward
                    || edges < terms.len().saturating_mul(8)))
        {
            profile.projection = Projection::Forward;
            return Ok(None);
        }
        if bytes > opts.max_workspace_bytes {
            return Err(Error::Invalid(format!(
                "GSEA posting projection requires {bytes} bytes, raise the memory limit"
            )));
        }
        let mut offsets = vec![0usize; terms.len() + 1];
        for &(id, _) in &rank.genes {
            for &term in db.postings(id) {
                offsets[term as usize] += 1;
            }
        }
        let mut total = 0;
        for (i, c) in offsets[..terms.len()].iter_mut().enumerate() {
            if select(i) && (opts.min_size..=opts.max_size).contains(c) && *c != rank.genes.len() {
                total += *c;
                *c = total;
            } else {
                *c = usize::MAX;
            }
        }
        offsets[terms.len()] = total;
        let mut positions = vec![0; total];
        for (position, &(id, _)) in rank.genes.iter().enumerate().rev() {
            for &term in db.postings(id) {
                let cursor = &mut offsets[term as usize];
                if *cursor != usize::MAX {
                    *cursor -= 1;
                    positions[*cursor] = position;
                }
            }
        }
        for i in (0..terms.len()).rev() {
            if offsets[i] == usize::MAX {
                offsets[i] = offsets[i + 1];
            }
        }
        profile.projection = Projection::Postings;
        profile.postings_scanned = edges * 2;
        profile.projection_scratch_bytes =
            (offsets.capacity() + positions.capacity()) * size_of::<usize>();
        Ok(Some(Self { offsets, positions }))
    }
}

fn leading_details(ranking: &Ranking, hits: &[usize], score: &Score) -> Vec<LeadingEdgeGene> {
    score
        .edge
        .iter(hits)
        .map(|position| LeadingEdgeGene {
            id: ranking.genes[position].0,
            rank: position + 1,
            score: ranking.genes[position].1,
            contribution: score.weights.at(ranking, position) / score.total_weight,
        })
        .collect()
}

fn gsea_impl(
    db: &Database<impl AsRef<[GeneId]>>,
    ranking: &[(GeneId, f64)],
    universe: &[GeneId],
    options: &GseaOptions,
    routing: MultilevelRouting,
    choice: Projection,
    evidence: EdgePolicy,
) -> Result<(Vec<GseaResult>, GseaProfile)> {
    let start = Instant::now();
    db.validate()?;
    let mut profile = GseaProfile::default();
    crate::hardware::check()?;
    validate_options(options)?;
    for collection in &options.collections {
        if !db
            .sets()
            .iter()
            .any(|set| set.collection.as_str() == collection)
        {
            return Err(Error::Invalid(format!(
                "unknown GSEA collection {collection:?}"
            )));
        }
    }
    let ranking = Ranking::new(db.gene_count(), ranking, universe, options.weight)?;
    let mut by_size: BTreeMap<usize, Vec<GseaResult>> = BTreeMap::new();

    profile.ranking_seconds = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let index = RankIndex::project(db, &ranking, options, choice, &mut profile)?;
    let mut scratch = Vec::new();
    for (i, set) in db.sets().iter().enumerate() {
        let hits = if let Some(index) = &index {
            &index.positions[index.offsets[i]..index.offsets[i + 1]]
        } else {
            if !options.collections.is_empty()
                && !options
                    .collections
                    .iter()
                    .any(|c| c == set.collection.as_str())
            {
                continue;
            }
            scratch.clear();
            scratch.extend(
                set.members
                    .as_ref()
                    .iter()
                    .filter_map(|&gene| ranking.position(gene)),
            );
            if scratch.len() > options.max_size {
                continue;
            }
            scratch.sort_unstable();
            &scratch[..]
        };
        if !(options.min_size..=options.max_size).contains(&hits.len())
            || hits.len() == ranking.genes.len()
        {
            continue;
        }
        let score = ranking.score(hits, options.score_type);
        let edges = if matches!(evidence, EdgePolicy::All) {
            leading_details(&ranking, hits, &score)
        } else {
            Vec::new()
        };
        by_size.entry(hits.len()).or_default().push(GseaResult {
            id: set.id.to_string(),
            collection: set.collection.to_string(),
            original_size: set.members.as_ref().len(),
            effective_size: hits.len(),
            ranking_size: ranking.genes.len(),
            es: score.es,
            nes: None,
            normalization_denominator: None,
            p_value: None,
            log_p_value: None,
            adjusted_p: None,
            log_adjusted_p: None,
            evidence_omitted: !matches!(evidence, EdgePolicy::All),
            leading_edge: edges.iter().map(|edge| edge.id).collect(),
            leading_edge_details: edges,
            permutations: options.permutations,
            tail_samples: 0,
            extreme_samples: 0,
            screen_extreme_samples: None,
            conditional_lognormal: false,
            product_skew_adjusted: false,
            replicate_log_moments: None,
            diagnostic_uniform: None,
            edge_strata: 0,
            diagnostic_log_lower: None,
            diagnostic_log_upper: None,
            monte_carlo_se: None,
            log_monte_carlo_se: None,
            zero_exceedance_upper_bound: None,
            levels: 0,
            evaluations: 0,
            multilevel_replicates_completed: 0,
            multilevel_replicates_nonzero: 0,
            reused_multilevel_estimate: false,
            tied_adjacent_ranks: ranking.ties,
            zero_weight_fallback: score.weights == Weights::Uniform && options.weight != 0.0,
            inference_route: GseaInferenceRoute::None,
            computation_outcome: GseaComputationOutcome::UnavailableDirection,
            uncertainty_reliability: GseaUncertaintyReliability::Unavailable,
            status: GseaStatus::NoScoreDirection,
        });
    }

    drop(index);
    profile.projection_seconds = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let mut groups: Vec<_> = by_size.into_iter().collect();
    let mut workers = options.threads.min(groups.len());
    if let Some((max_size, _)) = groups.last() {
        let size = *max_size;
        // Estimate retained null scores, Floyd sampler entries, and (when eligible)
        // both generations of splitting particles. Shared ranking and result storage
        // have separate lifetimes and are outside this scratch budget.
        let mut bytes_per_worker = 64_usize
            .saturating_mul(1024)
            .saturating_add(options.permutations.saturating_mul(8))
            .saturating_add(size.saturating_mul(40));
        if options.method == GseaMethod::Multilevel {
            let particle_memberships = size
                .saturating_mul(options.multilevel.particles)
                .saturating_mul(2)
                .min(options.multilevel.max_particle_memberships);
            bytes_per_worker = bytes_per_worker
                .saturating_add(particle_memberships.saturating_mul(8))
                .saturating_add(options.multilevel.particles.saturating_mul(64));
        }
        workers = workers.min(options.max_workspace_bytes / bytes_per_worker);
        profile.worker_scratch_bytes = bytes_per_worker.saturating_mul(workers);
        if workers == 0 {
            return Err(Error::Invalid("estimated GSEA null workspace exceeds the configured memory limit; reduce threads or permutations or raise the limit".into()));
        }
    }
    profile.workers = workers;
    if workers <= 1 {
        infer_groups(&ranking, options, routing, &mut groups)?;
    } else {
        // Largest estimated job first. A size and both independent RNG
        // streams always stay together. Restore size order before adjustment.
        let cost = |(size, rows): &(usize, Vec<GseaResult>)| {
            size.saturating_mul(options.permutations.saturating_add(
                if options.method == GseaMethod::Multilevel {
                    rows.len().saturating_mul(options.multilevel.particles)
                } else {
                    rows.len()
                },
            ))
        };
        groups.sort_by_key(|g| std::cmp::Reverse(cost(g)));
        let mut batches: Vec<_> = (0..workers).map(|_| (0usize, Vec::new())).collect();
        for group in groups.drain(..) {
            let (load, batch) = batches.iter_mut().min_by_key(|b| b.0).unwrap();
            *load = load.saturating_add(cost(&group));
            batch.push(group);
        }
        std::thread::scope(|scope| -> Result<()> {
            let mut pending = Vec::with_capacity(workers);
            for (_, batch) in &mut batches {
                let ranking = &ranking;
                pending.push(std::thread::Builder::new().spawn_scoped(scope, move || {
                    infer_groups(ranking, options, routing, batch)
                })?);
            }
            for worker in pending {
                worker
                    .join()
                    .map_err(|_| Error::Invalid("GSEA worker panicked".into()))??;
            }
            Ok(())
        })?;
        groups.extend(batches.into_iter().flat_map(|(_, batch)| batch));
        groups.sort_unstable_by_key(|g| g.0);
    }
    profile.inference_seconds = start.elapsed().as_secs_f64();
    let start = Instant::now();
    let mut results: Vec<_> = groups.into_iter().flat_map(|(_, rows)| rows).collect();
    adjust_results(&mut results, options.adjustment)?;
    results.sort_by(|left, right| {
        left.collection
            .cmp(&right.collection)
            .then_with(|| left.id.cmp(&right.id))
    });
    profile.correction_seconds = start.elapsed().as_secs_f64();
    let start = Instant::now();
    if let EdgePolicy::Significant(p) = evidence {
        for row in &mut results {
            if p > 0. && row.log_adjusted_p.is_some_and(|log| log <= p.ln()) {
                let i = db
                    .sets()
                    .binary_search_by(|s| {
                        (s.collection.as_str(), s.id.as_str())
                            .cmp(&(row.collection.as_str(), row.id.as_str()))
                    })
                    .map_err(|_| Error::Invalid("missing projected term".into()))?;
                scratch.clear();
                scratch.extend(
                    db.sets()[i]
                        .members
                        .as_ref()
                        .iter()
                        .filter_map(|&g| ranking.position(g)),
                );
                scratch.sort_unstable();
                row.leading_edge_details = leading_details(
                    &ranking,
                    &scratch,
                    &ranking.score(&scratch, options.score_type),
                );
                row.leading_edge = row.leading_edge_details.iter().map(|g| g.id).collect();
                row.evidence_omitted = false;
            }
        }
    }
    profile.eligible_terms = results.len();
    profile.evidence_seconds = start.elapsed().as_secs_f64();
    Ok((results, profile))
}

fn adjust_results(results: &mut [GseaResult], adjustment: Adjustment) -> Result<()> {
    // Keep unreported hypotheses in the selected family with a neutral rank.
    let mut family: Vec<_> = results
        .iter()
        .map(|result| result.log_p_value.unwrap_or(0.0))
        .collect();
    adjust(&mut family, adjustment)?;
    for (result, adjusted) in results.iter_mut().zip(family) {
        result.log_adjusted_p = result.log_p_value.map(|_| adjusted);
        result.adjusted_p = result.log_adjusted_p.map(f64::exp).filter(|&p| p > 0.0);
    }
    Ok(())
}

fn infer_groups(
    ranking: &Ranking,
    options: &GseaOptions,
    routing: MultilevelRouting,
    groups: &mut [(usize, Vec<GseaResult>)],
) -> Result<()> {
    let mut sampler = Sampler::default();
    let mut scores = Vec::new();
    for (size, results) in groups {
        let size = *size;
        // Any call reuses only its own size-matched null. The stream depends on
        // the ranking identity, scoring convention, seed and algorithm revision.
        let stream = ranking.identity ^ mix(size as u64) ^ options.score_type as u64;
        let seed = mix(options.seed ^ stream);
        let mut rng = Rng(seed);
        scores.clear();
        scores
            .try_reserve_exact(options.permutations)
            .map_err(|_| Error::Invalid("could not allocate GSEA permutation scores".into()))?;
        // Keep the original permutation stream for estimation and NES. Draw
        // the routing sample separately, recycling the sorted-score buffer.
        if options.method == GseaMethod::Multilevel
            && matches!(routing, MultilevelRouting::Adaptive)
        {
            let mut screen = Rng(mix(seed ^ 0x7363_7265_656e_0001));
            for _ in 0..options.permutations {
                let hits = sampler.sample(ranking.genes.len(), size, &mut screen);
                scores.push(ranking.inference_score(ranking.score(hits, options.score_type).es));
            }
            scores.sort_unstable_by(f64::total_cmp);
            let null = Null::new(&scores, options.score_type);
            for row in results.iter_mut() {
                let value = ranking.inference_score(row.es);
                let sign = match options.score_type {
                    ScoreType::Standard if value == 0. => continue,
                    ScoreType::Negative => -1.,
                    ScoreType::Positive => 1.,
                    ScoreType::Standard => value.signum(),
                };
                row.screen_extreme_samples = Some(null.tail(sign, value).1);
            }
            scores.clear();
        }
        for _ in 0..options.permutations {
            let hits = sampler.sample(ranking.genes.len(), size, &mut rng);
            scores.push(ranking.inference_score(ranking.score(hits, options.score_type).es));
        }
        scores.sort_unstable_by(f64::total_cmp);
        let null = Null::new(&scores, options.score_type);
        let mut estimates = BTreeMap::new();
        for result in results {
            let observed = ranking.inference_score(result.es);
            let sign = match options.score_type {
                ScoreType::Standard if observed == 0.0 => continue,
                ScoreType::Standard => observed.signum(),
                ScoreType::Positive => 1.0,
                ScoreType::Negative => -1.0,
            };
            let (tail_count, extreme_count, denominator) = null.tail(sign, observed);
            result.tail_samples = tail_count;
            result.extreme_samples = extreme_count;
            if denominator > 0.0 {
                result.normalization_denominator = Some(denominator);
                result.nes = Some(result.es / denominator);
            }
            let diagnostic = matches!(routing, MultilevelRouting::Diagnostic { .. });
            result.inference_route = GseaInferenceRoute::Permutation;
            if tail_count == 0 && !diagnostic {
                result.status = GseaStatus::InsufficientNullTail;
                result.computation_outcome = GseaComputationOutcome::InsufficientTailDraws;
                continue;
            }
            let simple = (extreme_count + 1) as f64 / (tail_count + 1) as f64;
            if extreme_count == 0 && tail_count > 0 {
                result.zero_exceedance_upper_bound =
                    Some(-(0.05_f64.ln() / tail_count as f64).exp_m1());
            }
            // A one-sided zero threshold is attained by every draw. A
            // pilot cannot improve on this known probability of one.
            // 25 exceedances give a plug-in relative error at most 1/sqrt(25).
            if options.method == GseaMethod::Multilevel
                && observed != 0.
                && (diagnostic
                    || result
                        .screen_extreme_samples
                        .is_some_and(|k| k < SCREEN_MIN_EXCEEDANCES))
            {
                result.inference_route = GseaInferenceRoute::Multilevel;
                let target = sign * observed;
                let key = (sign.is_sign_positive(), target.to_bits());
                result.reused_multilevel_estimate = estimates.contains_key(&key);
                let estimate = estimates.entry(key).or_insert_with(|| {
                    let estimate_seed = mix(seed ^ observed.to_bits() ^ 0x22dc_42e9_af24_461b);
                    let pilot_seed = match routing {
                        MultilevelRouting::Diagnostic {
                            fixed_pilot_seed: Some(fixed),
                        } => mix(fixed ^ stream ^ observed.to_bits() ^ 0x9bf8_b703_93a3_d281),
                        _ => estimate_seed,
                    };
                    multilevel(
                        ranking,
                        size,
                        target,
                        sign,
                        options.score_type,
                        SplittingSeeds {
                            estimation: estimate_seed,
                            pilot: pilot_seed,
                        },
                        options.multilevel,
                    )
                });
                result.edge_strata = estimate.strata;
                result.conditional_lognormal =
                    estimate.moments.is_some() && estimate.replicates_completed >= 3;
                result.product_skew_adjusted = estimate.product_skew_adjusted;
                result.replicate_log_moments = estimate.moments;
                result.diagnostic_uniform = estimate.uniform;
                result.levels = estimate.levels;
                result.evaluations = estimate.evaluations;
                result.multilevel_replicates_completed = estimate.replicates_completed;
                result.multilevel_replicates_nonzero = estimate.replicates_nonzero;
                result.status = estimate.status;
                result.computation_outcome = estimate.outcome;
                result.log_monte_carlo_se = estimate.relative_se;
                if let Some(log_p) = estimate.log_p {
                    result.set_log_p(log_p);
                    result.uncertainty_reliability = if estimate.levels == 0 {
                        GseaUncertaintyReliability::BinomialDiagnostic
                    } else {
                        GseaUncertaintyReliability::ExperimentalDeltaMethod
                    };
                    if let Some((lo, hi)) = estimate.bounds {
                        result.diagnostic_log_lower = Some(lo);
                        result.diagnostic_log_upper = Some(hi);
                    }
                    result.monte_carlo_se = result
                        .p_value
                        .zip(estimate.relative_se)
                        .map(|(p, se)| p * se);
                }
            } else {
                if extreme_count == 0 {
                    result.status = GseaStatus::PermutationResolutionLimit;
                    result.computation_outcome = GseaComputationOutcome::PermutationResolution;
                } else {
                    result.status = GseaStatus::Simple;
                    result.computation_outcome = GseaComputationOutcome::Estimated;
                }
                result.p_value = Some(simple);
                result.log_p_value = Some(simple.ln());
                if (1..tail_count).contains(&extreme_count) {
                    let proportion = extreme_count as f64 / tail_count as f64;
                    result.monte_carlo_se =
                        Some((proportion * (1.0 - proportion) / tail_count as f64).sqrt());
                }
                if result.monte_carlo_se.is_some() || result.zero_exceedance_upper_bound.is_some() {
                    result.uncertainty_reliability = GseaUncertaintyReliability::BinomialDiagnostic;
                }
            }
        }
    }
    Ok(())
}

pub(crate) fn validate_options(options: &GseaOptions) -> Result<()> {
    let ml = options.multilevel;
    if options.max_workspace_bytes == 0
        || !(1..=64).contains(&options.threads)
        || options.min_size == 0
        || options.max_size < options.min_size
        || options.weight < 0.0
        || !options.weight.is_finite()
        || !(1..=10_000_000).contains(&options.permutations)
        || (options.method == GseaMethod::Multilevel
            && (!(8..=10_000).contains(&ml.particles)
                || !(2..=100).contains(&ml.replicates)
                || !(1..=10_000).contains(&ml.moves)
                || !(1..=100).contains(&ml.max_levels)
                || ml.max_evaluations == 0
                || ml.max_particle_memberships == 0))
    {
        return Err(Error::Invalid("invalid GSEA execution options".into()));
    }
    Ok(())
}

struct Ranking {
    genes: Vec<(GeneId, f64)>,
    ranks: Vec<usize>,
    weights: Vec<f64>,
    log_abs: Vec<f64>,
    exponent: f64,
    ties: usize,
    identity: u64,
}

impl Ranking {
    fn new(
        gene_count: usize,
        ranking: &[(GeneId, f64)],
        universe: &[GeneId],
        exponent: f64,
    ) -> Result<Self> {
        if ranking.len() != universe.len() {
            return Err(Error::Invalid(format!(
                "ranking has {} rows but the explicit universe has {} genes",
                ranking.len(),
                universe.len()
            )));
        }
        if ranking.len() < 2 {
            return Err(Error::Invalid(
                "GSEA requires at least two ranked genes".into(),
            ));
        }
        let mut ranks = vec![usize::MAX; gene_count];
        for &id in universe {
            let item = ranks
                .get_mut(id as usize)
                .ok_or_else(|| Error::Invalid(format!("unknown GSEA universe gene {id}")))?;
            if *item != usize::MAX {
                return Err(Error::Invalid(format!("duplicate GSEA universe gene {id}")));
            }
            *item = usize::MAX - 1;
        }
        let mut genes = ranking.to_vec();
        for (_, score) in &mut genes {
            if !score.is_finite() {
                return Err(Error::Invalid("GSEA statistics must be finite".into()));
            }
            if *score == 0.0 {
                *score = 0.0;
            }
        }
        genes.sort_unstable_by(|(ga, a), (gb, b)| b.total_cmp(a).then_with(|| ga.cmp(gb)));
        if genes[0].1 == genes[genes.len() - 1].1 {
            return Err(Error::Invalid("GSEA statistics are all identical".into()));
        }
        let mut identity = mix(exponent.to_bits() ^ 0x738c_6449_eedf_b870);
        for (position, &(id, score)) in genes.iter().enumerate() {
            let item = ranks
                .get_mut(id as usize)
                .ok_or_else(|| Error::Invalid(format!("unknown GSEA ranked gene {id}")))?;
            if *item != usize::MAX - 1 {
                return Err(Error::Invalid(format!(
                    "GSEA ranked gene {id} is duplicated or absent from the universe"
                )));
            }
            *item = position;
            identity = mix(mix(identity ^ id as u64) ^ score.to_bits());
        }
        let log_abs: Vec<_> = genes.iter().map(|&(_, score)| score.abs().ln()).collect();
        let top = log_abs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let weights = log_abs
            .iter()
            .map(|&weight| {
                if exponent == 0.0 {
                    1.0
                } else {
                    ((weight - top) * exponent).exp()
                }
            })
            .collect();
        let ties = genes
            .windows(2)
            .filter(|pair| pair[0].1 == pair[1].1)
            .count();
        Ok(Self {
            genes,
            ranks,
            weights,
            log_abs,
            exponent,
            ties,
            identity,
        })
    }

    fn position(&self, gene: GeneId) -> Option<usize> {
        self.ranks
            .get(gene as usize)
            .copied()
            .filter(|&pos| pos < self.genes.len())
    }

    fn inference_score(&self, raw: f64) -> f64 {
        if self.exponent == 0.0 {
            return raw;
        }
        // Use a transitive discrete order for weighted inference. Accumulated
        // floating-point error can split an exact atom at an inclusive boundary.
        // Raw ES and leading-edge calculation still use the original score.
        const SCALE: f64 = (1_u64 << 42) as f64;
        let rounded = (raw * SCALE).round() / SCALE;
        if rounded == 0.0 { 0.0 } else { rounded }
    }

    fn score(&self, hits: &[usize], score_type: ScoreType) -> Score {
        let mut weights = Weights::Global;
        let mut sum: f64 = hits.iter().map(|&pos| weights.at(self, pos)).sum();
        // A single global scale can underflow for sets far below the largest
        // ranks. Renormalize those sets independently before forming ratios.
        if sum < f64::MIN_POSITIVE * 1024.0 {
            let top = hits
                .iter()
                .map(|&pos| self.log_abs[pos])
                .fold(f64::NEG_INFINITY, f64::max);
            if top.is_finite() {
                weights = Weights::Local(top);
            } else {
                weights = Weights::Uniform;
            }
            sum = hits.iter().map(|&pos| weights.at(self, pos)).sum();
        }
        if self.exponent == 0.0 || weights == Weights::Uniform {
            let misses = (self.genes.len() - hits.len()) as i64;
            let members = hits.len() as i64;
            let mut extrema = Extrema::new(0_i64);
            for (index, &position) in hits.iter().enumerate() {
                let missed = (position - index) as i64 * members;
                let bottom = index as i64 * misses - missed;
                extrema.update(bottom, bottom + misses, index);
            }
            return extrema.score(score_type, (misses * members) as f64, weights, sum);
        }
        let misses = (self.genes.len() - hits.len()) as f64;
        let mut cumulative = 0.0;
        let mut extrema = Extrema::new(0.0);
        for (index, &position) in hits.iter().enumerate() {
            let missed = (position - index) as f64 / misses;
            let bottom = cumulative / sum - missed;
            cumulative += weights.at(self, position);
            extrema.update(bottom, cumulative / sum - missed, index);
        }
        extrema.score(score_type, 1.0, weights, sum)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Weights {
    Global,
    Local(f64),
    Uniform,
}

impl Weights {
    fn at(self, ranking: &Ranking, at: usize) -> f64 {
        match self {
            Self::Global => ranking.weights[at],
            Self::Local(top) => ((ranking.log_abs[at] - top) * ranking.exponent).exp(),
            Self::Uniform => 1.0,
        }
    }
}

struct Extrema<T> {
    maximum: T,
    minimum: T,
    peak: usize,
    trough: usize,
}

impl<T: Copy + PartialOrd + ScoreNumber> Extrema<T> {
    fn new(zero: T) -> Self {
        Self {
            maximum: zero,
            minimum: zero,
            peak: 0,
            trough: 0,
        }
    }

    fn update(&mut self, bottom: T, top: T, index: usize) {
        if top > self.maximum {
            self.maximum = top;
            self.peak = index;
        }
        if bottom < self.minimum {
            self.minimum = bottom;
            self.trough = index;
        }
    }

    fn score(
        self,
        convention: ScoreType,
        scale: f64,
        weights: Weights,
        total_weight: f64,
    ) -> Score {
        let max = self.maximum.value() / scale;
        let min = self.minimum.value() / scale;
        let (es, edge) = match convention {
            ScoreType::Positive => (max, Edge::Prefix(self.peak)),
            ScoreType::Negative => (min, Edge::Suffix(self.trough)),
            ScoreType::Standard => match T::compare_magnitudes(self.maximum, self.minimum) {
                Ordering::Greater => (max, Edge::Prefix(self.peak)),
                Ordering::Less => (min, Edge::Suffix(self.trough)),
                Ordering::Equal => (0.0, Edge::None),
            },
        };
        Score {
            es,
            edge,
            weights,
            total_weight,
        }
    }
}

trait ScoreNumber {
    fn value(self) -> f64;
    fn compare_magnitudes(positive: Self, negative: Self) -> Ordering;
}

impl ScoreNumber for f64 {
    fn value(self) -> f64 {
        self
    }

    fn compare_magnitudes(positive: Self, negative: Self) -> Ordering {
        const WEIGHTED_TIE_TOLERANCE: f64 = 32.0 * f64::EPSILON;
        if (positive + negative).abs() <= WEIGHTED_TIE_TOLERANCE {
            Ordering::Equal
        } else {
            positive.total_cmp(&-negative)
        }
    }
}

impl ScoreNumber for i64 {
    fn value(self) -> f64 {
        self as f64
    }

    fn compare_magnitudes(positive: Self, negative: Self) -> Ordering {
        positive.cmp(&-negative)
    }
}

enum Edge {
    None,
    Prefix(usize),
    Suffix(usize),
}

impl Edge {
    fn iter<'a>(&self, hits: &'a [usize]) -> impl Iterator<Item = usize> + 'a {
        let (slice, reverse) = match *self {
            Self::None => (&hits[..0], false),
            Self::Prefix(peak) => (&hits[..=peak], false),
            Self::Suffix(trough) => (&hits[trough..], true),
        };
        (0..slice.len()).map(move |index| {
            if reverse {
                slice[slice.len() - 1 - index]
            } else {
                slice[index]
            }
        })
    }
}

struct Score {
    es: f64,
    edge: Edge,
    weights: Weights,
    total_weight: f64,
}

struct Null<'a> {
    negative: &'a [f64],
    positive: &'a [f64],
    negative_mean: f64,
    positive_mean: f64,
}

impl<'a> Null<'a> {
    fn new(sorted: &'a [f64], score_type: ScoreType) -> Self {
        let (negative, positive) = match score_type {
            ScoreType::Standard => (
                &sorted[..sorted.partition_point(|&es| es < 0.0)],
                &sorted[sorted.partition_point(|&es| es <= 0.0)..],
            ),
            ScoreType::Negative => (sorted, &sorted[..0]),
            ScoreType::Positive => (&sorted[..0], sorted),
        };
        Self {
            negative,
            positive,
            negative_mean: -negative.iter().sum::<f64>() / negative.len().max(1) as f64,
            positive_mean: positive.iter().sum::<f64>() / positive.len().max(1) as f64,
        }
    }

    fn tail(&self, sign: f64, observed: f64) -> (usize, usize, f64) {
        if sign < 0.0 {
            (
                self.negative.len(),
                self.negative.partition_point(|&es| es <= observed),
                self.negative_mean,
            )
        } else {
            (
                self.positive.len(),
                self.positive.len() - self.positive.partition_point(|&es| es < observed),
                self.positive_mean,
            )
        }
    }
}

// SplitMix64, with rejection rather than modulo reduction for bounded draws.
struct Rng(u64);

fn mix(mut value: u64) -> u64 {
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

impl Rng {
    fn below(&mut self, upper: usize) -> usize {
        debug_assert!(upper > 0);
        let bound = upper as u64;
        let threshold = bound.wrapping_neg() % bound;
        loop {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let draw = mix(self.0);
            if draw >= threshold {
                return (draw % bound) as usize;
            }
        }
    }
}

#[derive(Default)]
struct Sampler {
    selected: HashSet<usize>,
    sorted: Vec<usize>,
}

impl Sampler {
    fn sample(&mut self, n: usize, k: usize, rng: &mut Rng) -> &[usize] {
        self.selected.clear();
        self.sorted.clear();
        // Floyd's sampler is O(min(k, n-k)) expected draws. Dense complements
        // materialize O(k) positions because each score must visit every hit.
        let small = k.min(n - k);
        for end in n - small..n {
            let value = rng.below(end + 1);
            if !self.selected.insert(value) {
                self.selected.insert(end);
            }
        }
        if small == k {
            self.sorted.extend(self.selected.iter().copied());
            self.sorted.sort_unstable();
        } else {
            self.sorted
                .extend((0..n).filter(|position| !self.selected.contains(position)));
        }
        &self.sorted
    }
}

#[derive(Clone)]
struct Particle {
    hits: Vec<usize>,
    score: f64,
}

struct Splitting<'a> {
    ranking: &'a Ranking,
    size: usize,
    sign: f64,
    score_type: ScoreType,
    options: MultilevelOptions,
    evaluations: usize,
    sampler: Sampler,
}

impl Splitting<'_> {
    fn evaluate(&mut self, hits: &[usize]) -> std::result::Result<f64, GseaComputationOutcome> {
        self.count()?;
        Ok(self.sign
            * self
                .ranking
                .inference_score(self.ranking.score(hits, self.score_type).es))
    }

    fn count(&mut self) -> std::result::Result<(), GseaComputationOutcome> {
        if self.evaluations == self.options.max_evaluations {
            return Err(GseaComputationOutcome::EvaluationBudgetExhausted);
        }
        self.evaluations += 1;
        Ok(())
    }

    fn population(
        &mut self,
        rng: &mut Rng,
    ) -> std::result::Result<Vec<Particle>, GseaComputationOutcome> {
        let mut population = Vec::with_capacity(self.options.particles);
        while population.len() < self.options.particles {
            self.count()?;
            let hits = self
                .sampler
                .sample(self.ranking.genes.len(), self.size, rng);
            let score = self.sign
                * self
                    .ranking
                    .inference_score(self.ranking.score(hits, self.score_type).es);
            if self.score_type != ScoreType::Standard || score > 0.0 {
                population.push(Particle {
                    hits: hits.to_vec(),
                    score,
                });
            }
        }
        Ok(population)
    }

    fn transition(
        &mut self,
        survivors: &[Particle],
        cut: f64,
        rng: &mut Rng,
        next: &mut Vec<Particle>,
    ) -> std::result::Result<(), GseaComputationOutcome> {
        next.resize_with(self.options.particles, || Particle {
            hits: Vec::new(),
            score: 0.,
        });
        // Equal-weight systematic resampling gives each parent floor(N/m)
        // or ceil(N/m) children and expectation N/m. A shared random offset
        // removes avoidable multinomial drift without duplicating RNG streams.
        let n = self.ranking.genes.len();
        // A positive peak above cut requires a hit in this prefix. A
        // negative trough gives the corresponding suffix after reversal.
        // At less than one expected proposal per absent rank per generation,
        // mix in local swaps once even visiting that window is unlikely.
        let window = self.size + ((1. - cut) * (n - self.size) as f64).floor() as usize;
        let narrow = n - self.size > self.options.particles * self.options.moves
            && window <= n / self.options.moves;
        let begin = if self.sign > 0. { 0 } else { n - window };
        let edge = begin..begin + window;
        // A peak can occur before the last hit. Its remaining hits have
        // total normalized weight below 1-cut, so any of them can be far
        // from the edge, including zero-weight genes. Their possible ranks
        // form a contiguous band about zero in the sorted ranking. Keep
        // this band disjoint from the edge to sample their union uniformly.
        let light = if narrow && self.ranking.exponent > 0. {
            let bound = self.size as f64 * (1. - cut);
            let weights = &self.ranking.weights;
            let zero = self.ranking.genes.partition_point(|&(_, x)| x > 0.);
            let lo = weights[..zero].partition_point(|&w| w > bound);
            let hi = zero + weights[zero..].partition_point(|&w| w <= bound);
            if self.sign > 0. {
                lo.max(window)..hi
            } else {
                lo..hi.min(n - window)
            }
        } else {
            0..0
        };
        let offset = rng.below(survivors.len());
        for (child, particle) in next.iter_mut().enumerate() {
            let parent = (child * survivors.len() + offset) / self.options.particles;
            // Copy into the previous generation's buffers only after all of
            // its parents have been consumed. Draw order is unchanged.
            particle.hits.clone_from(&survivors[parent].hits);
            particle.score = survivors[parent].score;
            for _ in 0..self.options.moves {
                // Make the move lazy so the restricted chain is aperiodic,
                // including on very small universes.
                if rng.below(4) == 0 {
                    continue;
                }
                let hit_index = rng.below(self.size);
                let replacing = if narrow && rng.below(2) == 0 {
                    // Both endpoints must lie in the fixed union. Outside
                    // endpoints and occupied proposals are self-loops, so
                    // every accepted swap and its reverse have equal mass.
                    // A large low-weight band can swamp the edge. Mix a
                    // separate symmetric edge-only proposal so the hit
                    // defining the peak also moves at narrow thresholds.
                    let include_light = light.is_empty() || rng.below(2) == 0;
                    let slot = rng.below(window + if include_light { light.len() } else { 0 });
                    let candidate = if slot < window {
                        begin + slot
                    } else {
                        light.start + (slot - window)
                    };
                    let old = particle.hits[hit_index];
                    if !(edge.contains(&old) || (include_light && light.contains(&old)))
                        || particle.hits.binary_search(&candidate).is_ok()
                    {
                        continue;
                    }
                    candidate
                } else {
                    complement_position(&particle.hits, rng.below(n - self.size))
                };
                let original = particle.hits.remove(hit_index);
                let position = particle.hits.partition_point(|&hit| hit < replacing);
                particle.hits.insert(position, replacing);
                let score = self.evaluate(&particle.hits)?;
                if score > cut {
                    particle.score = score;
                } else {
                    particle.hits.remove(position);
                    particle.hits.insert(hit_index, original);
                }
            }
        }
        Ok(())
    }

    fn pilot(
        &mut self,
        target: f64,
        rng: &mut Rng,
    ) -> std::result::Result<Vec<f64>, GseaComputationOutcome> {
        let mut population = self.population(rng)?;
        let mut next = Vec::new();
        let mut levels = Vec::new();
        loop {
            population.sort_unstable_by(|a, b| a.score.total_cmp(&b.score));
            let cut = population[(population.len() - 1) / 2].score;
            if cut >= target {
                return Ok(levels);
            }
            if levels.len() == self.options.max_levels {
                return Err(GseaComputationOutcome::LevelBudgetExhausted);
            }
            // A strict threshold keeps whole groups of equal scores together.
            // The final event separately uses the observed inclusive threshold.
            let mut start = population.partition_point(|p| p.score <= cut);
            if start == population.len() {
                // A tied maximum may occupy the median. Advance to the last
                // strictly lower score, preserving the entire maximum plateau.
                start = population.partition_point(|p| p.score < cut);
                if start == 0 {
                    return Err(GseaComputationOutcome::PilotStalled);
                }
            }
            let cut = population[start - 1].score;
            levels.push(cut);
            self.transition(&population[start..], cut, rng, &mut next)?;
            std::mem::swap(&mut population, &mut next);
        }
    }

    fn replicate(
        &mut self,
        levels: &[f64],
        target: f64,
        rng: &mut Rng,
    ) -> std::result::Result<f64, GseaComputationOutcome> {
        let mut population = self.population(rng)?;
        let mut next = Vec::new();
        let mut log_probability = 0.0;
        for &cut in levels {
            // Stable compaction without dropping the other hit buffers.
            let mut count = 0;
            for i in 0..population.len() {
                if population[i].score > cut {
                    population.swap(count, i);
                    count += 1;
                }
            }
            if count == 0 {
                return Ok(f64::NEG_INFINITY);
            }
            log_probability += (count as f64 / self.options.particles as f64).ln();
            self.transition(&population[..count], cut, rng, &mut next)?;
            std::mem::swap(&mut population, &mut next);
        }
        let extreme = population.iter().filter(|p| p.score >= target).count();
        Ok(log_probability + (extreme as f64 / population.len() as f64).ln())
    }
}

/// Map a zero-based position in the complement to a position in the full set.
/// For a hit at hits[i], exactly hits[i] - i misses precede the hit.
fn complement_position(hits: &[usize], missing_rank: usize) -> usize {
    let (mut lower, mut upper) = (0, hits.len());
    while lower < upper {
        let mid = lower + (upper - lower) / 2;
        if hits[mid] - mid <= missing_rank {
            lower = mid + 1;
        } else {
            upper = mid;
        }
    }
    missing_rank + lower
}

/// A subset whose oriented peak reaches t > 1/2 must have at least
/// one hit in the first k + floor((1-t)(n-k)) oriented positions.
/// If j hits are in that window, every other hit has normalized
/// weight at most (1-t). The total weight is at most j/t in global
/// units, since each hit in the window weighs at most one.
struct EdgeStratum {
    edge: std::ops::Range<usize>,
    light: std::ops::Range<usize>,
    early: usize,
    mass: f64,
}

fn combinations(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.;
    }
    (0..k).fold(1., |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

impl Splitting<'_> {
    fn strata(&self, target: f64) -> Vec<EdgeStratum> {
        let n = self.ranking.genes.len();
        let k = self.size;
        // Pad outwards by a full inference grid unit, including roundoff
        // in both the oriented walk and its reversal for k <= 3.
        let t = target - 2f64.powi(-42);
        if self.score_type != ScoreType::Standard
            || !(2..=3).contains(&k)
            || self.ranking.exponent == 0.
            || t <= 0.5
            || n - k <= self.options.particles
        {
            return Vec::new();
        }
        let width = k + ((1. - t) * (n - k) as f64).floor() as usize;
        if width > n / self.options.moves || width > n / 2 {
            return Vec::new();
        }
        let edge = if self.sign > 0. {
            0..width
        } else {
            n - width..n
        };
        let zero = self.ranking.genes.partition_point(|&(_, x)| x > 0.);
        let w = &self.ranking.weights;
        let mut strata = Vec::new();
        for early in 1..=k {
            let limit = early as f64 * (1. - t) / t;
            let lo = w[..zero].partition_point(|&x| x > limit);
            let hi = zero + w[zero..].partition_point(|&x| x <= limit);
            let light = if self.sign > 0. {
                lo.max(width)..hi
            } else {
                lo..hi.min(n - width)
            };
            let mass = combinations(width, early) * combinations(light.len(), k - early)
                / combinations(n, k);
            if mass > 0. {
                strata.push(EdgeStratum {
                    edge: edge.clone(),
                    light,
                    early,
                    mass,
                });
            }
        }
        strata
    }

    fn stratum_hits(
        &mut self,
        stratum: &EdgeStratum,
        target: f64,
        rng: &mut Rng,
    ) -> std::result::Result<usize, GseaComputationOutcome> {
        let mut hits = Vec::with_capacity(self.size);
        let mut extreme = 0;
        let m = self.options.particles * self.options.moves;
        for _ in 0..m {
            hits.clear();
            for (range, count) in [
                (&stratum.edge, stratum.early),
                (&stratum.light, self.size - stratum.early),
            ] {
                if count > 0 {
                    hits.extend(
                        self.sampler
                            .sample(range.len(), count, rng)
                            .iter()
                            .map(|&i| range.start + i),
                    );
                }
            }
            if self.sign < 0. {
                hits.sort_unstable();
            }
            extreme += usize::from(self.evaluate(&hits)? >= target);
        }
        Ok(extreme)
    }

    // A wide band of small weights can make a stratum almost entirely
    // misses. Check efficiency on a separate pilot, never on the estimates.
    fn screened_strata(&mut self, target: f64, seed: u64) -> Vec<EdgeStratum> {
        let strata = self.strata(target);
        let m = self.options.particles * self.options.moves;
        let minimum_work =
            m.saturating_mul(strata.len() + (strata.len() + 1) * self.options.replicates);
        if minimum_work > self.options.max_evaluations || m < SCREEN_MIN_EXCEEDANCES {
            return Vec::new();
        }
        let mut rng = Rng(mix(seed ^ 0x5354_5241_5441_5049));
        for stratum in &strata {
            if !matches!(self.stratum_hits(stratum,target,&mut rng), Ok(hits) if hits>=SCREEN_MIN_EXCEEDANCES)
            {
                return Vec::new();
            }
        }
        strata
    }

    fn stratified(
        &mut self,
        strata: &[EdgeStratum],
        target: f64,
        rng: &mut Rng,
    ) -> std::result::Result<f64, GseaComputationOutcome> {
        // The number of proposals to obtain m eligible signs has mean
        // m/P(sign). Multiply by an independent estimate of the numerator.
        let m = self.options.particles * self.options.moves;
        let mut eligible = 0;
        let start = self.evaluations;
        while eligible < m {
            self.count()?;
            let hits = self
                .sampler
                .sample(self.ranking.genes.len(), self.size, rng);
            let score = self
                .ranking
                .inference_score(self.ranking.score(hits, self.score_type).es);
            eligible += usize::from(self.sign * score > 0.);
        }
        let inverse = (self.evaluations - start) as f64 / m as f64;
        let mut numerator = 0.;
        for stratum in strata {
            let extreme = self.stratum_hits(stratum, target, rng)?;
            numerator += stratum.mass * extreme as f64 / m as f64;
        }
        Ok((inverse * numerator).ln())
    }
}

struct MultilevelEstimate {
    strata: usize,
    moments: Option<[f64; 2]>,
    product_skew_adjusted: bool,
    uniform: Option<f64>,
    status: GseaStatus,
    outcome: GseaComputationOutcome,
    levels: usize,
    evaluations: usize,
    replicates_completed: usize,
    replicates_nonzero: usize,
    log_p: Option<f64>,
    relative_se: Option<f64>,
    bounds: Option<(f64, f64)>,
}

// Invert the randomized probability integral transform on the lattice.
// Normalize masses relative to the observed count to avoid factorials.
// The reporting rule requires relative SE <= 1/2, or X >= ceil(4n/(n+4)).
fn binomial_log_bounds(k: usize, n: usize, u: f64) -> (f64, f64) {
    let minimum = (4 * n).div_ceil(n + 4);
    let quantile = |alpha: f64| {
        let (mut left, mut right) = (0., 1.);
        for _ in 0..56 {
            let p = (left + right) / 2.;
            let odds = p / (1. - p);
            let mut below = 0.;
            let mut above = 0.;
            let mut mass = 1.;
            for i in (minimum..k).rev() {
                mass *= (i + 1) as f64 / ((n - i) as f64 * odds);
                below += mass;
                if !below.is_finite() || mass <= f64::EPSILON * below {
                    break;
                }
            }
            mass = 1.;
            for i in k..n {
                mass *= (n - i) as f64 * odds / (i + 1) as f64;
                above += mass;
                if !above.is_finite() || mass <= f64::EPSILON * above {
                    break;
                }
            }
            if (1. - alpha) * below + u > alpha * (1. + above) {
                left = p;
            } else {
                right = p;
            }
        }
        (left + right) / 2.
    };
    // Include the point estimate even at the endpoints of the support.
    let p = k as f64 / n as f64;
    let lower = if k == minimum && u <= 0.975 {
        // The conditional limit is zero. Keep the log serializable and
        // include every strictly positive representable probability.
        f64::from_bits(1)
    } else {
        quantile(0.975).min(p)
    };
    let upper = quantile(0.025).max(p);
    (lower.min(1f64.next_down()).ln(), upper.ln())
}

// With t = sqrt(df) tan(theta), the Student density is proportional
// to cos(theta)^(df-1). Integrate by reduction and invert the central mass.
fn t975(df: usize) -> f64 {
    let integral = |theta: f64| {
        let (sin, cos) = theta.sin_cos();
        let mut sum = if df % 2 == 1 { theta } else { sin };
        let mut power = if df % 2 == 1 { cos } else { cos * cos };
        for n in ((2 + ((df - 1) % 2))..df).step_by(2) {
            sum = (sin * power + (n - 1) as f64 * sum) / n as f64;
            power *= cos * cos;
        }
        sum
    };
    let (mut l, mut r) = (0., std::f64::consts::FRAC_PI_2);
    let target = 0.95 * integral(r);
    for _ in 0..56 {
        let mid = (l + r) / 2.;
        if integral(mid) < target {
            l = mid;
        } else {
            r = mid;
        }
    }
    (df as f64).sqrt() * ((l + r) / 2.).tan()
}

struct SplittingSeeds {
    estimation: u64,
    pilot: u64,
}

fn multilevel(
    ranking: &Ranking,
    size: usize,
    target: f64,
    sign: f64,
    score_type: ScoreType,
    seeds: SplittingSeeds,
    options: MultilevelOptions,
) -> MultilevelEstimate {
    let mut estimate = MultilevelEstimate {
        strata: 0,
        moments: None,
        product_skew_adjusted: false,
        uniform: None,
        status: GseaStatus::MultilevelBudget,
        outcome: GseaComputationOutcome::ParticleMembershipBudgetExhausted,
        levels: 0,
        evaluations: 0,
        replicates_completed: 0,
        replicates_nonzero: 0,
        log_p: None,
        relative_se: None,
        bounds: None,
    };
    if size.saturating_mul(options.particles).saturating_mul(2) > options.max_particle_memberships {
        return estimate;
    }
    let mut model = Splitting {
        ranking,
        size,
        sign,
        score_type,
        options,
        evaluations: 0,
        sampler: Sampler::default(),
    };
    // Pilot and estimation use distinct streams. With the pilot thresholds
    // fixed, unbiased systematic resampling and conditional invariant mutations give
    // a sequential Monte Carlo estimate of the sign-conditional event mass.
    let strata = model.screened_strata(target, seeds.pilot);
    estimate.strata = strata.len();
    let levels = if strata.is_empty() {
        match model.pilot(target, &mut Rng(mix(seeds.pilot ^ 0x348d_02e0_aa89_198f))) {
            Ok(levels) => levels,
            Err(outcome) => {
                estimate.evaluations = model.evaluations;
                estimate.outcome = outcome;
                if outcome == GseaComputationOutcome::PilotStalled {
                    estimate.status = GseaStatus::MultilevelPilotStalled;
                }
                return estimate;
            }
        }
    } else {
        Vec::new()
    };
    estimate.levels = levels.len() + usize::from(!strata.is_empty());
    let mut replicates = Vec::with_capacity(options.replicates);
    let mut direct_hits = 0;
    for replicate in 0..options.replicates {
        let mut rng = Rng(mix(seeds.estimation
            ^ 0xf0c3_0d80_0b57_bdc9
            ^ replicate as u64));
        let sample = if !strata.is_empty() {
            model.stratified(&strata, target, &mut rng)
        } else if levels.is_empty() {
            model.population(&mut rng).map(|population| {
                let hits = population.iter().filter(|p| p.score >= target).count();
                direct_hits += hits;
                (hits as f64 / options.particles as f64).ln()
            })
        } else {
            model.replicate(&levels, target, &mut rng)
        };
        match sample {
            Ok(prob) => {
                estimate.replicates_completed += 1;
                estimate.replicates_nonzero += usize::from(prob.is_finite());
                replicates.push(prob);
            }
            Err(outcome) => {
                estimate.evaluations = model.evaluations;
                estimate.outcome = outcome;
                return estimate;
            }
        }
    }
    estimate.evaluations = model.evaluations;
    estimate.status = GseaStatus::MultilevelUncertain;
    estimate.outcome = GseaComputationOutcome::InsufficientTailDraws;
    if estimate.levels == 0 {
        // Conditional on the independent pilot there was no resampling.
        // The estimation particles are iid even across population boundaries.
        let n = (options.particles * options.replicates) as f64;
        if direct_hits == 0 {
            return estimate;
        }
        let p = direct_hits as f64 / n;
        let relative_se = ((1. - p) / (n * p)).sqrt();
        estimate.relative_se = Some(relative_se);
        if relative_se > 0.5 {
            estimate.outcome = GseaComputationOutcome::InsufficientPrecision;
            return estimate;
        }
        // Independent of both the pilot and the replicate streams.
        let u =
            ((mix(seeds.estimation ^ 0x4249_4e4f_4d49_414c) >> 12) as f64 + 0.5) * 2f64.powi(-52);
        estimate.uniform = Some(u);
        estimate.bounds = Some(binomial_log_bounds(direct_hits, n as usize, u));
        estimate.log_p = Some(p.ln());
        estimate.status = GseaStatus::Multilevel;
        estimate.outcome = GseaComputationOutcome::Estimated;
        return estimate;
    }
    if estimate.replicates_nonzero < 2 {
        return estimate;
    }
    estimate.outcome = GseaComputationOutcome::InsufficientPrecision;
    let largest = replicates.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let count = replicates.len() as f64;
    let average = replicates.iter().map(|v| (v - largest).exp()).sum::<f64>() / count;
    let variance = replicates
        .iter()
        .map(|v| ((v - largest).exp() - average).powi(2))
        .sum::<f64>()
        / (count - 1.0);
    let relative_se = (variance / count).sqrt() / average;
    estimate.relative_se = Some(relative_se);
    if relative_se > 0.0 && relative_se <= 0.5 {
        estimate.status = GseaStatus::Multilevel;
        estimate.outcome = GseaComputationOutcome::Estimated;
        let log_p = (largest + average.ln()).min(0.0);
        estimate.log_p = Some(log_p);
        if estimate.replicates_nonzero == options.replicates {
            let mu = replicates.iter().sum::<f64>() / count;
            let s2 = replicates.iter().map(|x| (x - mu).powi(2)).sum::<f64>() / (count - 1.);
            estimate.moments = Some([mu, s2]);
            let (lower, upper) = if options.replicates >= 3 {
                let base = interval::bounds(mu, s2, options.replicates);
                // Edge strata estimate a weighted sum, not a survival product.
                let adjusted =
                    interval::adjust_product(base, mu, s2, options.replicates, levels.len());
                estimate.product_skew_adjusted = adjusted.is_some();
                adjusted.unwrap_or(base)
            } else {
                // The monotone conditional inversion requires at least
                // three replicates. Keep the previous two-draw diagnostic.
                let center = mu + 0.5 * s2;
                let radius = t975(1) * (s2 / count + s2 * s2 / (2. * (count - 1.))).sqrt();
                (center - radius, center + radius)
            };
            estimate.bounds = Some((lower.min(log_p), upper.max(log_p).min(0.)));
            return estimate;
        }
        // Jackknife the log of the arithmetic mean at the independent
        // replicate level. Extinct replicates remain in every applicable sum.
        let omitted: Vec<_> = replicates
            .iter()
            .map(|v| (average * count - (v - largest).exp()).ln())
            .collect();
        let center = omitted.iter().sum::<f64>() / count;
        let se = ((count - 1.) / count * omitted.iter().map(|x| (x - center).powi(2)).sum::<f64>())
            .sqrt();
        let radius = t975(options.replicates - 1) * se;
        if radius.is_finite() && radius > 0. {
            estimate.bounds = Some((log_p - radius, (log_p + radius).min(0.)));
        }
    }
    estimate
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{DatabaseBuilder, Species};

    fn fixture(size: usize, memberships: &[(&str, &[usize])]) -> Database {
        let mut builder = DatabaseBuilder::new(Species {
            taxonomy_id: 9606,
            name: "human".into(),
            canonical_namespace: "custom".into(),
        });
        for idx in 0..size {
            builder.add_gene(format!("GENE{idx:04}"));
        }
        for &(id, members) in memberships {
            builder.add_set(
                "fixture",
                id,
                id,
                "",
                members.iter().map(|idx| format!("GENE{idx:04}")),
            );
        }
        builder.build().unwrap()
    }

    fn ranking(size: usize) -> (Vec<(GeneId, f64)>, Vec<GeneId>) {
        let universe: Vec<_> = (0..size as GeneId).collect();
        let scores = universe
            .iter()
            .map(|&id| (id, size as f64 / 2.0 - id as f64))
            .collect();
        (scores, universe)
    }

    fn full_running_sum(genes: &[(GeneId, f64)], hits: &[usize], exponent: f64) -> (f64, f64) {
        let hit_sum: f64 = hits
            .iter()
            .map(|&pos| genes[pos].1.abs().powf(exponent))
            .sum();
        let mut running: f64 = 0.0;
        let mut max: f64 = 0.0;
        let mut min: f64 = 0.0;
        for (pos, (_, value)) in genes.iter().enumerate() {
            running += if hits.contains(&pos) {
                if hit_sum == 0.0 {
                    1.0 / hits.len() as f64
                } else {
                    value.abs().powf(exponent) / hit_sum
                }
            } else {
                -1.0 / (genes.len() - hits.len()) as f64
            };
            max = max.max(running);
            min = min.min(running);
        }
        (max, min)
    }

    #[test]
    fn sparse_extrema_match_full_rank_walk_for_every_proper_subset() {
        let (scores, ids) = ranking(9);
        for exponent in [0.0, 0.5, 1.0, 2.0] {
            let ranking = Ranking::new(9, &scores, &ids, exponent).unwrap();
            for mask in 1..511 {
                let hits: Vec<_> = (0..9).filter(|pos| mask & (1 << pos) != 0).collect();
                let (pos, neg) = full_running_sum(&scores, &hits, exponent);
                assert!((ranking.score(&hits, ScoreType::Positive).es - pos).abs() < 1e-13);
                assert!((ranking.score(&hits, ScoreType::Negative).es - neg).abs() < 1e-13);
            }
        }
    }

    #[test]
    fn complements_match_an_explicit_complement_for_each_selection() {
        for mask in 0..64 {
            let hits: Vec<_> = (0..6)
                .filter(|position| mask & (1 << position) != 0)
                .collect();
            for (miss_rank, pos) in (0..6).filter(|pos| !hits.contains(pos)).enumerate() {
                assert_eq!(complement_position(&hits, miss_rank), pos);
            }
        }
    }

    #[test]
    fn floyd_sampling_covers_all_subsets_in_both_sampling_directions() {
        for k in [2, 3] {
            let mut rng = Rng(17);
            let mut sampler = Sampler::default();
            let mut counts = BTreeMap::new();
            for _ in 0..50_000 {
                let subset = sampler.sample(5, k, &mut rng);
                assert!(subset.is_sorted() && subset.windows(2).all(|p| p[0] != p[1]));
                let mask = subset.iter().map(|pos| 1 << pos).sum::<usize>();
                *counts.entry(mask).or_insert(0) += 1;
            }
            assert_eq!(counts.len(), 10);
            assert!(counts.values().all(|count| (4_750..=5_250).contains(count)));
        }
    }

    #[test]
    fn ranking_rejects_missing_duplicate_and_nonfinite_values() {
        let (scores, ids) = ranking(5);
        assert!(Ranking::new(5, &scores[..4], &ids, 1.0).is_err());
        let mut invalid = scores.clone();
        invalid[1].0 = invalid[0].0;
        assert!(Ranking::new(5, &invalid, &ids, 1.0).is_err());
        invalid[1] = (1, f64::INFINITY);
        assert!(Ranking::new(5, &invalid, &ids, 1.0).is_err());
        assert!(Ranking::new(5, &scores, &[0, 1, 2, 3, 3], 1.0).is_err());
    }

    #[test]
    fn weighted_hit_normalization_handles_subnormal_and_zero_weights() {
        let scores = [(0, 1e300), (1, 1e-300), (2, 0.0), (3, -2e-300)];
        let ranking = Ranking::new(4, &scores, &[0, 1, 2, 3], 2.0).unwrap();
        let local = ranking.score(&[1, 3], ScoreType::Negative);
        assert!((local.es + 0.8).abs() < 1e-12);
        let zero = ranking.score(&[2], ScoreType::Negative);
        assert_eq!(zero.es, -2.0 / 3.0);
        assert!(zero.weights == Weights::Uniform);
    }

    #[test]
    fn public_positive_and_negative_leading_edges_follow_rank_order() {
        let db = fixture(8, &[("A", &[0, 1]), ("B", &[6, 7])]);
        let (mut scores, ids) = ranking(8);
        let options = GseaOptions {
            weight: 0.0,
            permutations: 3_000,
            seed: 37,
            ..GseaOptions::default()
        };
        let output = gsea(&db, &scores, &ids, &options).unwrap();
        scores.reverse();
        let reversed = gsea(&db, &scores, &ids, &options).unwrap();
        assert_eq!(output[0].es, 1.0);
        assert_eq!(output[1].es, -1.0);
        assert_eq!(output[0].leading_edge, [0, 1]);
        assert_eq!(output[1].leading_edge, [7, 6]);
        assert_eq!(output[1].leading_edge_details[0].rank, 8);
        assert_eq!(output[0].leading_edge_details[0].contribution, 0.5);
        for (row, other) in output.iter().zip(reversed) {
            assert_eq!(row.p_value, other.p_value);
            assert_eq!(row.adjusted_p, other.adjusted_p);
            assert_eq!(row.nes, other.nes);
        }
    }

    #[test]
    fn seeded_simple_permutations_match_exact_sign_conditional_null() {
        let size = 10;
        let db = fixture(size, &[("A", &[0, 2, 3]), ("B", &[6, 7, 9])]);
        let (scores, ids) = ranking(size);
        let options = GseaOptions {
            weight: 0.0,
            permutations: 50_000,
            seed: 19,
            ..GseaOptions::default()
        };
        let output = gsea(&db, &scores, &ids, &options).unwrap();
        let sign = |value: f64| {
            if value.abs() < 1e-12 {
                0.0
            } else {
                value.signum()
            }
        };
        for row in output {
            let mut scores_for_sign = Vec::new();
            for mask in 0_u32..(1 << size) {
                if mask.count_ones() != 3 {
                    continue;
                }
                let hits: Vec<_> = (0..size).filter(|pos| mask & (1 << pos) != 0).collect();
                let (max, min) = full_running_sum(&scores, &hits, 0.0);
                let magnitude = match sign(max + min) as i32 {
                    1 => max,
                    -1 => min,
                    _ => 0.0,
                };
                if sign(magnitude) == sign(row.es) {
                    scores_for_sign.push(magnitude.abs());
                }
            }
            let exact_tail = scores_for_sign
                .iter()
                .filter(|es| **es + 1e-12 >= row.es.abs())
                .count();
            let exact_p = exact_tail as f64 / scores_for_sign.len() as f64;
            let normalization = scores_for_sign.iter().sum::<f64>() / scores_for_sign.len() as f64;
            assert!((row.p_value.unwrap() - exact_p).abs() < 0.008);
            assert!((row.nes.unwrap() - row.es / normalization).abs() < 0.012);
        }
    }

    #[test]
    fn weighted_equal_score_memberships_share_the_inclusive_tail() {
        let ids: Vec<_> = (0..24).collect();
        let values = [
            8, 8, 8, 5, 5, 5, 5, 1, 1, 1, 0, 0, 0, 0, -1, -1, -1, -4, -4, -4, -4, -7, -7, -7,
        ];
        let scores: Vec<_> = ids
            .iter()
            .copied()
            .zip(values.into_iter().map(f64::from))
            .collect();
        let scoring = Ranking::new(24, &scores, &ids, 1.0).unwrap();
        let stored_score = 0.7_f64;
        let rounded_score = stored_score.next_up();
        assert_ne!(stored_score.to_bits(), rounded_score.to_bits());
        assert_eq!(
            scoring.inference_score(stored_score),
            scoring.inference_score(rounded_score)
        );
        let db = fixture(24, &[("A", &[0, 1, 3, 21]), ("B", &[2, 7, 8, 10])]);
        // Both memberships have exact weighted ES 7/10. A full integer walk
        // gives 1,644 extreme subsets out of 5,792 positive subsets.
        let expected = 1644.0 / 5792.0;
        let simple = gsea(
            &db,
            &scores,
            &ids,
            &GseaOptions {
                seed: 3,
                permutations: 20_000,
                ..GseaOptions::default()
            },
        )
        .unwrap();
        for row in &simple {
            assert!((row.es - 0.7).abs() < 1e-14);
            assert!((row.p_value.unwrap() - expected).abs() < 0.015);
        }
        assert_eq!(simple[0].extreme_samples, simple[1].extreme_samples);
        assert_eq!(simple[0].p_value, simple[1].p_value);

        let multi = gsea(
            &db,
            &scores,
            &ids,
            &GseaOptions {
                seed: 3,
                permutations: 32,
                method: GseaMethod::Multilevel,
                ..GseaOptions::default()
            },
        )
        .unwrap();
        assert_eq!(multi[0].status, GseaStatus::Multilevel);
        assert_eq!(multi[0].p_value, multi[1].p_value);
        assert!(multi[1].reused_multilevel_estimate);
    }

    #[test]
    fn rare_event_multilevel_reaches_the_independent_exact_null() {
        let size = 24;
        let db = fixture(size, &[("A", &[0, 1, 2, 3]), ("B", &[0, 1, 2, 3])]);
        let (scores, ids) = ranking(size);
        let options = GseaOptions {
            weight: 0.0,
            score_type: ScoreType::Positive,
            method: GseaMethod::Multilevel,
            seed: 123,
            ..GseaOptions::default()
        };
        let mut rows = gsea(&db, &scores, &ids, &options).unwrap();
        let result = rows.remove(0);
        assert!(!result.reused_multilevel_estimate);
        assert!(rows[0].reused_multilevel_estimate);
        assert_eq!(result.log_p_value, rows[0].log_p_value);
        let exact_p = 24.0 / (24.0 * 23.0 * 22.0 * 21.0);
        let p = result
            .p_value
            .unwrap_or_else(|| panic!("status: {}", result.status));
        assert_eq!(result.status, GseaStatus::Multilevel);
        assert!(result.levels > 0);
        assert!((p / exact_p - 1.0).abs() < 0.6, "p={p}, exact={exact_p}");
        assert!(result.log_monte_carlo_se.unwrap() > 0.0);
        let budgeted = GseaOptions {
            multilevel: MultilevelOptions {
                max_evaluations: 1,
                ..options.multilevel
            },
            ..options
        };
        let limited = gsea(&db, &scores, &ids, &budgeted).unwrap().remove(0);
        assert_eq!(limited.status, GseaStatus::MultilevelBudget);
        assert_eq!(limited.inference_route, GseaInferenceRoute::Multilevel);
        assert_eq!(
            limited.computation_outcome,
            GseaComputationOutcome::EvaluationBudgetExhausted
        );
        assert_eq!(
            limited.uncertainty_reliability,
            GseaUncertaintyReliability::Unavailable
        );
        assert_eq!(limited.multilevel_replicates_completed, 0);
        assert_eq!(limited.evaluations, 1);
        assert_eq!((limited.p_value, limited.adjusted_p), (None, None));
    }

    #[test]
    fn unresolved_hypotheses_and_underflow_have_distinct_family_semantics() {
        let db = fixture(24, &[("A", &[0, 1]), ("B", &[0, 23])]);
        let (scores, ids) = ranking(24);
        let mut rows = gsea(
            &db,
            &scores,
            &ids,
            &GseaOptions {
                weight: 0.0,
                ..GseaOptions::default()
            },
        )
        .unwrap();
        assert_eq!(
            rows[1].computation_outcome,
            GseaComputationOutcome::UnavailableDirection
        );
        assert_eq!(rows[1].log_p_value, None);
        let raw = rows[0].log_p_value.unwrap();
        assert!((rows[0].log_adjusted_p.unwrap() - raw - 2.0_f64.ln()).abs() < 1e-14);

        rows[0].set_log_p(-800.0);
        adjust_results(&mut rows, Adjustment::Bh).unwrap();
        assert_eq!(
            rows[0].computation_outcome,
            GseaComputationOutcome::RepresentationalUnderflow
        );
        assert_eq!(rows[0].log_adjusted_p, Some(-800.0 + 2.0_f64.ln()));
        assert_eq!((rows[0].p_value, rows[0].adjusted_p), (None, None));
        assert!(rows[0].adjusted_probability_underflow());
        assert!(!rows[1].adjusted_probability_underflow());
        assert_eq!(rows[1].log_adjusted_p, None);
    }

    #[test]
    fn seeded_multilevel_rows_match_across_worker_counts() {
        let db = fixture(
            24,
            &[
                ("A", &[0, 1, 2, 3, 4, 5]),
                ("B", &[19, 20, 21, 22, 23]),
                ("C", &[1, 2, 3, 4]),
                ("D", &[18, 20, 23]),
                ("E", &[0, 23]),
            ],
        );
        let (scores, ids) = ranking(24);
        let mut options = GseaOptions {
            method: GseaMethod::Multilevel,
            seed: 123,
            ..GseaOptions::default()
        };
        let single = gsea(&db, &scores, &ids, &options).unwrap();
        options.threads = 4;
        let multiple = gsea(&db, &scores, &ids, &options).unwrap();
        assert_eq!(single.len(), 5);
        assert!(
            single
                .iter()
                .any(|row| row.status == GseaStatus::Multilevel)
        );
        assert_eq!(
            serde_json::to_value(&single).unwrap(),
            serde_json::to_value(&multiple).unwrap()
        );
    }

    #[test]
    fn a_fixed_diagnostic_pilot_keeps_levels_across_estimation_seeds() {
        let db = fixture(24, &[("A", &[0, 1, 2, 3])]);
        let (scores, ids) = ranking(24);
        let mut options = GseaOptions {
            weight: 0.0,
            method: GseaMethod::Multilevel,
            score_type: ScoreType::Positive,
            seed: 123,
            ..GseaOptions::default()
        };
        let first = diagnose_multilevel(&db, &scores, &ids, &options, Some(347)).unwrap();
        options.seed = 124;
        let second = diagnose_multilevel(&db, &scores, &ids, &options, Some(347)).unwrap();
        assert!(first[0].levels > 0);
        assert_eq!(first[0].levels, second[0].levels);
        assert_ne!(first[0].log_p_value, second[0].log_p_value);
        assert_eq!(first[0].inference_route, GseaInferenceRoute::Multilevel);
    }

    #[test]
    fn skewed_set_sizes_obey_workspace_and_scoring_budgets() {
        let size = 12_000;
        let large: Vec<_> = (0..400).map(|index| index * 3).collect();
        let db = fixture(size, &[("small", &[0, 1, 2, 3]), ("large", &large)]);
        let (scores, ids) = ranking(size);
        let mut options = GseaOptions {
            score_type: ScoreType::Positive,
            method: GseaMethod::Multilevel,
            threads: 4,
            permutations: 32,
            max_workspace_bytes: 512 << 10,
            ..GseaOptions::default()
        };
        options.multilevel.max_evaluations = 3;
        assert!(
            gsea(&db, &scores, &ids, &options)
                .unwrap_err()
                .to_string()
                .contains("estimated GSEA null workspace")
        );
        options.max_workspace_bytes = 1 << 20;
        let (limited, profile) = gsea_profiled(
            &db,
            &scores,
            &ids,
            &options,
            Projection::Auto,
            EdgePolicy::All,
        )
        .unwrap();
        assert_eq!(profile.workers, 1);
        options.max_workspace_bytes = 4 << 20;
        let rows = gsea(&db, &scores, &ids, &options).unwrap();
        assert_eq!(
            serde_json::to_vec(&limited).unwrap(),
            serde_json::to_vec(&rows).unwrap()
        );
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0].effective_size, 400);
        assert_eq!(rows[1].effective_size, 4);
        for row in rows {
            assert_eq!(row.evaluations, 3);
            assert_eq!(
                row.computation_outcome,
                GseaComputationOutcome::EvaluationBudgetExhausted
            );
            assert!(row.log_p_value.is_none());
        }
    }

    #[test]
    fn multilevel_screen_and_estimation_use_independent_draws() {
        let db = fixture(24, &[("A", &[0, 1, 3, 10])]);
        let (scores, ids) = ranking(24);
        let options = GseaOptions {
            method: GseaMethod::Multilevel,
            permutations: 1000,
            weight: 0.0,
            ..GseaOptions::default()
        };
        let mut distinct = 0;
        for seed in 0..8 {
            let row = gsea(
                &db,
                &scores,
                &ids,
                &GseaOptions {
                    seed,
                    ..options.clone()
                },
            )
            .unwrap()
            .remove(0);
            let json = serde_json::to_value(&row).unwrap();
            let screen = json["screen_extreme_samples"]
                .as_u64()
                .expect("missing independent screen");
            distinct += usize::from(screen != row.extreme_samples as u64);
            assert_eq!(
                row.inference_route == GseaInferenceRoute::Multilevel,
                screen < 25
            );
            if screen >= 25 {
                assert_eq!(
                    row.p_value,
                    Some((row.extreme_samples + 1) as f64 / (row.tail_samples + 1) as f64)
                );
            }
        }
        assert!(distinct >= 6);
    }

    #[test]
    fn multilevel_no_cuts_uses_binomial_observations() {
        let db = fixture(19, &[("weak", &[5, 9, 12, 13])]);
        let ids: Vec<_> = (0..19).collect();
        let scores: Vec<_> = ids
            .iter()
            .copied()
            .zip(
                [21, 15, 11, 9, 8, 7, 6, 5, 4, 3, 3, 2, 2, 1, 1, 0, 0, 0, -1]
                    .into_iter()
                    .map(f64::from),
            )
            .collect();
        let options = GseaOptions {
            method: GseaMethod::Multilevel,
            weight: 2.,
            seed: 100000,
            ..GseaOptions::default()
        };
        let row = diagnose_multilevel(&db, &scores, &ids, &options, None)
            .unwrap()
            .remove(0);
        assert_eq!(row.levels, 0);
        let json = serde_json::to_value(&row).unwrap();
        assert_eq!(json["uncertainty_reliability"], "binomial_diagnostic");
        let rate = row.p_value.unwrap();
        assert!((rate * 1024.).fract().abs() < 1e-10);
        let expected = (rate * (1. - rate) / 1024.).sqrt();
        assert!((row.monte_carlo_se.unwrap() - expected).abs() < 1e-12);
        assert!(json["diagnostic_log_lower"].as_f64().unwrap() < rate.ln());
        assert!(json["diagnostic_log_upper"].as_f64().unwrap() <= 0.);
    }

    #[test]
    fn randomized_binomial_limits_match_conditional_r_inversion() {
        // Independently inverted pbinom and dbinom, including the reporting
        // threshold for n=16 and the maximum supported population size.
        for (n, k, u, lo, hi) in [
            (16, 5, 0.4, 0.01688586692718059, 0.5501014384419282),
            (1024, 1020, 0.75, 0.9909863926180954, 0.99885874508589),
            (2048, 999, 0.125, 0.4659897718559672, 0.5092650239620482),
            (
                1_000_000,
                999_997,
                0.75,
                0.9999922467457075,
                0.9999993212313952,
            ),
            (1024, 1024, 0.25, 0.9966840282005407, 1.),
        ] {
            let bounds = binomial_log_bounds(k, n, u);
            assert!((bounds.0.exp() - lo).abs() < 1e-12);
            assert!((bounds.1.exp() - hi).abs() < 1e-12);
        }
        for k in 4..=16 {
            for u in [0.001, 0.5, 0.999] {
                let (lo, hi) = binomial_log_bounds(k, 16, u);
                let p = (k as f64 / 16.).ln();
                assert!(lo.is_finite() && lo < hi && lo <= p && p <= hi && hi <= 0.);
            }
        }
    }

    #[test]
    fn edge_strata_cover_each_extreme_once_and_have_correct_mass() {
        let n = 14;
        let (mut scores, ids) = ranking(n);
        for item in &mut scores[6..9] {
            item.1 = 0.;
        }
        for exponent in [0.5, 1., 2., 12.] {
            let ranked = Ranking::new(n, &scores, &ids, exponent).unwrap();
            for size in [2, 3] {
                for sign in [1., -1.] {
                    let model = Splitting {
                        ranking: &ranked,
                        size,
                        sign,
                        score_type: ScoreType::Standard,
                        options: MultilevelOptions {
                            particles: 8,
                            moves: 2,
                            ..Default::default()
                        },
                        evaluations: 0,
                        sampler: Sampler::default(),
                    };
                    for threshold in [0.7, 0.875, 1.] {
                        let strata = model.strata(threshold);
                        assert!(!strata.is_empty());
                        let mut counts = vec![0; strata.len()];
                        let mut subsets = 0;
                        for mask in 0u32..1 << n {
                            if mask.count_ones() as usize != size {
                                continue;
                            }
                            subsets += 1;
                            let hits: Vec<_> =
                                (0..n).filter(|pos| mask & (1 << pos) != 0).collect();
                            let (high, low) = full_running_sum(&scores, &hits, exponent);
                            let extreme =
                                ranked.inference_score(if sign > 0. { high } else { -low })
                                    >= threshold;
                            let mut included = 0;
                            for (s, count) in strata.iter().zip(&mut counts) {
                                if hits.iter().filter(|i| s.edge.contains(i)).count() == s.early
                                    && hits.iter().filter(|i| s.light.contains(i)).count()
                                        == size - s.early
                                {
                                    *count += 1;
                                    included += 1;
                                }
                            }
                            assert!(included <= 1);
                            if extreme {
                                assert_eq!(included, 1);
                            }
                        }
                        for (s, count) in strata.iter().zip(counts) {
                            assert!((s.mass - count as f64 / subsets as f64).abs() < 1e-14);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn sparse_stratum_falls_back_without_reusing_the_pilot() {
        // The last rank makes every other global weight small. Two
        // equal positive weights still contribute one half each.
        let n = 256;
        let (mut scores, ids) = ranking(n);
        for (_, x) in &mut scores {
            *x = 1.;
        }
        scores[n - 1].1 = -1e20;
        let ranked = Ranking::new(n, &scores, &ids, 1.).unwrap();
        let mut model = Splitting {
            ranking: &ranked,
            size: 2,
            sign: 1.,
            score_type: ScoreType::Standard,
            options: MultilevelOptions::default(),
            evaluations: 0,
            sampler: Sampler::default(),
        };
        assert_eq!(model.strata(1.).len(), 2);
        assert!(model.screened_strata(1., 123).is_empty());
        assert_eq!(
            model.evaluations,
            model.options.particles * model.options.moves
        );
    }

    #[test]
    fn stratified_public_tail_respects_sign_conditioning_and_hard_budget() {
        let n = 256;
        let (scores, ids) = ranking(n);
        let db = fixture(n, &[("pair", &[0, 1]), ("triple", &[n - 3, n - 2, n - 1])]);
        let mut options = GseaOptions {
            method: GseaMethod::Multilevel,
            seed: 42,
            ..Default::default()
        };
        let rows = gsea(&db, &scores, &ids, &options).unwrap();
        let pair = rows.iter().find(|r| r.id == "pair").unwrap();
        let mut eligible = 0;
        let mut extreme = 0;
        for i in 0..n {
            for j in i + 1..n {
                let (high, low) = full_running_sum(&scores, &[i, j], 1.);
                eligible += usize::from(high + low > 1e-12);
                extreme += usize::from(high >= 1. - 1e-12);
            }
        }
        assert_eq!(extreme, 2);
        let exact = extreme as f64 / eligible as f64;
        assert!((pair.p_value.unwrap() / exact - 1.).abs() < 0.05);
        assert_eq!(
            pair.diagnostic_interval_method(),
            Some("replicate_conditional_lognormal")
        );
        let mut saved = serde_json::to_value(pair).unwrap();
        saved
            .as_object_mut()
            .unwrap()
            .remove("conditional_lognormal");
        let previous: GseaResult = serde_json::from_value(saved.clone()).unwrap();
        assert_eq!(
            previous.diagnostic_interval_method(),
            Some("replicate_modified_cox_t")
        );
        for field in ["replicate_log_moments", "diagnostic_uniform", "edge_strata"] {
            saved.as_object_mut().unwrap().remove(field);
        }
        let legacy: GseaResult = serde_json::from_value(saved).unwrap();
        assert_eq!(
            legacy.diagnostic_interval_method(),
            Some("replicate_jackknife_log_t")
        );
        for row in rows {
            assert!(row.edge_strata > 0 && row.evaluations <= options.multilevel.max_evaluations);
            assert_eq!(row.status, GseaStatus::Multilevel);
        }
        options.multilevel.max_evaluations = 17;
        for row in gsea(&db, &scores, &ids, &options).unwrap() {
            assert_eq!(row.evaluations, 17);
            assert_eq!(
                row.computation_outcome,
                GseaComputationOutcome::EvaluationBudgetExhausted
            );
            assert!(row.p_value.is_none() && row.diagnostic_log_lower.is_none());
        }
    }

    #[test]
    fn critical_values_match_independent_r_quantiles() {
        for (df, expected) in [
            (1, 12.7062047361747),
            (2, 4.30265272974946),
            (7, 2.36462425159278),
            (15, 2.13144954555932),
            (99, 1.98421695150868),
        ] {
            assert!((t975(df) - expected).abs() < 1e-10);
        }
        let (lo, hi) = binomial_log_bounds(1024, 1024, 0.5);
        assert!(lo < 0. && hi == 0.);
    }
    #[test]
    fn narrow_weighted_tails_include_distant_zero_weight_hits_in_both_directions() {
        let n = 4097;
        let db = fixture(n, &[("top", &[0, 1]), ("bottom", &[n - 2, n - 1])]);
        let ids: Vec<GeneId> = (0..n as GeneId).collect();
        let scores: Vec<_> = ids
            .iter()
            .map(|&id| (id, (n / 2) as f64 - id as f64))
            .collect();
        for (direction, set) in [
            (ScoreType::Positive, "top"),
            (ScoreType::Negative, "bottom"),
        ] {
            // An ES of magnitude one occurs for the two edge hits or for
            // the outermost hit and the sole zero in the middle.
            let exact = 2. / ((n * (n - 1) / 2) as f64);
            let mut total = 0.;
            for seed in 0..8 {
                let options = GseaOptions {
                    method: GseaMethod::Multilevel,
                    score_type: direction,
                    seed,
                    ..GseaOptions::default()
                };
                let row = gsea(&db, &scores, &ids, &options)
                    .unwrap()
                    .into_iter()
                    .find(|r| r.id == set)
                    .unwrap();
                assert_eq!(row.es.abs(), 1.);
                assert!(row.conditional_lognormal);
                assert_eq!(row.product_skew_adjusted, row.edge_strata == 0);
                let method = if row.edge_strata == 0 {
                    "replicate_skew_adjusted_lognormal"
                } else {
                    "replicate_conditional_lognormal"
                };
                assert_eq!(row.diagnostic_interval_method(), Some(method));
                total += row.p_value.unwrap();
            }
            assert!((total / (8. * exact) - 1.).abs() < 0.25);
        }
    }

    #[test]
    fn multilevel_narrow_tail_retains_movable_particles() {
        let n = 13_713;
        let db = fixture(n, &[("top", &[0, 1]), ("first_five", &[3, 4])]);
        // Match the public CLI's lexical gene dictionary even above 9999.
        let ids: Vec<_> = (0..n)
            .map(|i| {
                db.resolve_required("custom", &format!("GENE{i:04}"))
                    .unwrap()
            })
            .collect();
        let scores: Vec<_> = ids
            .iter()
            .enumerate()
            .map(|(i, &id)| (id, (n - i) as f64))
            .collect();
        let options = GseaOptions {
            weight: 0.,
            method: GseaMethod::Multilevel,
            score_type: ScoreType::Positive,
            min_size: 1,
            seed: 42,
            ..GseaOptions::default()
        };
        for row in gsea(&db, &scores, &ids, &options).unwrap() {
            // A two-hit unweighted score this large requires both ranks
            // inside the first two or first five, respectively.
            let exact = if row.id == "top" { 1. } else { 10. } / ((n * (n - 1) / 2) as f64);
            assert_eq!(row.status, GseaStatus::Multilevel);
            assert!((row.p_value.unwrap().ln() - exact.ln()).abs() < 3.0_f64.ln());
            assert!(row.evaluations <= options.multilevel.max_evaluations);
        }
    }

    #[test]
    fn posting_and_forward_projection_preserve_all_diagnostics() {
        let db = fixture(
            40,
            &[
                ("A", &[0, 1, 2]),
                ("B", &[0, 3, 7, 9]),
                ("C", &[31, 35, 36, 38, 39]),
                ("D", &[0, 1, 2]),
            ],
        );
        let (mut scores, mut ids) = ranking(40);
        scores.retain(|(id, _)| *id != 7);
        ids.retain(|&id| id != 7);
        scores[8].1 = scores[7].1;
        scores.reverse();
        for seed in [0, 42, 123] {
            for method in [GseaMethod::Simple, GseaMethod::Multilevel] {
                let mut opts = GseaOptions {
                    method,
                    seed,
                    permutations: 64,
                    ..Default::default()
                };
                let (forward, _) = gsea_profiled(
                    &db,
                    &scores,
                    &ids,
                    &opts,
                    Projection::Forward,
                    EdgePolicy::All,
                )
                .unwrap();
                opts.threads = 16;
                let (reverse, p) = gsea_profiled(
                    &db,
                    &scores,
                    &ids,
                    &opts,
                    Projection::Postings,
                    EdgePolicy::All,
                )
                .unwrap();
                assert_eq!(
                    serde_json::to_vec(&forward).unwrap(),
                    serde_json::to_vec(&reverse).unwrap(),
                    "seed {seed}"
                );
                assert_eq!(p.workers, 2);
                assert!(p.postings_scanned > 0);
                let (reduced, _) = gsea_profiled(
                    &db,
                    &scores,
                    &ids,
                    &opts,
                    Projection::Auto,
                    EdgePolicy::Significant(0.05),
                )
                .unwrap();
                for (a, b) in forward.iter().zip(&reduced) {
                    assert_eq!(a.log_p_value, b.log_p_value);
                    assert_eq!(
                        b.evidence_omitted,
                        !a.log_adjusted_p.is_some_and(|v| v <= 0.05_f64.ln())
                    );
                    if !b.evidence_omitted {
                        assert_eq!(a.leading_edge, b.leading_edge);
                    }
                }
            }
        }
    }
}
