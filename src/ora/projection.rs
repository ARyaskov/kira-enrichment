use std::{
    collections::VecDeque,
    hash::{DefaultHasher, Hash, Hasher},
    ops::Range,
    time::Instant,
};

use super::*;

#[derive(Clone, Debug, Eq, PartialEq)]
struct Filters {
    min: usize,
    max: usize,
    collections: Vec<String>,
}

impl Filters {
    fn new(options: &OraOptions) -> Result<Self> {
        if options.min_size == 0 || options.min_size > options.max_size {
            return Err(Error::Invalid(
                "ORA requires 1 <= min size <= max size".into(),
            ));
        }
        let mut collections = options.collections.clone();
        collections.sort_unstable();
        collections.dedup();
        Ok(Self {
            min: options.min_size,
            max: options.max_size,
            collections,
        })
    }

    fn spans(&self, db: &Database<impl AsRef<[GeneId]>>) -> Result<Vec<Range<usize>>> {
        if self.collections.is_empty() {
            return Ok(std::iter::once(0..db.sets().len()).collect());
        }
        self.collections
            .iter()
            .map(|collection| {
                let span = db.collection_range(collection);
                if span.is_empty() {
                    return Err(Error::Invalid(format!("unknown collection {collection:?}")));
                }
                Ok(span)
            })
            .collect()
    }
}

#[derive(Clone, Copy)]
pub(super) struct Eligible {
    pub(super) ordinal: usize,
    pub(super) size: u32,
}

/// Eligible terms projected onto one normalized universe. The plan holds its
/// universe keys and is bound to the exact database instance that owns them.
pub struct OraProjection<'a, M = crate::Memberships> {
    pub(super) universe: GeneUniverse<'a, M>,
    filters: Filters,
    pub(super) eligible: Vec<Eligible>,
    pub(super) projection: OraProfile,
}

impl<'a, M: AsRef<[GeneId]>> OraProjection<'a, M> {
    pub fn new(universe: &GeneUniverse<'a, M>, options: &OraOptions) -> Result<Self> {
        Self::new_with_strategy(universe, options, OraCounting::Auto)
    }

    #[doc(hidden)]
    pub fn new_with_strategy(
        universe: &GeneUniverse<'a, M>,
        options: &OraOptions,
        strategy: OraCounting,
    ) -> Result<Self> {
        Self::build(universe, Filters::new(options)?, strategy)
    }

    fn build(
        universe: &GeneUniverse<'a, M>,
        filters: Filters,
        strategy: OraCounting,
    ) -> Result<Self> {
        let start = Instant::now();
        let db = universe.database;
        db.validate()?;
        let spans = filters.spans(db)?;
        let total_terms = spans.iter().map(Range::len).sum();
        let mut eligible = reserve(total_terms, "projection")?;
        let mut profile = OraProfile::default();
        let keys = universe.genes();
        let n = db.gene_count();
        let words = n.div_ceil(64);
        let full = keys.len() == n;
        let mut scratch = None;
        let mut universe_bitmap = None;
        let mut excluded = false;
        let use_mask = |ordinal| match strategy {
            OraCounting::Sorted => false,
            OraCounting::Bitmap => db.bitmap(ordinal).is_some(),
            _ => bitmap_worthwhile(db, ordinal, keys.len(), words),
        };
        if !full {
            // Streaming the complement is only competitive for a nearly full
            // universe. Fill it by merging dictionary ordinals and keys.
            exhausted_space(db.sets().len(), size_of::<u32>(), "projection counts")?;
            let missing = n - keys.len();
            let complement = missing < keys.len() / 4;
            let scope = spans.iter().cloned().flatten();
            let scan_work = scope
                .map(|ordinal| {
                    // Ordered intersections contain a branch per comparison.
                    // Projection can amortize the increasing-order posting
                    // walk when the alternative contains many short lists.
                    let members = db.sets()[ordinal].members.as_ref().len();
                    let sorted = sorted_cost(members, keys.len()).saturating_mul(2);
                    if db.bitmap(ordinal).is_some() {
                        sorted.min(words.saturating_mul(2))
                    } else {
                        sorted
                    }
                })
                .fold(0usize, usize::saturating_add);
            let posting_work = if complement {
                let mut remaining = keys.iter().copied().peekable();
                (0..n as GeneId)
                    .filter(|&key| {
                        if remaining.peek() == Some(&key) {
                            remaining.next();
                            false
                        } else {
                            true
                        }
                    })
                    .map(|key| db.postings(key).len())
                    .fold(n, usize::saturating_add)
            } else {
                posting_degree(db, keys)
            };
            // One counter exists per stored term, so initializing counters
            // has a cost even when very few ranks are annotated.
            if strategy == OraCounting::Postings
                || strategy == OraCounting::Auto
                    && posting_work.saturating_add(db.sets().len()) <= scan_work
            {
                let mut counts = zeros(db.sets().len(), "projection counts")?;
                if complement {
                    excluded = true;
                    let mut remaining = keys.iter().copied().peekable();
                    for gene in 0..n as GeneId {
                        if remaining.peek() == Some(&gene) {
                            remaining.next();
                        } else {
                            add_postings(
                                db,
                                gene,
                                &mut counts,
                                &mut profile.projected_postings_scanned,
                            );
                        }
                    }
                } else {
                    for &gene in keys {
                        add_postings(
                            db,
                            gene,
                            &mut counts,
                            &mut profile.projected_postings_scanned,
                        );
                    }
                }
                scratch = Some(counts);
            } else if spans.iter().cloned().flatten().any(use_mask) {
                universe_bitmap = Some(bitmap(words, keys)?);
            }
        }
        let backend = if universe_bitmap.is_some() {
            Some(hardware::detect()?)
        } else {
            None
        };
        for ordinal in spans.into_iter().flatten() {
            let members = db.sets()[ordinal].members.as_ref();
            let count = if full {
                members.len()
            } else if let Some(counts) = &scratch {
                let count = counts[ordinal] as usize;
                if excluded {
                    members.len() - count
                } else {
                    count
                }
            } else if let Some(mask) = universe_bitmap
                .as_ref()
                .and_then(|bits| use_mask(ordinal).then_some(bits))
            {
                profile.projected_bitmap_terms += 1;
                hardware::bitmap_overlap_detected(
                    backend.expect("universe bitmap was checked"),
                    mask,
                    db.bitmap(ordinal).expect("eligible dense term"),
                )?
            } else {
                profile.projected_sorted_terms += 1;
                intersect(members, keys).count()
            };
            if (filters.min..=filters.max).contains(&count) {
                eligible.push(Eligible {
                    ordinal,
                    size: count as u32,
                });
            }
        }
        profile.eligible_terms = eligible.len();
        profile.projection_seconds = start.elapsed().as_secs_f64();
        Ok(Self {
            universe: universe.clone(),
            filters,
            eligible,
            projection: profile,
        })
    }

    /// Returns the exact foreground intersection in canonical order.
    pub fn foreground_evidence(
        &self,
        collection: &str,
        id: &str,
        foreground: &[GeneId],
    ) -> Result<Vec<GeneId>> {
        let db = self.universe.database;
        let ordinal = db
            .term_ordinal(collection, id)
            .ok_or_else(|| Error::Invalid(format!("unknown term {collection:?}/{id:?}")))?;
        if self
            .eligible
            .binary_search_by_key(&ordinal, |term| term.ordinal)
            .is_err()
        {
            return Err(Error::Invalid(format!(
                "term {collection:?}/{id:?} is outside the ORA family"
            )));
        }
        let selected = self.universe.normalize_foreground(foreground)?;
        Ok(intersect(db.sets()[ordinal].members.as_ref(), &selected).collect())
    }

    pub(super) fn check_options(&self, options: &OraOptions) -> Result<()> {
        if self.filters == Filters::new(options)? {
            Ok(())
        } else {
            Err(Error::Invalid(
                "ORA projection filters differ from the requested filters".into(),
            ))
        }
    }

    pub fn resident_bytes(&self) -> usize {
        size_of::<Self>()
            + size_of::<Vec<GeneId>>()
            + 4 * size_of::<usize>()
            + self.universe.genes.capacity() * size_of::<GeneId>()
            + self.eligible.capacity() * size_of::<Eligible>()
            + self.filters.collections.capacity() * size_of::<String>()
            + self
                .filters
                .collections
                .iter()
                .map(String::capacity)
                .sum::<usize>()
    }
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
pub struct OraProjectionCacheProfile {
    pub hits: usize,
    pub misses: usize,
    pub evictions: usize,
    pub bytes: usize,
    pub projection_seconds: f64,
    pub postings_scanned: usize,
    pub sorted_terms: usize,
    pub bitmap_terms: usize,
}

/// A byte-bounded, request-local cache. Cache entries share the universe
/// allocation, while plans held by active workers remain live after eviction.
pub struct OraProjectionCache<'a, M = crate::Memberships> {
    entries: VecDeque<(u64, Arc<OraProjection<'a, M>>)>,
    capacity: usize,
    profile: OraProjectionCacheProfile,
}

impl<'a, M: AsRef<[GeneId]>> OraProjectionCache<'a, M> {
    pub fn new(capacity_bytes: usize) -> Self {
        Self {
            entries: VecDeque::new(),
            capacity: capacity_bytes,
            profile: OraProjectionCacheProfile::default(),
        }
    }

    pub fn profile(&self) -> OraProjectionCacheProfile {
        self.profile
    }

    pub fn get(
        &mut self,
        universe: &GeneUniverse<'a, M>,
        options: &OraOptions,
    ) -> Result<Arc<OraProjection<'a, M>>> {
        self.get_with_hash(universe, options, universe.identity)
    }

    pub(super) fn get_with_hash(
        &mut self,
        universe: &GeneUniverse<'a, M>,
        options: &OraOptions,
        hash: u64,
    ) -> Result<Arc<OraProjection<'a, M>>> {
        let filters = Filters::new(options)?;
        // A hash is only a hint. Database keys, exact universe and eligibility
        // filters are verified before reusing a plan.
        if let Some(index) = self.entries.iter().position(|(hint, plan)| {
            *hint == hash
                && std::ptr::eq(plan.universe.database, universe.database)
                && (Arc::ptr_eq(&plan.universe.genes, &universe.genes)
                    || plan.universe.genes() == universe.genes())
                && plan.filters == filters
        }) {
            self.profile.hits += 1;
            let entry = self.entries.remove(index).expect("known cache entry");
            let plan = Arc::clone(&entry.1);
            self.entries.push_back(entry);
            return Ok(plan);
        }
        self.profile.misses += 1;
        let plan = Arc::new(OraProjection::build(universe, filters, OraCounting::Auto)?);
        self.profile.projection_seconds += plan.projection.projection_seconds;
        self.profile.postings_scanned += plan.projection.projected_postings_scanned;
        self.profile.sorted_terms += plan.projection.projected_sorted_terms;
        self.profile.bitmap_terms += plan.projection.projected_bitmap_terms;
        let bytes = cost(&plan);
        if bytes <= self.capacity {
            while self.profile.bytes > self.capacity - bytes {
                let (_, evicted) = self
                    .entries
                    .pop_front()
                    .expect("cached bytes have an owner");
                self.profile.bytes -= cost(&evicted);
                self.profile.evictions += 1;
            }
            self.entries
                .try_reserve(1)
                .map_err(|_| Error::Invalid("could not reserve projection cache".into()))?;
            self.profile.bytes += bytes;
            self.entries.push_back((hash, Arc::clone(&plan)));
        }
        Ok(plan)
    }
}

fn cost<M: AsRef<[GeneId]>>(plan: &OraProjection<'_, M>) -> usize {
    // Deque grows geometrically. Account for up to twice the size of an
    // entry in its backing allocation in addition to the plan.
    plan.resident_bytes() + 2 * size_of::<(u64, Arc<OraProjection<'_, M>>)>()
}

pub(super) fn identity(genes: &[GeneId]) -> u64 {
    let mut hasher = DefaultHasher::new();
    genes.hash(&mut hasher);
    hasher.finish()
}
