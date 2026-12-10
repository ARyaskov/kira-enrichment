use std::collections::BTreeMap;

use serde::Serialize;

use crate::{
    Database, Error, GeneId, Result, hardware,
    stats::{Adjustment, Alternative, adjust, fisher},
};

/// An explicit experimental universe, bound to the database that assigned its keys.
pub struct GeneUniverse<'a, M = Vec<GeneId>> {
    database: &'a Database<M>,
    genes: Vec<GeneId>,
}

impl<'a, M: AsRef<[GeneId]>> GeneUniverse<'a, M> {
    pub fn new(database: &'a Database<M>, mut genes: Vec<GeneId>) -> Result<Self> {
        normalize(database, &mut genes)?;
        if genes.is_empty() {
            return Err(Error::Invalid("gene universe is empty".into()));
        }
        Ok(Self { database, genes })
    }

    pub fn genes(&self) -> &[GeneId] {
        &self.genes
    }
}

fn normalize(database: &Database<impl AsRef<[GeneId]>>, genes: &mut Vec<GeneId>) -> Result<()> {
    genes.sort_unstable();
    genes.dedup();
    if genes.last().is_some_and(|&id| database.gene(id).is_none()) {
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
}

pub fn ora<'a, M: AsRef<[GeneId]>>(
    universe: &GeneUniverse<'a, M>,
    foreground: &[GeneId],
    options: &OraOptions,
) -> Result<Vec<OraResult<'a>>> {
    let backend = hardware::detect()?;
    if options.min_size == 0 || options.min_size > options.max_size {
        return Err(Error::Invalid(
            "ORA requires 1 <= min size <= max size".into(),
        ));
    }
    let db = universe.database;
    for collection in &options.collections {
        if !db.sets().iter().any(|set| &set.collection == collection) {
            return Err(Error::Invalid(format!("unknown collection {collection:?}")));
        }
    }
    let mut selected = foreground.to_vec();
    normalize(db, &mut selected)?;
    if selected.is_empty() {
        return Err(Error::Invalid("foreground is empty".into()));
    }
    for &gene in &selected {
        if universe.genes.binary_search(&gene).is_err() {
            return Err(Error::Invalid(format!(
                "foreground gene {:?} is outside the universe",
                db.gene(gene).unwrap()
            )));
        }
    }
    let n = universe.genes.len();
    let draws = selected.len();
    let full_dictionary = n == db.gene_count();
    let words = db.gene_count().div_ceil(64);
    let use_bitmap = |size| words >= 4 && size >= words.saturating_mul(2);
    let universe_bitmap =
        (!full_dictionary && use_bitmap(n)).then(|| bitmap(words, &universe.genes));
    let mut bitmap_scratch = Vec::new();
    let mut results = Vec::new();
    let mut families: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    let mut probability_cache = BTreeMap::new();
    for set in db.sets() {
        if !options.collections.is_empty() && !options.collections.contains(&set.collection) {
            continue;
        }
        let members = set.members.as_ref();
        let dense = use_bitmap(members.len()) && universe_bitmap.is_some();
        if dense {
            bitmap_scratch.resize(words, 0);
            bitmap_scratch.fill(0);
            for &id in members {
                bitmap_scratch[id as usize / 64] |= 1 << (id % 64);
            }
        }
        let effective = match &universe_bitmap {
            _ if full_dictionary => members.len(),
            Some(bits) if dense => {
                hardware::bitmap_overlap_detected(backend, &bitmap_scratch, bits)
            }
            _ => intersect(members, &universe.genes).count(),
        };
        if !(options.min_size..=options.max_size).contains(&effective) {
            continue;
        }
        // Evidence is collected in canonical order, even for dense counts.
        let genes: Vec<_> = intersect(members, &selected).collect();
        let overlap = genes.len();
        let key = (effective, overlap);
        let probability = if let Some(&value) = probability_cache.get(&key) {
            value
        } else {
            let value = fisher(
                n as u32,
                effective as u32,
                draws as u32,
                overlap as u32,
                options.alternative,
            )?;
            probability_cache.insert(key, value);
            value
        };
        let gene_ratio = overlap as f64 / draws as f64;
        let background_ratio = effective as f64 / n as f64;
        let family = if options.per_collection {
            &set.collection
        } else {
            ""
        };
        families.entry(family).or_default().push(results.len());
        results.push(OraResult {
            collection: &set.collection,
            id: &set.id,
            name: &set.name,
            population: n,
            foreground: draws,
            original_size: members.len(),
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
            genes,
        });
    }
    for family in families.into_values() {
        let mut logs: Vec<_> = family.iter().map(|&i| results[i].log_p).collect();
        adjust(&mut logs, options.adjustment)?;
        let count = family.len();
        for (index, log) in family.into_iter().zip(logs) {
            results[index].log_adjusted_p = log;
            results[index].adjusted_p = log.exp();
            results[index].family_size = count;
        }
    }
    results.sort_by(|a, b| {
        a.log_adjusted_p
            .total_cmp(&b.log_adjusted_p)
            .then(a.log_p.total_cmp(&b.log_p))
            .then((a.collection, a.id).cmp(&(b.collection, b.id)))
    });
    Ok(results)
}

fn bitmap(words: usize, genes: &[GeneId]) -> Vec<u64> {
    let mut bits = vec![0; words];
    for &id in genes {
        bits[id as usize / 64] |= 1 << (id % 64);
    }
    bits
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

/// Analyze multiple foreground/universe pairs in input order.
///
/// Each job has its own testing family, with the collection scope selected
/// by `options`. Foreground keys must belong to their paired universe's database.
pub fn ora_batch<'a, M: AsRef<[GeneId]> + Sync>(
    jobs: &[(&GeneUniverse<'a, M>, &[GeneId])],
    options: &OraOptions,
    threads: usize,
) -> Result<Vec<Vec<OraResult<'a>>>> {
    if !(1..=64).contains(&threads) {
        return Err(Error::Invalid(
            "ORA batch requires between 1 and 64 threads".into(),
        ));
    }
    let analyze = |jobs: &[(&GeneUniverse<'a, M>, &[GeneId])]| -> Result<Vec<_>> {
        jobs.iter()
            .map(|(universe, foreground)| ora(universe, foreground, options))
            .collect()
    };
    let workers = threads.min(jobs.len());
    if workers <= 1 {
        return analyze(jobs);
    }
    let chunk_size = jobs.len().div_ceil(workers);
    std::thread::scope(|scope| {
        let handles = jobs
            .chunks(chunk_size)
            .map(|chunk| std::thread::Builder::new().spawn_scoped(scope, move || analyze(chunk)))
            .collect::<std::io::Result<Vec<_>>>()?;
        let mut results = Vec::with_capacity(jobs.len());
        for worker in handles {
            results.extend(
                worker
                    .join()
                    .map_err(|_| Error::Invalid("ORA worker panicked".into()))??,
            );
        }
        Ok(results)
    })
}
