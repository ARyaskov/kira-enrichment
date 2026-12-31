use super::*;
use crate::{DatabaseBuilder, Species};
use std::collections::BTreeSet;

fn fixture() -> Database {
    let mut builder = DatabaseBuilder::new(Species {
        taxonomy_id: 9606,
        name: "Planner fixture".into(),
        canonical_namespace: "fixture".into(),
    });
    let genes: Vec<_> = (0..1025).map(|i| format!("g{i:04}")).collect();
    for gene in &genes {
        builder.add_gene(gene.clone());
    }
    for term in 0..43 {
        let collection = if term % 2 == 0 { "a" } else { "b" };
        let members = (0..1024)
            .filter(|&id| (id * (term + 1) + term * 7) % 117 < (term * 17 % 117))
            .map(|id| genes[id].clone());
        builder.add_set(collection, &format!("t{:03}", term / 2), "", "", members);
    }
    builder.build().unwrap()
}

#[test]
fn forced_plans_match_sets_and_exact_fixed_margin_oracle() {
    let db = fixture();
    let backgrounds: Vec<Vec<_>> = vec![
        (0..1025).collect(),
        (0..1025).filter(|gene| gene % 3 != 1).collect(),
        (0..1025).filter(|gene| gene % 97 < 2).collect(),
        (0..1025).filter(|gene| gene % 173 != 13).collect(),
    ];
    for (index, keys) in backgrounds.into_iter().enumerate() {
        let foreground: Vec<_> = keys
            .iter()
            .copied()
            .filter(|gene| gene % 113 < 37)
            .collect();
        let foreground_set: BTreeSet<_> = foreground.iter().copied().collect();
        let universe = GeneUniverse::new(&db, keys.clone()).unwrap();
        let background: BTreeSet<_> = keys.into_iter().collect();
        for alternative in [
            Alternative::Greater,
            Alternative::Less,
            Alternative::TwoSided,
        ] {
            for adjustment in [
                Adjustment::Bh,
                Adjustment::By,
                Adjustment::Bonferroni,
                Adjustment::Holm,
                Adjustment::Hochberg,
                Adjustment::None,
            ] {
                let options = OraOptions {
                    min_size: 2,
                    max_size: 900,
                    alternative,
                    adjustment,
                    collections: if index % 2 == 0 {
                        vec!["b".into()]
                    } else {
                        Vec::new()
                    },
                    per_collection: index % 2 != 0,
                };
                let mut reference = None;
                for strategy in [
                    OraCounting::Postings,
                    OraCounting::Sorted,
                    OraCounting::Bitmap,
                    OraCounting::Auto,
                ] {
                    let projection =
                        OraProjection::new_with_strategy(&universe, &options, strategy).unwrap();
                    let (rows, profile) = projection
                        .analyze_with_strategy(
                            &foreground,
                            &options,
                            &OraExecution::default(),
                            strategy,
                        )
                        .unwrap();
                    let expected = db
                        .sets()
                        .iter()
                        .filter_map(|set| {
                            if !options.collections.is_empty() && set.collection.as_str() != "b" {
                                return None;
                            }
                            let members: BTreeSet<_> = set.members.iter().copied().collect();
                            let effective = members.intersection(&background).count();
                            if !(options.min_size..=options.max_size).contains(&effective) {
                                return None;
                            }
                            let genes: Vec<_> =
                                members.intersection(&foreground_set).copied().collect();
                            Some((
                                (set.collection.as_str(), set.id.as_str()),
                                (effective, genes),
                            ))
                        })
                        .collect::<BTreeMap<_, _>>();
                    assert_eq!(rows.len(), expected.len());
                    assert_eq!(profile.eligible_terms, rows.len());
                    if strategy == OraCounting::Bitmap && index == 1 {
                        assert!(profile.projected_bitmap_terms > 0 && profile.bitmap_terms > 0);
                    }
                    for row in &rows {
                        let (size, evidence) = &expected[&(row.collection, row.id)];
                        assert_eq!(row.effective_size, *size);
                        assert_eq!(row.genes, *evidence);
                        assert_eq!(row.overlap, evidence.len());
                        let independent = fisher(
                            background.len() as u32,
                            *size as u32,
                            foreground.len() as u32,
                            evidence.len() as u32,
                            alternative,
                        )
                        .unwrap();
                        assert_eq!(row.log_p.to_bits(), independent.log_p.to_bits());
                    }
                    let bytes = serde_json::to_vec(&rows).unwrap();
                    if let Some(previous) = &reference {
                        assert_eq!(
                            &bytes, previous,
                            "background {index}, strategy {strategy:?}"
                        );
                    } else {
                        reference = Some(bytes);
                    }
                }
            }
        }
    }
}

#[test]
fn sparse_foreground_uses_only_selected_postings_and_retains_no_hit_rows() {
    let db = fixture();
    let universe = GeneUniverse::new(&db, (0..1025).collect()).unwrap();
    let options = OraOptions {
        max_size: 1025,
        ..OraOptions::default()
    };
    let (rows, profile) =
        ora_profiled(&universe, &[1, 1], &options, &OraExecution::default()).unwrap();
    assert_eq!(profile.postings_scanned, db.postings(1).len());
    assert_eq!(profile.sorted_terms + profile.bitmap_terms, 0);
    assert_eq!(profile.projected_postings_scanned, 0);
    assert!(
        rows.iter()
            .any(|row| row.overlap == 0 && row.genes.is_empty())
    );
    assert_eq!(
        rows.iter().map(|row| row.overlap).sum::<usize>(),
        db.postings(1).len()
    );
}

#[test]
fn projection_cache_compares_exact_universe_and_database_after_hash_match() {
    let a = fixture();
    let b = fixture();
    let options = OraOptions::default();
    let x = GeneUniverse::new(&a, vec![1, 3, 5, 7]).unwrap();
    let reordered = GeneUniverse::new(&a, vec![7, 1, 3, 5, 5]).unwrap();
    let different = GeneUniverse::new(&a, vec![1, 3, 5, 8]).unwrap();
    let other = GeneUniverse::new(&b, vec![1, 3, 5, 7]).unwrap();
    let mut cache = OraProjectionCache::new(8 * 1024 * 1024);
    let first = cache.get_with_hash(&x, &options, 123).unwrap();
    let reused = cache.get_with_hash(&reordered, &options, 123).unwrap();
    let second = cache.get_with_hash(&different, &options, 123).unwrap();
    let third = cache.get_with_hash(&other, &options, 123).unwrap();
    assert!(Arc::ptr_eq(&first, &reused));
    assert!(!Arc::ptr_eq(&first, &second));
    assert!(!Arc::ptr_eq(&first, &third));
    assert_eq!(cache.profile().hits, 1);
    assert_eq!(cache.profile().misses, 3);
    assert!(cache.profile().bytes <= 8 * 1024 * 1024);

    let first_bytes = cost_for_test(first.resident_bytes());
    let mut small_cache = OraProjectionCache::new(first_bytes);
    small_cache.get(&x, &options).unwrap();
    small_cache.get(&different, &options).unwrap();
    small_cache.get(&x, &options).unwrap();
    assert_eq!(small_cache.profile().evictions, 2);
    assert_eq!(small_cache.profile().misses, 3);
    assert!(small_cache.profile().bytes <= first_bytes);
}

fn cost_for_test(plan: usize) -> usize {
    plan + 2 * size_of::<(u64, Arc<OraProjection<'_>>)>()
}

#[test]
fn execution_budget_and_evidence_policies_preserve_semantics() {
    let db = fixture();
    let universe = GeneUniverse::new(&db, (0..1025).collect()).unwrap();
    let options = OraOptions::default();
    let all = ora(&universe, &[0, 1, 2], &options).unwrap();
    for policy in [OraEvidence::None, OraEvidence::Significant] {
        let execution = OraExecution {
            evidence: policy,
            significant_cutoff: 0.0,
            ..OraExecution::default()
        };
        let (rows, _) = ora_profiled(&universe, &[0, 1, 2], &options, &execution).unwrap();
        assert_eq!(all.len(), rows.len());
        for (a, b) in all.iter().zip(&rows) {
            assert_eq!(
                (a.collection, a.id, a.overlap),
                (b.collection, b.id, b.overlap)
            );
            assert_eq!(a.log_adjusted_p.to_bits(), b.log_adjusted_p.to_bits());
            assert!(b.genes.is_empty() && b.evidence_omitted);
        }
    }
    let tiny = OraExecution {
        memory_limit_bytes: 1,
        ..OraExecution::default()
    };
    let err = ora_profiled(&universe, &[0], &options, &tiny).unwrap_err();
    assert!(err.to_string().contains("ORA"));
}

#[test]
fn parallel_large_query_and_batch_preserve_order_and_cache_identity() {
    let mut builder = DatabaseBuilder::new(Species {
        taxonomy_id: 9606,
        name: "Batch fixture".into(),
        canonical_namespace: "fixture".into(),
    });
    let names: Vec<_> = (0..1025).map(|i| format!("g{i:04}")).collect();
    for name in &names {
        builder.add_gene(name.clone());
    }
    for term in 0..1050 {
        let members = (0..(term % 9 + 2)).map(|i| names[(i * 7 + term) % 1025].as_str());
        builder.add_set("c", &format!("t{term:04}"), "", "", members);
    }
    let db = builder.build().unwrap();
    let whole = GeneUniverse::new(&db, (0..1025).collect()).unwrap();
    let small = GeneUniverse::new(&db, (0..512).collect()).unwrap();
    let reversed = GeneUniverse::new(&db, (0..1025).rev().collect()).unwrap();
    let foreground = vec![3, 2, 3, 5, 12];
    let want = OraOptions::default();
    let serial = ora(&whole, &foreground, &want).unwrap();
    let threads = OraExecution {
        threads: 4,
        ..OraExecution::default()
    };
    let (parallel, profile) = ora_profiled(&whole, &foreground, &want, &threads).unwrap();
    assert_eq!(profile.workers, 3);
    assert_eq!(
        serde_json::to_vec(&parallel).unwrap(),
        serde_json::to_vec(&serial).unwrap()
    );
    let jobs = [
        (&whole, foreground.as_slice()),
        (&small, &[3][..]),
        (&reversed, &[1, 2][..]),
        (&whole, &[0][..]),
    ];
    let (batch, profile) = ora_batch_profiled(&jobs, &want, &threads).unwrap();
    assert!((1..=4).contains(&profile.workers));
    assert_eq!(profile.cache.hits, 2);
    assert_eq!(profile.cache.misses, 2);
    for (rows, (universe, foreground)) in batch.iter().zip(jobs) {
        assert_eq!(
            serde_json::to_vec(rows).unwrap(),
            serde_json::to_vec(&ora(universe, foreground, &want).unwrap()).unwrap()
        );
    }
}
