use kira_enrichment::{
    execution::{AdjustmentFamily, EvidencePolicy, Execution, ExecutionOptions, Spool},
    stats::{Adjustment, adjust},
};

fn options() -> ExecutionOptions {
    ExecutionOptions {
        memory_limit_bytes: 128 * 1024,
        adjustment_buffer_bytes: Some(64),
        ..ExecutionOptions::default()
    }
}

fn compare(source: &[f64], method: Adjustment, options: ExecutionOptions) {
    let execution = Execution::new(&options).unwrap();
    let mut family = AdjustmentFamily::new(&execution, method).unwrap();
    for &value in source {
        family.push(value).unwrap();
    }
    let mut result = family.finish().unwrap();
    assert_eq!(result.len(), source.len());
    let mut expected = source.to_vec();
    adjust(&mut expected, method).unwrap();
    for value in expected {
        assert_eq!(
            result.next_log().unwrap().unwrap().to_bits(),
            value.to_bits()
        );
    }
    assert_eq!(result.next_log().unwrap(), None);
}

#[test]
fn forced_external_correction_matches_memory_bit_for_bit() {
    let source: Vec<_> = (0..1025)
        .map(|i| match i % 11 {
            0 => f64::NEG_INFINITY,
            1 => 0.,
            2 => -0.,
            _ => -((i * 17 % 101) as f64 / 13. + (i % 2) as f64 * 900.),
        })
        .collect();
    for method in [
        Adjustment::None,
        Adjustment::Bonferroni,
        Adjustment::Bh,
        Adjustment::By,
        Adjustment::Holm,
        Adjustment::Hochberg,
    ] {
        for values in [&[][..], &source[..1], &source[..]] {
            compare(values, method, options());
            compare(values, method, ExecutionOptions::default());
        }
    }
}

#[test]
fn scratch_quota_and_memory_admission_fail_and_release() {
    let user_parent =
        std::env::temp_dir().join(format!("kenrich-execution-test-{}", std::process::id()));
    std::fs::create_dir(&user_parent).unwrap();
    let execution = Execution::new(&ExecutionOptions {
        temp_dir: Some(user_parent.clone()),
        scratch_limit_bytes: 8,
        ..options()
    })
    .unwrap();
    {
        let _held = execution.reserve("test", 120 * 1024).unwrap();
        assert!(execution.reserve("second reservation", 12 * 1024).is_err());
    }
    assert_eq!(execution.profile().live_bytes, 0);
    {
        let mut spool = Spool::<String>::new(&execution).unwrap();
        let payload = "0123456789".repeat(5000);
        assert!(spool.push(&payload).and_then(|()| spool.finish()).is_err());
    }
    assert_eq!(execution.profile().scratch_live_bytes, 0);
    drop(execution);
    assert_eq!(std::fs::read_dir(&user_parent).unwrap().count(), 0);
    std::fs::remove_dir(user_parent).unwrap();
}

#[test]
fn replay_preserves_exact_finite_values_and_order() {
    let execution = Execution::new(&options()).unwrap();
    let mut spool = Spool::<(u64, f64)>::new(&execution).unwrap();
    for i in 0..257 {
        let value = f64::from_bits(1.0_f64.to_bits() + i);
        spool.push(&(i, value)).unwrap();
    }
    let mut replay = spool.finish().unwrap();
    for i in 0..257 {
        let (index, value) = replay.next_record().unwrap().unwrap();
        assert_eq!((index, value.to_bits()), (i, 1.0_f64.to_bits() + i));
    }
    assert!(replay.next_record().unwrap().is_none());
}

#[test]
fn current_bundle_forced_spill_replays_each_method_in_original_order() {
    use kira_enrichment::{
        DatabaseBuilder, OraOptions, Species,
        bundle::{Direction, Options, Results, Selection, execute_with_execution},
        gsea::GseaOptions,
    };
    use serde_json::{Value, json};
    use std::path::Path;

    let mut builder = DatabaseBuilder::new(Species {
        taxonomy_id: 9606,
        name: "Homo sapiens".into(),
        canonical_namespace: "fixture".into(),
    });
    for gene in ["g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8"] {
        builder.add_gene(gene);
    }
    builder.add_set("custom", "A", "First", "", ["g1", "g2"]);
    builder.add_set("custom", "B", "Last", "", ["g7", "g8"]);
    builder.add_set("custom", "C", "Mixed", "", ["g1", "g5", "g6"]);
    let db = builder.build().unwrap();
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/scg");
    let options = Options {
        ora: Some((
            Selection {
                max_marker_padj: 0.05,
                min_abs_log2fc: None,
                direction: Direction::Split,
                exclude_undefined: false,
            },
            OraOptions::default(),
        )),
        gsea: Some(GseaOptions::default()),
        ora_threads: 4,
        global: true,
        strict_universe: true,
        contrasts: Vec::new(),
    };
    let run = |budget: ExecutionOptions| {
        let execution = Execution::new(&budget).unwrap();
        let mut comparisons: Vec<Value> = Vec::new();
        execute_with_execution(&fixture, &db, &options, &execution, |group| {
            let values = match group.results {
                Results::Ora(rows) => json!(rows),
                Results::Gsea(rows) => json!(rows),
            };
            comparisons.push(json!({
                "direction": group.direction,
                "family_size": group.family_size,
                "records": values,
            }));
            Ok(())
        })
        .unwrap();
        let profile = execution.profile();
        (comparisons, profile.spilled_families)
    };
    let (memory, no_spill) = run(ExecutionOptions::default());
    let (file, spills) = run(ExecutionOptions {
        adjustment_buffer_bytes: Some(16),
        ..ExecutionOptions::default()
    });
    assert_eq!(no_spill, 0);
    assert_eq!(spills, 2);
    assert_eq!(file, memory);
    assert_eq!(file[0]["family_size"], 6);
    assert_eq!(file[1]["family_size"], 6);
    assert_eq!(file[2]["family_size"], 3);
    assert_eq!(file[2]["direction"], "signed");
    for evidence in [EvidencePolicy::Significant, EvidencePolicy::None] {
        let cutoff = 0.2_f64;
        let (actual, _) = run(ExecutionOptions {
            evidence,
            significant_cutoff: cutoff,
            adjustment_buffer_bytes: Some(16),
            ..ExecutionOptions::default()
        });
        let mut expected = memory.clone();
        let mut omitted = 0;
        for group in &mut expected {
            for row in group["records"].as_array_mut().unwrap() {
                let retain = evidence == EvidencePolicy::Significant
                    && row["log_adjusted_p"]
                        .as_f64()
                        .is_some_and(|value| value <= cutoff.ln());
                if !retain {
                    omitted += 1;
                    row["evidence_omitted"] = json!(true);
                    for key in ["genes", "leading_edge", "leading_edge_details"] {
                        if row.get(key).is_some() {
                            row[key] = json!([]);
                        }
                    }
                }
            }
        }
        assert!(omitted > 0);
        assert_eq!(actual, expected);
    }
}

#[test]
fn forced_external_corrections_match_base_r() {
    // R 4.6.2 stats::p.adjust on [.01, 1, .04, .01, .5].
    let raw = [0.01_f64, 1., 0.04, 0.01, 0.5];
    for (method, expected) in [
        (Adjustment::None, raw),
        (Adjustment::Bonferroni, [0.05, 1., 0.2, 0.05, 1.]),
        (
            Adjustment::Bh,
            [0.025, 1., 0.06666666666666667, 0.025, 0.625],
        ),
        (
            Adjustment::By,
            [
                0.05708333333333333,
                1.,
                0.15222222222222223,
                0.05708333333333333,
                1.,
            ],
        ),
        (Adjustment::Holm, [0.05, 1., 0.12, 0.05, 1.]),
        (Adjustment::Hochberg, [0.04, 1., 0.12, 0.04, 1.]),
    ] {
        let execution = Execution::new(&options()).unwrap();
        let mut family = AdjustmentFamily::new(&execution, method).unwrap();
        for value in raw {
            family.push(value.ln()).unwrap();
        }
        let mut adjusted = family.finish().unwrap();
        assert_eq!(execution.profile().spilled_families, 1);
        for expected in expected {
            let actual = adjusted.next_log().unwrap().unwrap().exp();
            assert!(
                (actual - expected).abs() < 1e-15,
                "{method:?} {actual} {expected}"
            );
        }
    }
}

#[test]
fn replay_switches_between_buffered_scalars_and_spanning_records() {
    let execution = Execution::new(&options()).unwrap();
    let mut spool = Spool::<serde_json::Value>::new(&execution).unwrap();
    let mut expected = Vec::new();
    for n in [0, 1, 8190, 8191, 8192, 8193, 130_000, 2] {
        expected.extend([
            serde_json::json!("a\nb".repeat(n)),
            serde_json::json!(n),
            serde_json::json!([n, true, null]),
        ]);
    }
    for row in &expected {
        spool.push(row).unwrap();
    }
    let mut replay = spool.finish().unwrap();
    for value in expected {
        assert_eq!(replay.next_record().unwrap(), Some(value));
    }
    assert_eq!(replay.next_record().unwrap(), None);
    drop(replay);
    assert_eq!(execution.profile().live_bytes, 0);
    assert_eq!(execution.profile().scratch_live_bytes, 0);
}
