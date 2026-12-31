use serde_json::Value;
use std::{
    fs,
    path::PathBuf,
    process::Command,
    sync::atomic::{AtomicU32, Ordering},
};

struct Workspace(PathBuf);
impl Drop for Workspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Workspace {
    fn new() -> Self {
        static ID: AtomicU32 = AtomicU32::new(0);
        let w = Self(std::env::temp_dir().join(format!(
            "kira-perf-test-{}-{}",
            std::process::id(),
            ID.fetch_add(1, Ordering::Relaxed)
        )));
        fs::create_dir(&w.0).unwrap();
        for (name, data) in [
            ("sets", include_str!("fixtures/sets.gmt")),
            ("genes", include_str!("fixtures/universe.tsv")),
            ("fg", "g1\ng2\n"),
            (
                "rank",
                "g1\t4\ng2\t3\ng3\t2\ng4\t1\ng5\t-1\ng6\t-2\ng7\t-3\ng8\t-4\n",
            ),
        ] {
            fs::write(w.0.join(name), data).unwrap();
        }
        for kind in ["genes", "ranking"] {
            let mut data = format!("group\t{kind}\tuniverse\n");
            for i in (0..17).rev() {
                data += &format!(
                    "g{i:03}\t{}\tgenes\n",
                    if kind == "genes" { "fg" } else { "rank" }
                );
            }
            fs::write(w.0.join(format!("{kind}.tsv")), data).unwrap();
        }
        w.call(
            &[
                "db",
                "build",
                "--species",
                "human",
                "--taxonomy-id",
                "9606",
                "--id-type",
                "fixture",
                "--resource-release",
                "test",
                "--gmt",
                "sets",
                "--genes",
                "genes",
                "--output",
                "db",
            ],
            true,
        );
        w
    }
    fn call(&self, args: &[&str], success: bool) -> Value {
        let out = Command::new(env!("CARGO_BIN_EXE_kira-enrichment"))
            .args(args)
            .current_dir(&self.0)
            .output()
            .unwrap();
        assert_eq!(
            out.status.success(),
            success,
            "{args:?} {}",
            String::from_utf8_lossy(&out.stderr)
        );
        if out.stdout.is_empty() || !success {
            Value::Null
        } else {
            serde_json::from_slice(&out.stdout).unwrap()
        }
    }
    fn json(&self, path: &str) -> Value {
        serde_json::from_slice(&fs::read(self.0.join(path)).unwrap()).unwrap()
    }
}

#[test]
fn forced_spill_replays_all_groups_and_reports_exact_cache_reuse() {
    let w = Workspace::new();
    for (method, manifest) in [
        ("ora", "genes.tsv"),
        ("gsea-simple", "ranking.tsv"),
        ("gsea-multilevel", "ranking.tsv"),
    ] {
        let base = [
            "compare",
            "--db",
            "db",
            "--method",
            method,
            "--manifest",
            manifest,
            "--scope",
            "global",
            "--threads",
            "4",
            "--fdr",
            "1",
        ];
        let expected = w.call(&base, true);
        let profile = format!("{method}.json");
        let args = [
            &base[..],
            &[
                "--adjustment-buffer-bytes",
                "64",
                "--memory-limit",
                "8",
                "--temp-dir",
                ".",
                "--profile-json",
                &profile,
                "--out",
                method,
            ],
        ]
        .concat();
        w.call(&args, true);
        let rows = w.json(&format!("{method}/results.json"));
        assert_eq!(expected["groups"], rows);
        assert_eq!(rows.as_array().unwrap().len(), 17);
        let stats = w.json(&profile);
        assert_eq!(stats["execution"]["spilled_families"], 1);
        assert_eq!(stats["execution"]["scratch_live_bytes"], 0);
        assert_eq!(stats["storage"]["actual"], "owned");
        if method == "ora" {
            assert_eq!(stats["analysis"]["projection_cache"]["hits"], 16);
            let occ = w.json("ora/significant_pathway_occurrence.json");
            assert_eq!(occ[0]["groups"].as_array().unwrap().len(), 17);
        }
        let failed = [
            &base[..],
            &[
                "--adjustment-buffer-bytes",
                "64",
                "--scratch-limit",
                "0",
                "--out",
                "blocked",
            ],
        ]
        .concat();
        w.call(&failed, false);
        assert!(!w.0.join("blocked").exists());
    }
    assert!(fs::read_dir(&w.0).unwrap().all(|e| {
        !e.unwrap()
            .file_name()
            .to_string_lossy()
            .starts_with("kira-enrichment-")
    }));
}

#[test]
fn evidence_reduction_preserves_numbers_and_cannot_be_replayed_as_empty() {
    let w = Workspace::new();
    for (method, key, path, evidence) in [
        ("ora", "--genes", "fg", "genes"),
        ("gsea-simple", "--ranking", "rank", "leading_edge"),
    ] {
        let args = [
            method,
            "--db",
            "db",
            "--universe",
            "genes",
            key,
            path,
            "--min-size",
            "1",
            "--fdr",
            "0.25",
        ];
        let all = w.call(&args, true);
        for policy in ["significant", "none"] {
            let result = w.call(
                &[&args[..], &["--evidence", policy, "--db-access", "owned"]].concat(),
                true,
            );
            for (row, expected) in result["results"]
                .as_array()
                .unwrap()
                .iter()
                .zip(all["results"].as_array().unwrap())
            {
                let mut observed = row.clone();
                if policy == "none" || expected["adjusted_p"].as_f64().is_none_or(|p| p > 0.25) {
                    assert!(observed[evidence].is_null());
                    assert_eq!(observed["evidence_omitted"], true);
                    observed.as_object_mut().unwrap().remove("evidence_omitted");
                    observed[evidence] = expected[evidence].clone();
                }
                assert_eq!(&observed, expected);
            }
        }
        w.call(
            &[&args[..], &["--evidence", "none", "--out", method]].concat(),
            true,
        );
    }
    w.call(
        &["interpret", "--db", "db", "--input", "ora/results.json"],
        false,
    );
    w.call(
        &["leading-edge", "--input", "gsea-simple/results.json"],
        false,
    );
    let summary = w.call(
        &["db", "inspect", "db", "--profile-json", "inspection.json"],
        true,
    );
    assert_eq!(summary["gene_count"], 8);
    assert_eq!(
        w.json("inspection.json")["verified_sections"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
    w.call(&["db", "validate", "db", "--db-access", "mapped"], false);
}

#[test]
fn split_combined_replay_keeps_families_separate() {
    let w = Workspace::new();
    let bundle = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/scg");
    let base = [
        "run",
        "--db",
        "db",
        "--bundle",
        bundle.to_str().unwrap(),
        "--method",
        "both",
        "--min-size",
        "1",
        "--max-marker-padj",
        "0.05",
        "--direction",
        "split",
        "--exclude-undefined",
        "--scope",
        "global",
        "--fdr",
        "1",
    ];
    w.call(&[&base[..], &["--out", "a"]].concat(), true);
    w.call(
        &[
            &base[..],
            &[
                "--out",
                "b",
                "--adjustment-buffer-bytes",
                "32",
                "--profile-json",
                "stats",
            ],
        ]
        .concat(),
        true,
    );
    assert_eq!(w.json("stats")["execution"]["spilled_families"], 2);
    for relative in [
        "significant_pathway_occurrence.json",
        "pathway_by_group.tsv",
        "contrasts/c000001/ora/up/results.json",
        "contrasts/c000001/ora/down/results.json",
        "contrasts/c000001/gsea/signed/results.json",
    ] {
        let read = |d: &str| fs::read(w.0.join(d).join(relative)).unwrap();
        assert_eq!(read("a"), read("b"), "{relative}");
    }
}

#[test]
fn compressed_inputs_bind_raw_digests_and_budget_failure_leaves_no_tree() {
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write;
    let w = Workspace::new();
    let file = w.0.join("foreground.gz");
    let mut stream = GzEncoder::new(fs::File::create(&file).unwrap(), Compression::fast());
    stream.write_all(b"gene_id\ng1\ng2\n").unwrap();
    stream.finish().unwrap();
    let args = [
        "ora",
        "--db",
        "db",
        "--universe",
        "genes",
        "--genes",
        "foreground.gz",
    ];
    let result = w.call(&args, true);
    let plain = w.call(&[&args[..args.len() - 1], &["fg"]].concat(), true);
    assert_eq!(result["results"], plain["results"]);
    w.call(&[&args[..], &["--out", "full"]].concat(), true);
    let audit = w.json("full/provenance.json");
    for (name, path) in [
        ("database", "db"),
        ("foreground", "foreground.gz"),
        ("universe", "genes"),
    ] {
        assert_eq!(
            audit["inputs"][name]["sha256"],
            kira_enrichment::input::digest(&w.0.join(path)).unwrap()
        );
    }
    w.call(&[&args[..], &["--out", "full"]].concat(), false);
    assert_eq!(audit, w.json("full/provenance.json"));
    fs::write(w.0.join("large"), "g1\n".repeat(300_000)).unwrap();
    w.call(
        &[
            &args[..args.len() - 1],
            &["large", "--memory-limit", "1", "--out", "too-large"],
        ]
        .concat(),
        false,
    );
    assert!(!w.0.join("too-large").exists());
}

#[test]
fn same_length_background_change_and_reordering_use_exact_projection_keys() {
    let w = Workspace::new();
    fs::write(w.0.join("other"), "g1\ng2\ng3\ng4\ng5\ng6\ng7\n").unwrap();
    fs::write(w.0.join("changed"), "g1\ng2\ng3\ng4\ng5\ng6\ng8\n").unwrap();
    fs::write(w.0.join("reordered"), "g7\ng6\ng5\ng4\ng3\ng2\ng1\n").unwrap();
    fs::write(
        w.0.join("manifest"),
        "group\tgenes\tuniverse\na\tfg\tother\nb\tfg\tchanged\nc\tfg\treordered\n",
    )
    .unwrap();
    let result = w.call(
        &[
            "compare",
            "--db",
            "db",
            "--manifest",
            "manifest",
            "--profile-json",
            "audit",
        ],
        true,
    );
    let cache = &w.json("audit")["analysis"]["projection_cache"];
    assert_eq!(cache["hits"], 1);
    assert_eq!(cache["misses"], 2);
    for (i, name) in ["other", "changed", "reordered"].iter().enumerate() {
        let single = w.call(
            &["ora", "--db", "db", "--genes", "fg", "--universe", name],
            true,
        );
        assert_eq!(result["groups"][i]["results"], single["results"]);
    }
}
