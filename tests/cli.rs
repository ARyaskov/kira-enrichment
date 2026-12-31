use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
    sync::atomic::{AtomicU64, Ordering},
};

use serde_json::Value;

struct Workspace(PathBuf);

impl Workspace {
    fn new() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let dir = std::env::temp_dir().join(format!(
            "kira-cli-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }

    fn command(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_kira-enrichment"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }

    fn json(&self, args: &[&str]) -> Value {
        let result = self.command(args);
        assert!(
            result.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
        serde_json::from_slice(&result.stdout).unwrap()
    }

    fn error(&self, args: &[&str], diagnostic: &str) {
        let result = self.command(args);
        assert!(!result.status.success(), "{args:?}");
        assert!(
            String::from_utf8_lossy(&result.stderr).contains(diagnostic),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }

    fn write(&self, path: &str, content: impl AsRef<[u8]>) {
        fs::write(self.0.join(path), content).unwrap();
    }

    fn fixture(&self) {
        self.write("sets.gmt", include_bytes!("fixtures/sets.gmt"));
        self.write("universe.tsv", include_bytes!("fixtures/universe.tsv"));
        self.write("foreground.tsv", b"g1\ng2\ng1\n");
        self.write("reference.tsv", b"g7\ng8\n");
        self.write(
            "gene-map.tsv",
            "namespace\tidentifier\tcanonical\ttaxonomy_id\nsymbol\tunambiguous\tg1\t9606\nsymbol\talias\tg2\t9606\nsymbol\talias\tg3\t9606\n",
        );
        let args = [
            "db",
            "build",
            "--species",
            "Homo sapiens",
            "--taxonomy-id",
            "9606",
            "--id-type",
            "fixture",
            "--resource-release",
            "synthetic-v1",
            "--gmt",
            "sets.gmt",
            "--genes",
            "universe.tsv",
            "--gene-map",
            "gene-map.tsv",
            "--output",
            "sets.kenrich",
        ];
        assert_eq!(self.json(&args)["gene_count"], 8);
        self.error(&args, "exists");
    }
}

impl Drop for Workspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn explicit_universe_preserves_zero_overlap_family_and_mapping_status() {
    let w = Workspace::new();
    w.fixture();
    let output = w.json(&[
        "ora",
        "--db",
        "sets.kenrich",
        "--genes",
        "foreground.tsv",
        "--universe",
        "universe.tsv",
        "--adjust",
        "bh",
    ]);
    let rows = output["results"].as_array().unwrap();
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0]["id"], "A");
    assert_eq!(rows[0]["population"], 8);
    assert_eq!(rows[0]["foreground"], 2);
    assert_eq!(rows[0]["family_size"], 3);
    assert_eq!(rows[0]["genes"], serde_json::json!(["g1", "g2"]));
    assert!((rows[0]["p_value"].as_f64().unwrap() - 1.0 / 28.0).abs() < 1e-13);
    assert!((rows[0]["adjusted_p"].as_f64().unwrap() - 3.0 / 28.0).abs() < 1e-13);
    let absent = rows.iter().find(|row| row["id"] == "B").unwrap();
    assert_eq!(absent["overlap"], 0);
    assert_eq!(absent["p_value"], 1.0);

    w.write("aliases.tsv", b"unambiguous\nalias\nunknown\n");
    let mappings = w.json(&[
        "map-ids",
        "--db",
        "sets.kenrich",
        "--id-type",
        "symbol",
        "--genes",
        "aliases.tsv",
    ]);
    assert_eq!(
        mappings["mappings"][0]["candidates"],
        serde_json::json!(["g1"])
    );
    assert_eq!(mappings["mappings"][1]["status"], "ambiguous");
    assert_eq!(mappings["mappings"][2]["status"], "unmapped");
    w.error(
        &[
            "ora",
            "--db",
            "sets.kenrich",
            "--genes",
            "foreground.tsv",
            "--universe",
            "reference.tsv",
        ],
        "outside the universe",
    );

    let mut bytes = fs::read(w.0.join("sets.kenrich")).unwrap();
    // Corrupt a forward key, outside the structural and summary regions.
    let slot = 128 + 8 * 64 + 8;
    let key = u64::from_le_bytes(bytes[slot..slot + 8].try_into().unwrap()) as usize;
    bytes[key] ^= 1;
    w.write("damaged.kenrich", bytes);
    w.error(&["db", "validate", "damaged.kenrich"], "checksum");
    assert_eq!(
        w.json(&["db", "inspect", "damaged.kenrich"])["gene_count"],
        8
    );
}

#[test]
fn compare_preserves_group_families() {
    let w = Workspace::new();
    w.fixture();
    w.write("groups.tsv", "group\tgenes\tuniverse\nup\tforeground.tsv\tuniverse.tsv\ndown\treference.tsv\tuniverse.tsv\n");
    let compared = w.json(&[
        "compare",
        "--db",
        "sets.kenrich",
        "--manifest",
        "groups.tsv",
        "--scope",
        "global",
    ]);
    assert_eq!(compared["groups"][0]["group"], "down");
    assert_eq!(compared["groups"][0]["results"][0]["family_size"], 6);
    assert_eq!(compared["groups"][1]["results"][0]["family_size"], 6);
    let parallel = w.json(&[
        "compare",
        "--db",
        "sets.kenrich",
        "--manifest",
        "groups.tsv",
        "--scope",
        "global",
        "--threads",
        "2",
    ]);
    assert_eq!(compared["groups"], parallel["groups"]);
}

#[test]
fn ranked_analysis_validates_completeness_and_writes_leading_edge() {
    let w = Workspace::new();
    w.fixture();
    let ranked = b"g1\t4\ng2\t3\ng3\t2\ng4\t1\ng5\t-1\ng6\t-2\ng7\t-3\ng8\t-4\n";
    w.write("scores.rnk", ranked);
    let args = [
        "gsea-simple",
        "--db",
        "sets.kenrich",
        "--ranking",
        "scores.rnk",
        "--universe",
        "universe.tsv",
        "--min-size",
        "2",
        "--seed",
        "81",
        "--permutations",
        "250",
    ];
    let first = w.json(&args);
    assert_eq!(first, w.json(&args));
    let parallel = w.json(&[&args[..], &["--threads", "2"]].concat());
    assert_eq!(first["results"], parallel["results"]);
    let rows = first["results"].as_array().unwrap();
    let up = rows.iter().find(|row| row["id"] == "A").unwrap();
    let down = rows.iter().find(|row| row["id"] == "B").unwrap();
    assert_eq!(up["es"], 1.0);
    assert_eq!(down["es"], -1.0);
    assert_eq!(up["leading_edge"][0]["gene_id"], "g1");
    assert_eq!(down["leading_edge"][0]["gene_id"], "g8");
    assert!(down["nes"].as_f64().unwrap() < 0.0);
    let result = w.command(&[&args[..], &["--out", "output"]].concat());
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(w.0.join(Path::new("output/leading_edge.tsv")).is_file());
    let report = fs::read_to_string(w.0.join("output/report.html")).unwrap();
    for linked in [
        "results.tsv",
        "significant_pathways.json",
        "leading_edge.tsv",
        "summary.json",
    ] {
        assert!(report.contains(&format!("href=\"{linked}\"")));
        assert!(w.0.join("output").join(linked).is_file());
    }
    let edge = w.json(&["leading-edge", "--input", "output/results.json"]);
    assert_eq!(edge.as_array().unwrap().len(), 3);
    let limited = [&args[..], &["--threads", "2", "--memory-limit", "1"]].concat();
    let limited: Vec<_> = limited
        .iter()
        .map(|arg| if *arg == "250" { "1000000" } else { *arg })
        .collect();
    w.error(&limited, "workspace exceeds");

    w.write(
        "reverse.rnk",
        "g8\t4\ng7\t3\ng6\t2\ng5\t1\ng4\t-1\ng3\t-2\ng2\t-3\ng1\t-4\n",
    );
    w.write("rankings.tsv", "group\tranking\tuniverse\nfirst\tscores.rnk\tuniverse.tsv\nsecond\treverse.rnk\tuniverse.tsv\n");
    let compared = w.json(&[
        "compare",
        "--db",
        "sets.kenrich",
        "--manifest",
        "rankings.tsv",
        "--method",
        "gsea-simple",
        "--scope",
        "global",
        "--min-size",
        "2",
        "--permutations",
        "250",
    ]);
    assert_eq!(compared["groups"][0]["results"][0]["es"], 1.0);
    assert_eq!(compared["groups"][1]["results"][0]["es"], -1.0);
    assert_eq!(
        compared["provenance"]["analysis"]["adjustment_scope"],
        "global"
    );
    assert!(compared["provenance"]["group_inputs"]["second"]["ranking"]["sha256"].is_string());
    w.write("scores.rnk", &ranked[..ranked.len() - b"g8\t-4\n".len()]);
    w.error(&args, "universe");
}

#[test]
fn multilevel_budget_reports_route_outcome_and_uncertainty() {
    let w = Workspace::new();
    w.fixture();
    w.write(
        "scores.rnk",
        b"g1\t4\ng2\t3\ng3\t2\ng4\t1\ng5\t-1\ng6\t-2\ng7\t-3\ng8\t-4\n",
    );
    let args = [
        "gsea-multilevel",
        "--db",
        "sets.kenrich",
        "--ranking",
        "scores.rnk",
        "--universe",
        "universe.tsv",
        "--min-size",
        "2",
        "--score",
        "positive",
        "--permutations",
        "1",
        "--multilevel-max-evaluations",
        "3",
    ];
    let boundary = w.json(&args);
    let rows = boundary["results"].as_array().unwrap();
    assert_eq!(rows.len(), 3);
    assert_eq!(boundary["summary"]["undefined_adjusted_terms"], 2);
    let zero = rows.iter().find(|r| r["id"] == "B").unwrap();
    assert_eq!(zero["es"], 0.);
    assert_eq!(zero["p_value"], 1.);
    assert_eq!(zero["adjusted_p"], 1.);
    assert_eq!(zero["evaluations"], 0);
    assert_eq!(zero["inference_route"], "permutation");
    assert!(zero["diagnostic_interval_method"].is_null());

    // Remove the tiny cap to exercise both interval methods through
    // the same public route. Keep the permutation boundary explicit.
    let ordinary = &args[..args.len() - 2];
    for (count, method) in [
        ("2", "replicate_modified_cox_t"),
        ("8", "replicate_skew_adjusted_lognormal"),
    ] {
        let full = [ordinary, &["--multilevel-replicates", count]].concat();
        let result = w.json(&full);
        let top = result["results"]
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["id"] == "A")
            .unwrap();
        assert_eq!(top["diagnostic_interval_method"], method);
        assert!(
            top["diagnostic_log_lower"].as_f64().unwrap() < top["log_p_value"].as_f64().unwrap()
        );
        assert!(
            top["diagnostic_log_upper"].as_f64().unwrap() > top["log_p_value"].as_f64().unwrap()
        );
        let dir = format!("interval-{count}");
        assert!(
            w.command(&[&full[..], &["--out", &dir]].concat())
                .status
                .success()
        );
        for file in ["results.tsv", "report.html"] {
            assert!(
                fs::read_to_string(w.0.join(&dir).join(file))
                    .unwrap()
                    .contains(method)
            );
        }
    }

    // Make all three positive scores nonzero so each needs the pilot.
    w.write(
        "scores.rnk",
        b"g1\t4\ng7\t3\ng2\t2\ng4\t1\ng5\t-1\ng6\t-2\ng3\t-3\ng8\t-4\n",
    );
    let output = w.json(&args);
    assert_eq!(
        output["provenance"]["analysis"]["multilevel"]["screen_min_exceedances"],
        25
    );
    assert_eq!(
        output["provenance"]["analysis"]["multilevel"]["screen_permutations"],
        1
    );
    let rows = output["results"].as_array().unwrap();
    assert_eq!(rows.len(), 3);
    assert_eq!(output["summary"]["inference_routes"]["multilevel"], 3);
    assert_eq!(
        output["summary"]["computation_outcomes"]["evaluation_budget_exhausted"],
        3
    );
    assert_eq!(output["summary"]["undefined_adjusted_terms"], 3);
    for row in rows {
        assert_eq!(row["inference_route"], "multilevel");
        assert_eq!(row["computation_outcome"], "evaluation_budget_exhausted");
        assert_eq!(row["uncertainty_reliability"], "unavailable");
        assert_eq!(row["evaluations"], 3);
        assert_eq!(row["adjusted_probability_underflow"], false);
        assert!(row["p_value"].is_null());
        assert!(row["log_adjusted_p"].is_null());
    }
}

#[test]
fn go_database_reopens_with_propagated_evidence_and_graph() {
    use std::io::Write;

    let w = Workspace::new();
    w.write("go.obo", include_bytes!("fixtures/go.obo"));
    let annotation = include_bytes!("fixtures/go.gaf");
    let split = annotation.iter().position(|&b| b == b'\n').unwrap() + 1;
    let mut compressed = Vec::new();
    for part in [&annotation[..split], &annotation[split..]] {
        let mut encoder =
            flate2::write::GzEncoder::new(&mut compressed, flate2::Compression::fast());
        encoder.write_all(part).unwrap();
        encoder.finish().unwrap();
    }
    w.write("annotation.gaf", compressed);
    let output = w.json(&[
        "db",
        "build",
        "--species",
        "Homo sapiens",
        "--taxonomy-id",
        "9606",
        "--go-obo",
        "go.obo",
        "--go-gaf",
        "annotation.gaf",
        "--go-evidence",
        "EXP",
        "--resource-release",
        "synthetic-v1",
        "--output",
        "go.kenrich",
    ]);
    assert_eq!(output["ontology_terms"], 4);
    assert_eq!(output["gene_count"], 1);
    assert_eq!(
        w.json(&["ancestors", "--db", "go.kenrich", "GO:9000003"]),
        serde_json::json!(["GO:9000001"])
    );
    let members = w.json(&[
        "members",
        "--db",
        "go.kenrich",
        "--collection",
        "go-bp",
        "--term",
        "GO:9000001",
    ]);
    assert_eq!(members["genes"], serde_json::json!(["FIX:g1"]));
    let semantic = w.json(&[
        "semantic-similarity",
        "--db",
        "go.kenrich",
        "GO:9000001",
        "GO:9000002",
    ]);
    assert!((semantic["similarity"].as_f64().unwrap() - 1.8 / 2.8).abs() < 1e-13);
}

#[test]
fn ora_reports_replay_saved_evidence() {
    let w = Workspace::new();
    w.fixture();
    let results = w.command(&[
        "ora",
        "--db",
        "sets.kenrich",
        "--genes",
        "foreground.tsv",
        "--universe",
        "universe.tsv",
        "--fdr",
        "1",
        "--out",
        "ora-output",
    ]);
    assert!(
        results.status.success(),
        "{}",
        String::from_utf8_lossy(&results.stderr)
    );
    let plot = w.command(&[
        "plot",
        "--db",
        "sets.kenrich",
        "--input",
        "ora-output/results.json",
        "--fdr",
        "1",
    ]);
    assert!(
        plot.status.success(),
        "{}",
        String::from_utf8_lossy(&plot.stderr)
    );
    let from_report = fs::read(w.0.join("ora-output/dotplot.svg")).unwrap();
    assert_eq!(plot.stdout, from_report);
    let text = String::from_utf8(plot.stdout).unwrap();
    assert!(text.contains("Fold enrichment"));
    assert!(text.contains("custom / A"));
    let pipeline: Value =
        serde_json::from_slice(&fs::read(w.0.join("ora-output/pipeline_step.json")).unwrap())
            .unwrap();
    assert_eq!(pipeline["stage"], "ora");
}

#[test]
fn bundle_requires_explicit_root_and_foreground_policy() {
    let w = Workspace::new();
    w.fixture();
    w.write("markers.tsv", "gene_id\ng1\n");
    w.error(
        &[
            "validate-bundle",
            "--bundle",
            "markers.tsv",
            "--db",
            "sets.kenrich",
        ],
        "bundle root",
    );
    w.error(
        &[
            "run",
            "--bundle",
            "missing",
            "--db",
            "sets.kenrich",
            "--out",
            "run",
        ],
        "--max-marker-padj",
    );
    w.error(
        &[
            "run",
            "--bundle",
            "missing",
            "--db",
            "sets.kenrich",
            "--out",
            "run",
            "--method",
            "gsea",
            "--direction",
            "split",
        ],
        "ORA",
    );
    assert!(!w.0.join("run").exists());
}

const CURRENT: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/scg");

impl Workspace {
    fn current() -> Self {
        let w = Self::new();
        w.fixture();
        let dir = w.0.join("bundle/contrasts/c000001");
        fs::create_dir_all(&dir).unwrap();
        fs::copy(
            Path::new(CURRENT).join("manifest.json"),
            w.0.join("bundle/manifest.json"),
        )
        .unwrap();
        for file in fs::read_dir(Path::new(CURRENT).join("contrasts/c000001")).unwrap() {
            let file = file.unwrap();
            fs::copy(file.path(), dir.join(file.file_name())).unwrap();
        }
        w
    }
    fn json_file(&self, path: &str) -> Value {
        serde_json::from_slice(&fs::read(self.0.join(path)).unwrap()).unwrap()
    }
    fn change_manifest(&self, mutate: impl FnOnce(&mut Value)) {
        let mut v = self.json_file("bundle/manifest.json");
        mutate(&mut v);
        self.write("bundle/manifest.json", serde_json::to_vec(&v).unwrap());
    }
    fn change(&self, file: &str, mutate: impl FnOnce(String) -> String) {
        let path = self.0.join("bundle/contrasts/c000001").join(file);
        let old = fs::read_to_string(&path).unwrap();
        let new = mutate(old.clone());
        assert_ne!(old, new);
        fs::write(&path, new).unwrap();
        self.change_manifest(|v| {
            v["contrasts"][0]["artifacts"][file]["sha256"] =
                kira_enrichment::input::digest(&path).unwrap().into()
        });
    }
    fn run_current(&self, out: &str, extra: &[&str]) {
        let mut args = vec![
            "run",
            "--bundle",
            "bundle",
            "--db",
            "sets.kenrich",
            "--strict-universe",
            "--out",
            out,
        ];
        args.extend_from_slice(extra);
        let o = self.command(&args);
        assert!(
            o.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
    }
}
const VALIDATE: &[&str] = &[
    "validate-bundle",
    "--bundle",
    "bundle",
    "--db",
    "sets.kenrich",
];
const RUN: &[&str] = &[
    "run",
    "--bundle",
    "bundle",
    "--db",
    "sets.kenrich",
    "--out",
    "fresh",
    "--max-marker-padj",
    "0.05",
];

#[test]
fn current_bundle_preserves_identifiers_zero_scores_and_the_complete_family() {
    let w = Workspace::current();
    let audit = w.json(VALIDATE);
    let c = &audit["contrasts"][0];
    assert_eq!(c["metadata"]["counts"]["attempted_tests"], 8);
    assert_eq!(c["metadata"]["counts"]["valid_tests"], 7);
    assert_eq!(c["mapping"]["unannotated"], 1);
    assert_eq!(c["tied_adjacent_ranks"], 2);
    w.run_current(
        "both",
        &[
            "--method",
            "both",
            "--direction",
            "split",
            "--max-marker-padj",
            "0.05",
            "--min-size",
            "1",
            "--threads",
            "4",
            "--scope",
            "global",
        ],
    );
    let index = w.json_file("both/index.json");
    for (i, (direction, id, genes)) in [("up", "A", ["g1", "g2"]), ("down", "B", ["g7", "g8"])]
        .into_iter()
        .enumerate()
    {
        assert_eq!(index[i]["direction"], direction);
        assert_eq!(index[i]["threads_used"], 1);
        assert_eq!(index[i]["universe_size"], 7);
        let results = w.json_file(&format!(
            "both/contrasts/c000001/ora/{direction}/results.json"
        ));
        let rows = results.as_array().unwrap();
        assert_eq!(rows.len(), 3);
        let top = rows.iter().find(|r| r["id"] == id).unwrap();
        assert_eq!(top["genes"], serde_json::json!(genes));
        assert_eq!(top["family_size"], 6);
        assert!((top["log_adjusted_p"].as_f64().unwrap() - (1.0_f64 / 7.).ln()).abs() < 1e-12);
        assert!(rows.iter().any(|r| r["overlap"] == 0));
    }
    assert_eq!(index[2]["family_size"], 3);
    let g = w.json_file("both/contrasts/c000001/gsea/signed/results.json");
    for (id, es) in [("A", 1.), ("B", -1.)] {
        let term = g
            .as_array()
            .unwrap()
            .iter()
            .find(|r| r["id"] == id)
            .unwrap();
        assert_eq!(term["es"], es);
        assert_eq!(term["leading_edge"].as_array().unwrap().len(), 2);
    }
    w.run_current("empty", &["--max-marker-padj", "0", "--direction", "split"]);
    assert!(
        w.json_file("empty/index.json")
            .as_array()
            .unwrap()
            .iter()
            .all(|r| r["status"] == "empty_foreground" && r["tested_terms"] == 0)
    );
    w.run_current("none", &["--max-marker-padj", "1", "--min-size", "10"]);
    assert_eq!(
        w.json_file("none/index.json")[0]["status"],
        "no_eligible_terms"
    );
    w.run_current(
        "all",
        &[
            "--max-marker-padj",
            "1",
            "--adjust-scope",
            "per-collection",
            "--threads",
            "4",
        ],
    );
    assert_eq!(w.json_file("all/index.json")[0]["foreground_size"], 7);
    assert_eq!(w.json_file("all/index.json")[0]["threads_used"], 1);
}

#[test]
fn reject_inconsistent_evidence_even_after_rehashing() {
    let w = Workspace::current();
    let cases = [
        ("ranked_genes.tsv", "g3\t0.0\n", "", "incomplete"),
        ("ranked_genes.tsv", "g3\t0.0", "g5\t0.0", "duplicate"),
        ("ranked_genes.tsv", "g3\t0.0", "g3\tNaN", "finite"),
        ("ranked_genes.tsv", "g3\t0.0", "g3\t1.0", "signed"),
        ("ranked_genes.tsv", "g3\t0.0", "outside\t0.0", "unknown"),
        ("gene_universe.tsv", "g1\ttrue", "g1\tfalse", "universe"),
        ("all_tested_genes.tsv", "gene_name", "gene_id", "columns"),
        ("all_tested_genes.tsv", "gene_name\t", "", "columns"),
        ("all_tested_genes.tsv", "g2\tg2", "g1\tg2", "duplicate"),
        (
            "all_tested_genes.tsv",
            "true\ttrue\ttrue",
            "false\ttrue\ttrue",
            "eligibility",
        ),
        (
            "all_tested_genes.tsv",
            "26.474342568528023",
            "27.0",
            "probability",
        ),
        (
            "excluded_genes.tsv",
            "zero_variance",
            "invalid_input",
            "reason",
        ),
        (
            "contrast_metadata.json",
            "\"selected_for_display\": 8",
            "\"selected_for_display\": 7",
            "count",
        ),
        (
            "contrast_metadata.json",
            "group_minus_reference",
            "reference_minus_group",
            "orientation",
        ),
        ("contrast_metadata.json", "welch_t", "raw_u", "score"),
        (
            "contrast_metadata.json",
            "\"n_group\": 12",
            "\"n_group\": 11",
            "size",
        ),
        (
            "contrast_metadata.json",
            "\"kind\": \"pairwise\"",
            "\"kind\": \"one_vs_rest\"",
            "kind",
        ),
        (
            "contrast_metadata.json",
            "\"adjustment\": \"bh\"",
            "\"adjustment\": \"bonferroni\"",
            "configuration",
        ),
    ];
    for (file, old, new, expected) in cases {
        let original =
            fs::read_to_string(Path::new(CURRENT).join("contrasts/c000001").join(file)).unwrap();
        w.change(file, |s| s.replacen(old, new, 1));
        w.error(VALIDATE, expected);
        w.change(file, |_| original);
    }
    w.write("bundle/contrasts/c000001/ranked_genes.tsv", "bad");
    w.error(VALIDATE, "checksum");
    w.error(RUN, "checksum");
    assert!(!w.0.join("fresh").exists());
    assert!(
        fs::read_dir(&w.0).unwrap().all(|p| !p
            .unwrap()
            .file_name()
            .to_string_lossy()
            .ends_with(".tmp"))
    );
}

#[test]
fn manifest_integrity_selectors_and_publication() {
    let w = Workspace::current();
    let original = w.json_file("bundle/manifest.json");
    for (key, bad, expected) in [
        ("taxonomy_id", serde_json::json!(10090), "taxonomy"),
        ("gene_id_namespace", "unknown".into(), "namespace"),
        ("schema", "other".into(), "schema"),
    ] {
        w.change_manifest(|m| m[key] = bad);
        w.error(VALIDATE, expected);
        w.change_manifest(|m| *m = original.clone());
    }
    w.change_manifest(|m| {
        m["contrasts"][0]["artifacts"]["ranked_genes.tsv"]["path"] = "../escape".into()
    });
    w.error(VALIDATE, "unsafe");
    w.change_manifest(|m| {
        let c = m["contrasts"][0].clone();
        m["contrasts"].as_array_mut().unwrap().push(c)
    });
    w.error(VALIDATE, "duplicate");
    w.change_manifest(|m| *m = original);
    for (extra, expected) in [
        (&["--contrast", "c000002"][..], "unknown"),
        (
            &["--contrast", "c000001", "--contrast", "c000001"],
            "duplicate",
        ),
        (
            &["--scope", "global", "--adjust-scope", "per-collection"],
            "incompatible",
        ),
    ] {
        w.error(&[RUN, extra].concat(), expected);
    }
    w.write("fresh", "untouched");
    w.error(RUN, "exists");
    assert_eq!(fs::read_to_string(w.0.join("fresh")).unwrap(), "untouched");
}

#[test]
fn mapping_is_exact_injective_and_independent_of_dictionary_order() {
    use kira_enrichment::{DatabaseBuilder, Species, bundle};
    for (mode, expected) in [
        ("ambiguous", "ambiguous"),
        ("collision", "many-to-one"),
        ("missing", "unmapped"),
        ("valid", ""),
    ] {
        let mut b = DatabaseBuilder::new(Species {
            taxonomy_id: 9606,
            name: "Homo sapiens".into(),
            canonical_namespace: "canonical".into(),
        });
        for i in 1..=8 {
            if i == 1 && mode == "missing" {
                continue;
            }
            let canonical = if i == 1 && mode == "collision" {
                7
            } else {
                9 - i
            };
            b.add_alias("fixture", &format!("g{i}"), &format!("id{canonical}"));
        }
        if mode == "ambiguous" {
            b.add_alias("fixture", "g1", "id2");
        }
        b.add_set("single", "top", "Top", "", ["id8", "id7"]);
        let db = b.build().unwrap();
        let result = bundle::validate(Path::new(CURRENT), &db, true);
        if mode == "valid" {
            assert_eq!(result.unwrap().contrasts[0].mapping.unannotated, 5);
        } else {
            assert!(result.err().unwrap().to_string().contains(expected));
        }
    }
}

#[test]
fn unavailable_and_missing_evidence_do_not_become_zero_estimates() {
    let w = Workspace::current();
    w.change("all_tested_genes.tsv", |s| {
        s.replacen("\t3.7004397174752324\t", "\t\t", 1)
    });
    w.error(
        &[RUN, &["--direction", "up"]].concat(),
        "missing_log2_fold_change",
    );
    w.run_current(
        "skip",
        &[
            "--max-marker-padj",
            "0.05",
            "--direction",
            "up",
            "--exclude-undefined",
        ],
    );
    let item = &w.json_file("skip/index.json")[0];
    assert_eq!(item["foreground_size"], 1);
    assert_eq!(item["exclusions"]["missing_log2_fold_change"], 1);
    w.change("all_tested_genes.tsv", |s| {
        s.lines()
            .enumerate()
            .map(|(i, row)| {
                let mut fields: Vec<_> = row.split('\t').collect();
                if i > 0 && fields[2] == "ok" {
                    fields[3] = "0.0";
                }
                fields.join("\t") + "\n"
            })
            .collect()
    });
    w.change("ranked_genes.tsv", |_| {
        "gene_id\tscore\ng1\t0.0\ng2\t0.0\ng3\t0.0\ng5\t0.0\ng6\t0.0\ng7\t0.0\ng8\t0.0\n".into()
    });
    w.error(VALIDATE, "availability");
    w.change("contrast_metadata.json", |s| {
        let mut m: Value = serde_json::from_str(&s).unwrap();
        m["availability"]["gsea"] =
            serde_json::json!({"available":false,"reason":"constant_ranking"});
        m.to_string()
    });
    w.run_current("unavailable", &["--method", "gsea", "--min-size", "1"]);
    assert_eq!(
        w.json_file("unavailable/summary.json")["status"],
        "unavailable"
    );
    assert_eq!(
        w.json_file("unavailable/index.json")[0]["unavailable_reason"],
        "constant_ranking"
    );
    w.run_current(
        "combined",
        &[
            "--method",
            "both",
            "--max-marker-padj",
            "0.05",
            "--min-size",
            "1",
        ],
    );
    let index = w.json_file("combined/index.json");
    assert_eq!(index[0]["tested_terms"], 3);
    assert_eq!(index[1]["status"], "unavailable");
}

#[test]
fn reject_missing_corrupt_and_redirected_bundle_files() {
    let w = Workspace::current();
    let path = w.0.join("bundle/contrasts/c000001/excluded_genes.tsv");
    fs::write(
        &path,
        b"gene_id\tmethod\tstage\treason\ng4\tora\teligibility\t\xff\n",
    )
    .unwrap();
    w.change_manifest(|v| {
        v["contrasts"][0]["artifacts"]["excluded_genes.tsv"]["sha256"] =
            kira_enrichment::input::digest(&path).unwrap().into()
    });
    w.error(VALIDATE, "UTF-8");
    fs::remove_file(&path).unwrap();
    w.error(VALIDATE, "five");
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(
            Path::new(CURRENT).join("contrasts/c000001/excluded_genes.tsv"),
            path,
        )
        .unwrap();
        w.error(VALIDATE, "symlink");
    }
}

#[test]
fn strict_audit_recomputes_the_upstream_correction() {
    let w = Workspace::current();
    w.change("all_tested_genes.tsv", |s| {
        s.replace("5.870775594603364e-27", "0.1")
            .replace("26.23130451984173", "1.0")
    });
    w.json(VALIDATE);
    w.error(
        &[VALIDATE, &["--strict-universe"]].concat(),
        "adjusted log probability",
    );
}
