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
    *bytes.last_mut().unwrap() ^= 1;
    w.write("damaged.kenrich", bytes);
    w.error(&["db", "validate", "damaged.kenrich"], "checksum");
    assert_eq!(
        w.json(&["db", "inspect", "damaged.kenrich"])["gene_count"],
        8
    );
}

#[test]
fn upstream_marker_directory_preserves_compound_labels_and_group_families() {
    let w = Workspace::new();
    w.fixture();
    fs::create_dir(w.0.join("scg")).unwrap();
    for (name, bytes) in [
        (
            "markers.tsv",
            &include_bytes!("fixtures/scg/markers.tsv")[..],
        ),
        (
            "summary.json",
            &include_bytes!("fixtures/scg/summary.json")[..],
        ),
        (
            "pipeline_step.json",
            &include_bytes!("fixtures/scg/pipeline_step.json")[..],
        ),
    ] {
        w.write(&format!("scg/{name}"), bytes);
    }
    let output = w.json(&[
        "run",
        "--markers",
        "scg",
        "--universe",
        "universe.tsv",
        "--db",
        "sets.kenrich",
        "--direction",
        "up",
        "--group-by",
        "contrast",
        "--method",
        "ora",
    ]);
    let groups = output["groups"].as_array().unwrap();
    assert_eq!(groups.len(), 2);
    let compound = groups
        .iter()
        .find(|g| g["group"] == "[\"Myeloid\",\"batch 2\"]")
        .unwrap();
    let simple = groups.iter().find(|g| g["group"] == "T cells").unwrap();
    assert_eq!(compound["reference"], "[\"T cells\",\"batch 1\"]");
    assert_eq!(compound["results"][0]["id"], "B");
    assert_eq!(simple["reference"], "rest");
    assert_eq!(simple["results"][0]["id"], "A");
    assert_eq!(output["provenance"]["excluded_marker_rows"], 1);
    assert!(output["provenance"]["inputs"]["marker_pipeline_step"]["sha256"].is_string());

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
