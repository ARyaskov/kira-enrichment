//! Evidence-backed summaries and overlaps between complete database gene sets.
//!
//! Jaccard similarities use the original database memberships, not their
//! projection into the ORA universe. Supporting genes in summaries are the
//! foreground overlaps recorded by ORA.

use std::collections::{HashMap, HashSet};
use std::fmt::Write;

use serde::Serialize;

use crate::gsea::GseaResult;
use crate::{Database, Error, GeneId, OraResult, Result};

/// Jaccard similarity of two sets of gene keys. Duplicate keys count once.
/// Two empty sets have similarity 1.
pub fn jaccard(left: &[GeneId], right: &[GeneId]) -> f64 {
    let mut left = left.to_vec();
    let mut right = right.to_vec();
    left.sort_unstable();
    right.sort_unstable();
    left.dedup();
    right.dedup();
    sorted_jaccard(&left, &right)
}

fn sorted_jaccard(left: &[GeneId], right: &[GeneId]) -> f64 {
    let intersection = crate::ora::intersect(left, right).count();
    jaccard_count(left.len(), right.len(), intersection)
}

fn jaccard_count(left: usize, right: usize, intersection: usize) -> f64 {
    let union = left + right - intersection;
    if union == 0 {
        1.0
    } else {
        intersection as f64 / union as f64
    }
}

struct Candidates {
    row_by_ordinal: HashMap<usize, usize>,
    counts: Vec<usize>,
    touched: Vec<usize>,
}

impl Candidates {
    fn new(capacity: usize) -> Self {
        Self {
            row_by_ordinal: HashMap::with_capacity(capacity),
            counts: vec![0; capacity],
            touched: Vec::new(),
        }
    }

    fn insert(&mut self, db: &Database<impl AsRef<[GeneId]>>, row: &OraResult<'_>, index: usize) {
        let ordinal = db
            .term_ordinal(row.collection, row.id)
            .expect("selected term ordinal");
        self.row_by_ordinal.insert(ordinal, index);
    }

    fn scan(
        &mut self,
        db: &Database<impl AsRef<[GeneId]>>,
        members: &[GeneId],
        start: usize,
        targets: usize,
        cutoff: f64,
    ) -> bool {
        // A zero threshold includes disjoint terms. An empty query can also
        // match another empty set without appearing in any posting list.
        if cutoff == 0.0 || members.is_empty() || targets == 0 {
            return false;
        }
        let degree = members
            .iter()
            .map(|&gene| db.postings(gene).len())
            .fold(0usize, usize::saturating_add);
        // A posting requires a selected-term lookup. Prefer ordered pairwise
        // intersections when posting work is no smaller than list traversal.
        if degree.saturating_mul(4) > members.len().saturating_mul(targets) {
            return false;
        }
        for row in self.touched.drain(..) {
            self.counts[row] = 0;
        }
        for &gene in members {
            for &ordinal in db.postings(gene) {
                let Some(&row) = self.row_by_ordinal.get(&(ordinal as usize)) else {
                    continue;
                };
                if row < start {
                    continue;
                }
                if self.counts[row] == 0 {
                    self.touched.push(row);
                }
                self.counts[row] += 1;
            }
        }
        self.touched.sort_unstable();
        true
    }
}

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct Term {
    pub collection: String,
    pub id: String,
    pub name: String,
    pub adjusted_p: f64,
}

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct Theme {
    pub representative: Term,
    /// Terms assigned directly to the representative, with their similarities.
    pub members: Vec<ThemeMember>,
}

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct ThemeMember {
    pub term: Term,
    pub similarity: f64,
}

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct Edge {
    pub source: usize,
    pub target: usize,
    pub jaccard: f64,
}

#[derive(Debug, Clone, Serialize, PartialEq)]
pub struct Network {
    pub nodes: Vec<Term>,
    pub edges: Vec<Edge>,
}

fn threshold(value: f64, name: &str) -> Result<()> {
    if !value.is_finite() || !(0.0..=1.0).contains(&value) {
        return Err(Error::Invalid(format!(
            "{name} must be finite and in [0, 1]"
        )));
    }
    Ok(())
}

fn term(row: &OraResult<'_>) -> Term {
    Term {
        collection: row.collection.to_owned(),
        id: row.id.to_owned(),
        name: row.name.to_owned(),
        adjusted_p: row.adjusted_p,
    }
}

fn selected<'a, 'b>(
    db: &'a Database<impl AsRef<[GeneId]>>,
    rows: &'b [OraResult<'_>],
    cutoff: f64,
) -> Result<Vec<(&'b OraResult<'b>, &'a [GeneId])>> {
    threshold(cutoff, "adjusted p-value cutoff")?;
    let mut seen = HashSet::new();
    let mut selected = Vec::new();
    for row in rows {
        if !row.adjusted_p.is_finite()
            || !(0.0..=1.0).contains(&row.adjusted_p)
            || row.log_adjusted_p.is_nan()
            || row.log_adjusted_p > 0.0
            || row.log_p.is_nan()
            || row.log_p > 0.0
        {
            return Err(Error::Invalid(
                "invalid ORA probability in interpretation".into(),
            ));
        }
        if row.log_adjusted_p > cutoff.ln() {
            continue;
        }
        let key = (row.collection, row.id);
        if !seen.insert(key) {
            return Err(Error::Invalid(format!(
                "duplicate ORA term {:?}/{:?}",
                row.collection, row.id
            )));
        }
        let ordinal = db.term_ordinal(row.collection, row.id).ok_or_else(|| {
            Error::Invalid(format!(
                "ORA term {:?}/{:?} is absent from the database",
                row.collection, row.id
            ))
        })?;
        let members = db.sets()[ordinal].members.as_ref();
        if (row.evidence_omitted && !row.genes.is_empty())
            || (!row.evidence_omitted && row.genes.len() != row.overlap)
            || row
                .genes
                .iter()
                .any(|&gene| members.binary_search(&gene).is_err())
        {
            return Err(Error::Invalid(format!(
                "invalid supporting gene for {:?}/{:?}",
                row.collection, row.id
            )));
        }
        selected.push((row, members));
    }
    let order = |(a, _): &(&OraResult<'_>, &[GeneId]), (b, _): &(&OraResult<'_>, &[GeneId])| {
        a.log_adjusted_p
            .total_cmp(&b.log_adjusted_p)
            .then(a.log_p.total_cmp(&b.log_p))
            .then((a.collection, a.id).cmp(&(b.collection, b.id)))
    };
    if !selected.is_sorted_by(|a, b| !order(a, b).is_gt()) {
        selected.sort_unstable_by(order);
    }
    Ok(selected)
}

/// Greedily assign each significant term to the first similar representative.
/// Significance order is adjusted log p-value, log p-value, collection, and ID.
pub fn simplify(
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[OraResult<'_>],
    adjusted_cutoff: f64,
    jaccard_cutoff: f64,
) -> Result<Vec<Theme>> {
    simplify_with(
        db,
        rows,
        adjusted_cutoff,
        jaccard_cutoff,
        Similarity::Jaccard,
    )
}

#[derive(Clone, Copy, Debug)]
pub enum Similarity {
    Jaccard,
    Wang,
}

/// Reduce significant results without changing their original statistical family.
pub fn simplify_with(
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[OraResult<'_>],
    adjusted_cutoff: f64,
    similarity_cutoff: f64,
    comparison: Similarity,
) -> Result<Vec<Theme>> {
    let rows = selected(db, rows, adjusted_cutoff)?;
    simplify_selected(db, &rows, similarity_cutoff, comparison)
}

fn simplify_selected(
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[(&OraResult<'_>, &[GeneId])],
    similarity_cutoff: f64,
    comparison: Similarity,
) -> Result<Vec<Theme>> {
    threshold(similarity_cutoff, "similarity cutoff")?;
    let ontology = match comparison {
        Similarity::Jaccard => None,
        Similarity::Wang => Some(
            db.ontology()?
                .ok_or_else(|| Error::Invalid("Wang reduction requires a GO ontology".into()))?,
        ),
    };
    let mut themes: Vec<Theme> = Vec::new();
    let mut representatives: Vec<(&OraResult<'_>, &[GeneId])> = Vec::new();
    let mut candidates = Candidates::new(if ontology.is_none() { rows.len() } else { 0 });
    for &(row, members) in rows {
        let assignment = if ontology.is_none()
            && candidates.scan(db, members, 0, representatives.len(), similarity_cutoff)
        {
            candidates.touched.iter().find_map(|&index| {
                let similarity = jaccard_count(
                    members.len(),
                    representatives[index].1.len(),
                    candidates.counts[index],
                );
                (similarity >= similarity_cutoff).then_some((index, similarity))
            })
        } else {
            let mut assignment = None;
            for (index, &(representative, genes)) in representatives.iter().enumerate() {
                let similarity = if let Some(graph) = ontology {
                    if row.collection == representative.collection
                        && matches!(row.collection, "go-bp" | "go-mf" | "go-cc")
                    {
                        graph.wang_similarity(row.id, representative.id)?
                    } else {
                        None
                    }
                } else {
                    Some(sorted_jaccard(members, genes))
                };
                if let Some(similarity) = similarity.filter(|&value| value >= similarity_cutoff) {
                    assignment = Some((index, similarity));
                    break;
                }
            }
            assignment
        };
        if let Some((index, similarity)) = assignment {
            themes[index].members.push(ThemeMember {
                term: term(row),
                similarity,
            });
        } else {
            if ontology.is_none() {
                candidates.insert(db, row, representatives.len());
            }
            representatives.push((row, members));
            themes.push(Theme {
                representative: term(row),
                members: Vec::new(),
            });
        }
    }
    Ok(themes)
}

/// Construct an undirected network of significant terms using full gene sets.
pub fn network(
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[OraResult<'_>],
    adjusted_cutoff: f64,
    jaccard_cutoff: f64,
) -> Result<Network> {
    threshold(jaccard_cutoff, "Jaccard cutoff")?;
    let rows = selected(db, rows, adjusted_cutoff)?;
    let nodes = rows.iter().map(|(row, _)| term(row)).collect();
    let mut edges = Vec::new();
    visit_edges(db, &rows, jaccard_cutoff, |edge| {
        edges.push(edge);
        Ok(())
    })?;
    Ok(Network { nodes, edges })
}

fn visit_edges(
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[(&OraResult<'_>, &[GeneId])],
    jaccard_cutoff: f64,
    mut emit: impl FnMut(Edge) -> Result<()>,
) -> Result<()> {
    let mut candidates = Candidates::new(rows.len());
    for (index, &(row, _)) in rows.iter().enumerate() {
        candidates.insert(db, row, index);
    }
    for (source, &(_, members)) in rows.iter().enumerate() {
        let mut edge = |target, similarity| {
            if similarity >= jaccard_cutoff {
                emit(Edge {
                    source,
                    target,
                    jaccard: similarity,
                })?;
            }
            Ok::<_, Error>(())
        };
        if candidates.scan(
            db,
            members,
            source + 1,
            rows.len() - source - 1,
            jaccard_cutoff,
        ) {
            for &target in &candidates.touched {
                edge(
                    target,
                    jaccard_count(
                        members.len(),
                        rows[target].1.len(),
                        candidates.counts[target],
                    ),
                )?;
            }
        } else {
            for (target, &(_, other)) in rows.iter().enumerate().skip(source + 1) {
                edge(target, sorted_jaccard(members, other))?;
            }
        }
    }
    Ok(())
}

fn escape(text: &str) -> String {
    let mut escaped = String::with_capacity(text.len());
    for character in text.chars() {
        match character {
            '&' => escaped.push_str("&amp;"),
            '<' => escaped.push_str("&lt;"),
            '>' => escaped.push_str("&gt;"),
            '"' => escaped.push_str("&quot;"),
            '\'' => escaped.push_str("&apos;"),
            '\u{0}'..='\u{8}'
            | '\u{b}'
            | '\u{c}'
            | '\u{e}'..='\u{1f}'
            | '\u{fffe}'
            | '\u{ffff}' => escaped.push('\u{fffd}'),
            _ => escaped.push(character),
        }
    }
    escaped
}

const GRAPHML_HEADER: &str = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<graphml xmlns=\"http://graphml.graphdrawing.org/xmlns\">\n<key id=\"collection\" for=\"node\" attr.name=\"collection\" attr.type=\"string\"/>\n<key id=\"term_id\" for=\"node\" attr.name=\"term_id\" attr.type=\"string\"/>\n<key id=\"name\" for=\"node\" attr.name=\"name\" attr.type=\"string\"/>\n<key id=\"adjusted_p\" for=\"node\" attr.name=\"adjusted_p\" attr.type=\"double\"/>\n<key id=\"jaccard\" for=\"edge\" attr.name=\"jaccard\" attr.type=\"double\"/>\n<graph id=\"enrichment\" edgedefault=\"undirected\">\n";

fn graphml_node(
    output: &mut impl std::io::Write,
    index: usize,
    collection: &str,
    id: &str,
    name: &str,
    adjusted_p: f64,
) -> Result<()> {
    writeln!(
        output,
        "<node id=\"n{index}\"><data key=\"collection\">{}</data><data key=\"term_id\">{}</data><data key=\"name\">{}</data><data key=\"adjusted_p\">{}</data></node>",
        escape(collection),
        escape(id),
        escape(name),
        adjusted_p
    )?;
    Ok(())
}

fn graphml_edge(output: &mut impl std::io::Write, index: usize, edge: &Edge) -> Result<()> {
    writeln!(
        output,
        "<edge id=\"e{index}\" source=\"n{}\" target=\"n{}\"><data key=\"jaccard\">{}</data></edge>",
        edge.source, edge.target, edge.jaccard
    )?;
    Ok(())
}

impl Network {
    /// Serialize this network as GraphML with deterministic node identifiers.
    pub fn to_graphml(&self) -> String {
        let mut output = Vec::new();
        output.extend_from_slice(GRAPHML_HEADER.as_bytes());
        for (index, node) in self.nodes.iter().enumerate() {
            graphml_node(
                &mut output,
                index,
                &node.collection,
                &node.id,
                &node.name,
                node.adjusted_p,
            )
            .expect("writing to Vec");
        }
        for (index, edge) in self.edges.iter().enumerate() {
            graphml_edge(&mut output, index, edge).expect("writing to Vec");
        }
        output.extend_from_slice(b"</graph>\n</graphml>\n");
        String::from_utf8(output).expect("GraphML writer emits UTF-8")
    }
}

/// Write GraphML in canonical significance order with at most one source's
/// candidate edges in memory.
pub fn write_network_graphml(
    mut output: impl std::io::Write,
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[OraResult<'_>],
    adjusted_cutoff: f64,
    jaccard_cutoff: f64,
) -> Result<()> {
    threshold(jaccard_cutoff, "Jaccard cutoff")?;
    let rows = selected(db, rows, adjusted_cutoff)?;
    output.write_all(GRAPHML_HEADER.as_bytes())?;
    for (index, &(row, _)) in rows.iter().enumerate() {
        graphml_node(
            &mut output,
            index,
            row.collection,
            row.id,
            row.name,
            row.adjusted_p,
        )?;
    }
    let mut index = 0;
    visit_edges(db, &rows, jaccard_cutoff, |edge| {
        graphml_edge(&mut output, index, &edge)?;
        index += 1;
        Ok(())
    })?;
    output.write_all(b"</graph>\n</graphml>\n")?;
    output.flush()?;
    Ok(())
}

fn require_supporting_genes(rows: &[(&OraResult<'_>, &[GeneId])]) -> Result<()> {
    if rows.iter().any(|(row, _)| row.evidence_omitted) {
        return Err(Error::Invalid(
            "report requires supporting genes omitted by the evidence policy".into(),
        ));
    }
    Ok(())
}

/// Describe significant terms using only their recorded ORA evidence.
pub fn interpret(
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[OraResult<'_>],
    adjusted_cutoff: f64,
) -> Result<String> {
    let rows = selected(db, rows, adjusted_cutoff)?;
    require_supporting_genes(&rows)?;
    if rows.is_empty() {
        return Ok("No terms met the adjusted p-value cutoff.\n".into());
    }
    let mut output = String::new();
    for (row, _) in rows {
        let genes: Vec<_> = row
            .genes
            .iter()
            .map(|&id| db.gene(id).expect("validated gene"))
            .collect();
        writeln!(output, "{} / {} ({}): {} of {} foreground genes overlap; adjusted p-value {}; supporting genes: {}.", row.collection, row.id, row.name, row.overlap, row.foreground, row.adjusted_p, genes.join(", ")).unwrap();
    }
    Ok(output)
}

/// Draw up to twenty significant terms in log-adjusted-p order.
pub fn dotplot_svg(
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[OraResult<'_>],
    cutoff: f64,
) -> Result<String> {
    let selected = selected(db, rows, cutoff)?;
    dotplot_selected(&selected)
}

fn dotplot_selected(selected: &[(&OraResult<'_>, &[GeneId])]) -> Result<String> {
    let shown = &selected[..selected.len().min(20)];
    let height = 130 + shown.len() * 28;
    let max_fold = shown
        .iter()
        .map(|(r, _)| r.fold_enrichment)
        .fold(1.0, f64::max);
    if !max_fold.is_finite()
        || shown
            .iter()
            .any(|(row, _)| !row.fold_enrichment.is_finite() || row.fold_enrichment < 0.0)
    {
        return Err(Error::Invalid("invalid fold enrichment in plot".into()));
    }
    let max_overlap = shown
        .iter()
        .map(|(r, _)| r.overlap)
        .max()
        .unwrap_or(1)
        .max(1);
    let mut output = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 {height}" width="900" height="{height}" role="img" aria-labelledby="enrichment-title enrichment-desc">
<title id="enrichment-title">ORA enrichment dot plot</title>
<desc id="enrichment-desc">Terms are ordered by adjusted p-value. Horizontal position represents fold enrichment and circle area represents foreground overlap.</desc>
<rect width="900" height="{height}" fill="white"/>
<g font-family="system-ui,sans-serif" font-size="13" fill="#193344">
<text x="28" y="27" font-size="19" font-weight="600">ORA enrichment</text>
<text x="28" y="49">Showing {} of {} significant terms. Circle area represents foreground overlap.</text>
"##,
        shown.len(),
        selected.len()
    );
    if shown.is_empty() {
        output.push_str(r#"<text x="28" y="85">No terms met the cutoff.</text></g></svg>"#);
        return Ok(output);
    }
    let baseline = 66 + shown.len() * 28;
    for tick in 0..=4 {
        let x = 340 + 126 * tick;
        let label = max_fold * f64::from(tick) / 4.0;
        writeln!(output, r##"<path d="M {x} 65 V {baseline}" stroke="#d9e3e8"/><text x="{x}" y="{}" text-anchor="middle">{label:.2}</text>"##, baseline + 20).unwrap();
    }
    for (index, (row, _)) in shown.iter().enumerate() {
        let y = 79 + index * 28;
        let x = 340.0 + 504.0 * (row.fold_enrichment / max_fold);
        let radius = 9.0 * (row.overlap as f64 / max_overlap as f64).sqrt();
        let label = format!("{} / {} {}", row.collection, row.id, row.name);
        let mut short: String = label.chars().take(43).collect();
        if label.chars().count() > 43 {
            short.push('…');
        }
        writeln!(output, r##"<text x="330" y="{}" text-anchor="end"><title>{}</title>{}</text><circle cx="{x:.3}" cy="{y}" r="{radius:.3}" fill="#11758c"><title>{}; fold enrichment {:.4}; overlap {}; log adjusted p {:.4}</title></circle>"##,
            y + 4, escape(&label), escape(&short), escape(&label), row.fold_enrichment, row.overlap, row.log_adjusted_p).unwrap();
    }
    writeln!(
        output,
        r#"<text x="592" y="{}" text-anchor="middle">Fold enrichment</text></g></svg>"#,
        baseline + 45
    )
    .unwrap();
    Ok(output)
}

/// Produce a self-contained HTML table and evidence summary.
/// Write a preranked GSEA report using the stored inference diagnostics.
pub fn write_gsea_report(
    mut output: impl std::io::Write,
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[GseaResult],
) -> Result<()> {
    write!(
        output,
        "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\"><title>Preranked GSEA report</title></head><body><h1>Preranked GSEA report</h1><p>{} (taxon {}). {} tested terms.</p><p>Raw log p bounds are experimental Monte Carlo diagnostics. Direct samples use conditional binomial inversion. Positive replicates use a conditional lognormal model from three replicates onward. Splitting products include a leading skew correction where the approximation is monotone. Two replicates or zero survival in some replicates use Student t diagnostics. Empirical coverage varies across settings. Unavailable probabilities remain unresolved. A finite log probability may have an unrepresentable exponential.</p><ul><li><a href=\"results.tsv\">All tested terms</a></li><li><a href=\"significant_pathways.json\">Significant terms</a></li><li><a href=\"leading_edge.tsv\">Leading edges</a></li><li><a href=\"summary.json\">Summary</a></li></ul><table><thead><tr><th>Collection</th><th>Term</th><th>ES</th><th>NES</th><th>Adjusted log p</th><th>Inference route</th><th>Computation outcome</th><th>Uncertainty reliability</th><th>Log p standard error</th><th>Interval method</th><th>Lower log p</th><th>Upper log p</th><th>Adjusted probability underflow</th></tr></thead><tbody>",
        escape(&db.species().name),
        db.species().taxonomy_id,
        rows.len(),
    )?;
    let display = |value: Option<f64>| {
        value.map_or_else(|| "Unavailable".to_owned(), |number| number.to_string())
    };
    for row in rows {
        writeln!(
            output,
            "<tr><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{:?}</td><td>{:?}</td><td>{:?}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>",
            escape(&row.collection),
            escape(&row.id),
            row.es,
            display(row.nes),
            display(row.log_adjusted_p),
            row.inference_route,
            row.computation_outcome,
            row.uncertainty_reliability,
            display(row.log_monte_carlo_se),
            row.diagnostic_interval_method().unwrap_or("Unavailable"),
            display(row.diagnostic_log_lower),
            display(row.diagnostic_log_upper),
            row.adjusted_probability_underflow(),
        )?;
    }
    output.write_all(b"</tbody></table></body></html>\n")?;
    output.flush()?;
    Ok(())
}

pub fn report_html(
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[OraResult<'_>],
    adjusted_cutoff: f64,
    jaccard_cutoff: f64,
) -> Result<String> {
    let mut report = Vec::new();
    write_ora_report(&mut report, db, rows, adjusted_cutoff, jaccard_cutoff)?;
    Ok(String::from_utf8(report).expect("HTML writer emits UTF-8"))
}

/// Stream the ORA evidence table and its representative themes.
pub fn write_ora_report(
    mut output: impl std::io::Write,
    db: &Database<impl AsRef<[GeneId]>>,
    rows: &[OraResult<'_>],
    adjusted_cutoff: f64,
    jaccard_cutoff: f64,
) -> Result<()> {
    let selected = selected(db, rows, adjusted_cutoff)?;
    require_supporting_genes(&selected)?;
    let themes = simplify_selected(db, &selected, jaccard_cutoff, Similarity::Jaccard)?;
    output.write_all(
        b"<!doctype html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><title>Enrichment report</title><style>body{font-family:system-ui,sans-serif;max-width:76rem;margin:2rem auto;padding:0 1rem;color:#172b38}table{border-collapse:collapse;width:100%}th,td{padding:.5rem;border-bottom:1px solid #ccd5db;text-align:left}th{background:#edf3f5}td{overflow-wrap:anywhere}</style></head><body><h1>Enrichment report</h1>",
    )?;
    write!(
        output,
        "<p>Species: {} (taxon {}). Adjusted p-value cutoff: {}. Gene-set Jaccard cutoff: {}.</p><p>Similarity uses complete database gene-set memberships. Supporting genes are foreground overlaps.</p>",
        escape(&db.species().name),
        db.species().taxonomy_id,
        adjusted_cutoff,
        jaccard_cutoff
    )?;
    write!(
        output,
        "<p>{} significant terms; {} greedy representative themes.</p>",
        selected.len(),
        themes.len()
    )?;
    output.write_all(b"<div style=\"overflow-x:auto\">")?;
    output.write_all(dotplot_selected(&selected)?.as_bytes())?;
    output.write_all(b"</div>")?;
    output.write_all(b"<table><thead><tr><th>Collection</th><th>Term</th><th>Name</th><th>Overlap</th><th>Adjusted p-value</th><th>Supporting genes</th></tr></thead><tbody>")?;
    for (row, _) in selected {
        write!(
            output,
            "<tr><td>{}</td><td>{}</td><td>{}</td><td>{}/{}</td><td>{}</td><td>",
            escape(row.collection),
            escape(row.id),
            escape(row.name),
            row.overlap,
            row.foreground,
            row.adjusted_p,
        )?;
        for (index, &id) in row.genes.iter().enumerate() {
            if index != 0 {
                output.write_all(b", ")?;
            }
            output.write_all(escape(db.gene(id).expect("validated gene")).as_bytes())?;
        }
        output.write_all(b"</td></tr>")?;
    }
    output.write_all(b"</tbody></table><h2>Representative themes</h2><ul>")?;
    for theme in themes {
        write!(
            output,
            "<li>{} / {}",
            escape(&theme.representative.collection),
            escape(&theme.representative.id)
        )?;
        if !theme.members.is_empty() {
            output.write_all(b"<ul>")?;
            for member in theme.members {
                write!(
                    output,
                    "<li>{} / {} (Jaccard {})</li>",
                    escape(&member.term.collection),
                    escape(&member.term.id),
                    member.similarity
                )?;
            }
            output.write_all(b"</ul>")?;
        }
        output.write_all(b"</li>")?;
    }
    output.write_all(b"</ul></body></html>\n")?;
    output.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{DatabaseBuilder, GeneUniverse, OraOptions, Species, ora};

    #[test]
    fn jaccard_handles_duplicates_and_empty_sets() {
        assert_eq!(jaccard(&[2, 1, 1], &[2, 3]), 1.0 / 3.0);
        assert_eq!(jaccard(&[], &[]), 1.0);
        assert_eq!(jaccard(&[1], &[]), 0.0);
    }

    #[test]
    fn summaries_are_deterministic_and_escape_untrusted_metadata() {
        let mut builder = DatabaseBuilder::new(Species {
            taxonomy_id: 9606,
            name: "Human".into(),
            canonical_namespace: "symbol".into(),
        });
        builder.add_set("C", "A", "<first>", "", ["a", "b"]);
        builder.add_set("C", "B", "second", "", ["b", "c"]);
        builder.add_set("C", "D", "separate", "", ["d"]);
        let db = builder.build().unwrap();
        let universe = GeneUniverse::new(&db, (0..4).collect()).unwrap();
        let results = ora(&universe, &[0, 1], &OraOptions::default()).unwrap();
        let graph = network(&db, &results, 1.0, 0.3).unwrap();
        assert_eq!(graph.nodes.len(), 3);
        assert_eq!(graph.edges.len(), 1);
        assert!((graph.edges[0].jaccard - 1.0 / 3.0).abs() < 1e-12);
        assert!(graph.to_graphml().contains("&lt;first&gt;"));
        let themes = simplify(&db, &results, 1.0, 0.3).unwrap();
        assert_eq!(themes.len(), 2);
        assert_eq!(
            themes
                .iter()
                .map(|theme| theme.members.len())
                .sum::<usize>(),
            1
        );
        assert!(
            report_html(&db, &results, 1.0, 0.3)
                .unwrap()
                .contains("&lt;first&gt;")
        );
        assert!(
            interpret(&db, &results, 1.0)
                .unwrap()
                .contains("supporting genes")
        );
        assert!(network(&db, &results, f64::NAN, 0.3).is_err());
    }

    #[test]
    fn posting_candidates_and_zero_cutoff_match_pairwise_reference() {
        let mut builder = DatabaseBuilder::new(Species {
            taxonomy_id: 9606,
            name: "Sparse report".into(),
            canonical_namespace: "fixture".into(),
        });
        for i in 0..96 {
            builder.add_set(
                "pairs",
                &format!("t{i:03}"),
                "",
                "",
                [format!("shared{:03}", i / 2), format!("unique{i:03}")],
            );
        }
        let db = builder.build().unwrap();
        let universe = GeneUniverse::new(&db, (0..db.gene_count() as GeneId).collect()).unwrap();
        let results = ora(&universe, &[0, 3, 5], &OraOptions::default()).unwrap();
        for cutoff in [0.0, 0.3, 1.0] {
            let actual = network(&db, &results, 1.0, cutoff).unwrap();
            let mut expected = Vec::new();
            for (source, left) in actual.nodes.iter().enumerate() {
                for (target, right) in actual.nodes.iter().enumerate().skip(source + 1) {
                    let term = |node: &Term| node.id[1..].parse::<usize>().unwrap();
                    let similarity = if term(left) / 2 == term(right) / 2 {
                        1.0 / 3.0
                    } else {
                        0.0
                    };
                    if similarity >= cutoff {
                        expected.push(Edge {
                            source,
                            target,
                            jaccard: similarity,
                        });
                    }
                }
            }
            assert_eq!(actual.edges, expected);
            let mut streamed = Vec::new();
            write_network_graphml(&mut streamed, &db, &results, 1.0, cutoff).unwrap();
            assert_eq!(streamed, actual.to_graphml().as_bytes());
        }
        let themes = simplify(&db, &results, 1.0, 0.3).unwrap();
        assert_eq!(themes.len(), 48);
        assert!(themes.iter().all(|theme| theme.members.len() == 1));
    }
}
