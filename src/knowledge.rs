//! Offline readers for local gene-set and ontology resources.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::io::BufRead;

use serde::{Deserialize, Serialize};

use crate::{Error, Result};

/// A source record whose member identifiers still require canonical resolution.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawGeneSet {
    pub id: String,
    pub name: String,
    pub description: String,
    pub collection: String,
    pub members: Vec<String>,
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn row_error(format: &str, row: usize, reason: impl std::fmt::Display) -> Error {
    invalid(format!("{format} line {}: {reason}", row + 1))
}

fn valid_id(value: &str) -> bool {
    !value.is_empty() && !value.chars().any(|c| c.is_whitespace() || c.is_control())
}

fn sorted_sets(sets: BTreeMap<String, RawGeneSet>) -> Vec<RawGeneSet> {
    sets.into_values()
        .map(|mut set| {
            set.members.sort_unstable();
            set.members.dedup();
            set
        })
        .collect()
}

fn new_set(id: &str, name: &str, description: &str, collection: &str) -> RawGeneSet {
    RawGeneSet {
        id: id.to_owned(),
        name: name.to_owned(),
        description: description.to_owned(),
        collection: collection.to_owned(),
        members: Vec::new(),
    }
}

/// Read one term per line, with an ID, a description, and at least one member.
pub fn read_gmt(reader: impl BufRead, collection: &str) -> Result<Vec<RawGeneSet>> {
    let mut sets = BTreeMap::new();
    for (row, line) in reader.lines().enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let mut columns = line.split('\t');
        let id = columns.next().unwrap_or_default();
        let description = columns.next().unwrap_or_default();
        let mut set = new_set(id, id, description, collection);
        for member in columns {
            if !valid_id(member) {
                return Err(row_error("GMT", row, "invalid gene identifier"));
            }
            set.members.push(member.to_owned());
        }
        if !valid_id(id) || set.members.is_empty() {
            return Err(row_error(
                "GMT",
                row,
                "expected a term and at least one member",
            ));
        }
        if sets.insert(id.to_owned(), set).is_some() {
            return Err(row_error("GMT", row, format!("duplicate term {id}")));
        }
    }
    if sets.is_empty() {
        return Err(invalid("no gene sets found in GMT input"));
    }
    Ok(sorted_sets(sets))
}

/// Read a column-oriented GMX file with term and description rows.
pub fn read_gmx(reader: impl BufRead, collection: &str) -> Result<Vec<RawGeneSet>> {
    let mut lines = reader.lines();
    let ids = lines
        .next()
        .transpose()?
        .ok_or_else(|| invalid("empty GMX file"))?;
    let descriptions = lines
        .next()
        .transpose()?
        .ok_or_else(|| invalid("missing GMX descriptions"))?;
    let ids: Vec<_> = ids.split('\t').collect();
    let descriptions: Vec<_> = descriptions.split('\t').collect();
    if ids.len() != descriptions.len() {
        return Err(invalid("GMX term and description counts differ"));
    }
    let mut seen = BTreeSet::new();
    let mut sets = Vec::with_capacity(ids.len());
    for (id, description) in ids.into_iter().zip(descriptions) {
        if !valid_id(id) || !seen.insert(id) {
            return Err(invalid(format!("invalid or duplicate GMX term {id:?}")));
        }
        sets.push(new_set(id, id, description, collection));
    }
    for (row, line) in lines.enumerate() {
        for (column, member) in line?.split('\t').enumerate() {
            let set = sets
                .get_mut(column)
                .ok_or_else(|| row_error("GMX", row + 2, "too many columns"))?;
            if member.is_empty() {
                continue;
            }
            if !valid_id(member) {
                return Err(row_error("GMX", row + 2, "invalid gene identifier"));
            }
            set.members.push(member.to_owned());
        }
    }
    for set in &mut sets {
        if set.members.is_empty() {
            return Err(invalid(format!("empty GMX term {}", set.id)));
        }
        set.members.sort_unstable();
        set.members.dedup();
    }
    sets.sort_unstable_by(|a, b| a.id.cmp(&b.id));
    Ok(sets)
}

fn read_pairs(
    reader: impl BufRead,
    format: &str,
    mut handle: impl FnMut(&str, &str, usize) -> Result<()>,
) -> Result<()> {
    for (row, line) in reader.lines().enumerate() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let (key, value) = line
            .split_once('\t')
            .filter(|(key, value)| valid_id(key) && !value.is_empty() && !value.contains('\t'))
            .ok_or_else(|| row_error(format, row, "expected two nonempty tab-separated fields"))?;
        handle(key, value, row)?;
    }
    Ok(())
}

fn read_names(
    names: Option<&mut dyn BufRead>,
    format: &str,
    normalize: impl Fn(&str) -> Option<&str>,
) -> Result<BTreeMap<String, String>> {
    let mut map = BTreeMap::<String, String>::new();
    if let Some(reader) = names {
        read_pairs(reader, format, |key, value, row| {
            let key = normalize(key).ok_or_else(|| row_error(format, row, "invalid term"))?;
            if let Some(old) = map.get(key) {
                if old != value {
                    return Err(row_error(
                        format,
                        row,
                        format!("conflicting names for {key}"),
                    ));
                }
            } else {
                map.insert(key.to_owned(), value.to_owned());
            }
            Ok(())
        })?;
    }
    Ok(map)
}

/// Read headerless, tab-delimited TERM2GENE and optional TERM2NAME files.
pub fn read_term2gene(
    members: impl BufRead,
    names: Option<&mut dyn BufRead>,
    collection: &str,
) -> Result<Vec<RawGeneSet>> {
    let names = read_names(names, "TERM2NAME", |id| Some(id))?;
    let mut sets = BTreeMap::new();
    read_pairs(members, "TERM2GENE", |term, gene, row| {
        if !valid_id(gene) {
            return Err(row_error("TERM2GENE", row, "invalid gene identifier"));
        }
        sets.entry(term.to_owned())
            .or_insert_with(|| {
                new_set(
                    term,
                    names.get(term).map_or(term, String::as_str),
                    "",
                    collection,
                )
            })
            .members
            .push(gene.to_owned());
        Ok(())
    })?;
    if sets.is_empty() {
        return Err(invalid("no gene sets found in TERM2GENE input"));
    }
    Ok(sorted_sets(sets))
}

fn kegg_pathway<'a>(term: &'a str, organism: &str) -> Option<&'a str> {
    let term = term.strip_prefix("path:").unwrap_or(term);
    let digits = term.strip_prefix(organism)?;
    (digits.len() == 5 && digits.bytes().all(|b| b.is_ascii_digit())).then_some(term)
}

/// Read legally obtained local KEGG gene-to-pathway links and optional pathway names.
pub fn read_kegg(
    links: impl BufRead,
    names: Option<&mut dyn BufRead>,
    organism: &str,
) -> Result<Vec<RawGeneSet>> {
    if !(2..=10).contains(&organism.len())
        || !organism.as_bytes()[0].is_ascii_lowercase()
        || !organism
            .bytes()
            .all(|b| b.is_ascii_lowercase() || b.is_ascii_digit())
        || matches!(organism, "ko" | "map" | "ec" | "rn")
    {
        return Err(invalid("expected an organism-specific KEGG code"));
    }
    let names = read_names(names, "KEGG names", |key| kegg_pathway(key, organism))?;
    let mut sets = BTreeMap::new();
    read_pairs(links, "KEGG links", |gene, term, row| {
        if gene
            .split_once(':')
            .is_none_or(|(prefix, id)| prefix != organism || !valid_id(id))
        {
            return Err(row_error(
                "KEGG links",
                row,
                "gene does not belong to the selected organism",
            ));
        }
        let term = kegg_pathway(term, organism)
            .ok_or_else(|| row_error("KEGG links", row, "invalid organism-specific pathway"))?;
        sets.entry(term.to_owned())
            .or_insert_with(|| {
                new_set(
                    term,
                    names.get(term).map_or(term, String::as_str),
                    "",
                    "kegg",
                )
            })
            .members
            .push(gene.to_owned());
        Ok(())
    })?;
    if sets.is_empty() {
        return Err(invalid(format!("no KEGG pathways found for {organism}")));
    }
    Ok(sorted_sets(sets))
}

fn reactome_species(id: &str) -> Option<&str> {
    let (code, accession) = id.strip_prefix("R-")?.split_once('-')?;
    (code.len() == 3
        && code.bytes().all(|b| b.is_ascii_uppercase())
        && !accession.is_empty()
        && accession.bytes().all(|b| b.is_ascii_digit()))
    .then_some(code)
}

/// Read a Reactome six-column pathway mapping (for example, NCBI2Reactome).
///
/// The caller declares the source identifier namespace and the selected Reactome
/// species name. The original external gene or protein identifier is retained.
pub fn read_reactome(reader: impl BufRead, species: &str) -> Result<Vec<RawGeneSet>> {
    Ok(read_reactome_filtered(reader, species, &BTreeSet::new(), false)?.sets)
}

#[derive(Debug, Clone)]
pub struct ReactomeMembership {
    pub pathway_id: String,
    pub external_id: String,
    pub evidence: String,
}

#[derive(Debug)]
pub struct ReactomeImport {
    pub sets: Vec<RawGeneSet>,
    pub memberships: Vec<ReactomeMembership>,
    pub selected_rows: usize,
    pub filtered_evidence: usize,
}

/// Read Reactome memberships with an optional exact evidence-code filter and original-row ledger.
pub fn read_reactome_filtered(
    reader: impl BufRead,
    species: &str,
    evidence_codes: &BTreeSet<String>,
    retain_memberships: bool,
) -> Result<ReactomeImport> {
    if species.trim().is_empty() {
        return Err(invalid("expected a Reactome species name"));
    }
    let mut sets = BTreeMap::new();
    let mut memberships = Vec::new();
    let mut species_code = None;
    let mut selected_rows = 0;
    let mut filtered_evidence = 0;
    for (row, line) in reader.lines().enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        let [gene, term, url, name, evidence, source_species] = fields.as_slice() else {
            return Err(row_error("Reactome mapping", row, "expected six columns"));
        };
        if *source_species != species {
            continue;
        }
        let code = reactome_species(term).ok_or_else(|| {
            row_error("Reactome mapping", row, "invalid pathway stable identifier")
        })?;
        if !valid_id(gene) || !valid_id(evidence) || name.is_empty() || url.is_empty() {
            return Err(row_error(
                "Reactome mapping",
                row,
                "invalid pathway mapping",
            ));
        }
        if species_code.get_or_insert_with(|| code.to_owned()) != code {
            return Err(row_error(
                "Reactome mapping",
                row,
                "conflicting stable identifier species codes",
            ));
        }
        selected_rows += 1;
        if !evidence_codes.is_empty() && !evidence_codes.contains(*evidence) {
            filtered_evidence += 1;
            continue;
        }
        let set = sets
            .entry((*term).to_owned())
            .or_insert_with(|| new_set(term, name, url, "reactome"));
        if set.name != *name || set.description != *url {
            return Err(row_error(
                "Reactome mapping",
                row,
                format!("conflicting metadata for {term}"),
            ));
        }
        set.members.push((*gene).to_owned());
        if retain_memberships {
            memberships.push(ReactomeMembership {
                pathway_id: (*term).to_owned(),
                external_id: (*gene).to_owned(),
                evidence: (*evidence).to_owned(),
            });
        }
    }
    if selected_rows == 0 {
        return Err(invalid(format!("no Reactome pathways found for {species}")));
    }
    Ok(ReactomeImport {
        sets: sorted_sets(sets),
        memberships,
        selected_rows,
        filtered_evidence,
    })
}

/// Parent-child relations from a local ReactomePathwaysRelation.txt export.
#[derive(Debug)]
pub struct ReactomeHierarchy {
    children: BTreeMap<String, BTreeSet<String>>,
    parents: BTreeMap<String, BTreeSet<String>>,
}

impl ReactomeHierarchy {
    pub fn children(&self, pathway: &str) -> Option<&BTreeSet<String>> {
        self.children.get(pathway)
    }

    pub fn parents(&self, pathway: &str) -> Option<&BTreeSet<String>> {
        self.parents.get(pathway)
    }
}

pub fn read_reactome_hierarchy(
    reader: impl BufRead,
    species_code: &str,
) -> Result<ReactomeHierarchy> {
    let mut parents = BTreeMap::<String, BTreeSet<String>>::new();
    let mut children = BTreeMap::<String, BTreeSet<String>>::new();
    read_pairs(reader, "Reactome hierarchy", |parent, child, row| {
        let parent_species = reactome_species(parent)
            .ok_or_else(|| row_error("Reactome hierarchy", row, "invalid parent identifier"))?;
        let child_species = reactome_species(child)
            .ok_or_else(|| row_error("Reactome hierarchy", row, "invalid child identifier"))?;
        if parent_species != species_code && child_species != species_code {
            return Ok(());
        }
        if parent_species != child_species {
            return Err(row_error(
                "Reactome hierarchy",
                row,
                "cross-species pathway edge",
            ));
        }
        parents
            .entry(child.to_owned())
            .or_default()
            .insert(parent.to_owned());
        parents.entry(parent.to_owned()).or_default();
        children
            .entry(parent.to_owned())
            .or_default()
            .insert(child.to_owned());
        children.entry(child.to_owned()).or_default();
        Ok(())
    })?;
    if parents.is_empty() {
        return Err(invalid(format!(
            "no Reactome pathway relations found for {species_code}"
        )));
    }
    let mut remaining: BTreeMap<_, _> = parents
        .iter()
        .map(|(id, p)| (id.as_str(), p.len()))
        .collect();
    let mut roots: Vec<_> = remaining
        .iter()
        .filter_map(|(&id, &n)| (n == 0).then_some(id))
        .collect();
    let mut visited = 0;
    while let Some(parent) = roots.pop() {
        visited += 1;
        for child in &children[parent] {
            let count = remaining
                .get_mut(child.as_str())
                .expect("compiled pathway node");
            *count -= 1;
            if *count == 0 {
                roots.push(child);
            }
        }
    }
    if visited != parents.len() {
        return Err(invalid("cycle in Reactome pathway hierarchy"));
    }
    Ok(ReactomeHierarchy { children, parents })
}

/// Aspect of a GO term.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum GoNamespace {
    BiologicalProcess,
    MolecularFunction,
    CellularComponent,
}

impl GoNamespace {
    pub fn collection(self) -> &'static str {
        match self {
            Self::BiologicalProcess => "go-bp",
            Self::MolecularFunction => "go-mf",
            Self::CellularComponent => "go-cc",
        }
    }

    fn from_obo(value: &str) -> Option<Self> {
        match value {
            "biological_process" => Some(Self::BiologicalProcess),
            "molecular_function" => Some(Self::MolecularFunction),
            "cellular_component" => Some(Self::CellularComponent),
            _ => None,
        }
    }

    fn from_aspect(value: &str) -> Option<Self> {
        match value {
            "P" => Some(Self::BiologicalProcess),
            "F" => Some(Self::MolecularFunction),
            "C" => Some(Self::CellularComponent),
            _ => None,
        }
    }
}

#[derive(Debug, Default, Clone, Serialize, Deserialize)]
pub struct OntologyTerm {
    pub id: String,
    pub name: String,
    pub namespace: Option<GoNamespace>,
    /// The OBO quoted definition including its source list.
    pub definition: String,
    pub synonyms: Vec<String>,
    pub alternative_ids: Vec<String>,
    pub obsolete: bool,
    pub replacements: Vec<String>,
    pub consider: Vec<String>,
    /// Child-to-parent relationships as (relation, target).
    pub relationships: Vec<(String, String)>,
    pub metadata: Vec<(String, String)>,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum Propagation {
    None,
    IsA,
    /// Group annotations through same-aspect is_a and part_of relations.
    #[default]
    IsAAndPartOf,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Edge {
    IsA,
    PartOf,
}

impl Propagation {
    fn allows(self, edge: Edge) -> bool {
        matches!(
            (self, edge),
            (Self::IsAAndPartOf, _) | (Self::IsA, Edge::IsA)
        )
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(try_from = "OntologyData")]
pub struct Ontology {
    terms: Vec<OntologyTerm>,
    #[serde(skip_serializing)]
    index: BTreeMap<String, usize>,
    #[serde(skip_serializing)]
    parents: Vec<Vec<(usize, Edge)>>,
    #[serde(skip_serializing)]
    children: Vec<Vec<(usize, Edge)>>,
    #[serde(skip_serializing)]
    leaf_to_root: Vec<usize>,
    pub header: Vec<(String, String)>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct OntologyData {
    terms: Vec<OntologyTerm>,
    header: Vec<(String, String)>,
}

impl TryFrom<OntologyData> for Ontology {
    type Error = Error;

    fn try_from(data: OntologyData) -> Result<Self> {
        Self::compile(data.terms, data.header)
    }
}

fn go_id(id: &str) -> bool {
    id.strip_prefix("GO:")
        .is_some_and(|digits| digits.len() == 7 && digits.bytes().all(|b| b.is_ascii_digit()))
}

fn strip_obo_comment(value: &str) -> &str {
    let mut escaped = false;
    let mut quoted = false;
    for (offset, ch) in value.char_indices() {
        if escaped {
            escaped = false;
            continue;
        }
        match ch {
            '\\' => escaped = true,
            '"' => quoted = !quoted,
            '!' if !quoted => return value[..offset].trim_end(),
            _ => {}
        }
    }
    value
}

fn reference(value: &str) -> &str {
    value
        .split(|c: char| c.is_ascii_whitespace() || c == '{')
        .next()
        .unwrap_or_default()
}

fn parse_term_field(term: &mut OntologyTerm, tag: &str, value: &str, row: usize) -> Result<()> {
    match tag {
        "consider" => {
            // Advisory cross-references are retained verbatim and never used for remapping.
            let id = reference(value);
            if !valid_id(id) {
                return Err(row_error("OBO", row, "invalid consider reference"));
            }
            term.consider.push(id.to_owned());
        }
        "id" | "alt_id" | "replaced_by" | "is_a" => {
            let id = reference(value);
            if !go_id(id) {
                return Err(row_error("OBO", row, format!("invalid {tag} identifier")));
            }
            let id = id.to_owned();
            match tag {
                "id" if term.id.is_empty() => term.id = id,
                "id" => return Err(row_error("OBO", row, "repeated term identifier")),
                "alt_id" => term.alternative_ids.push(id),
                "replaced_by" => term.replacements.push(id),
                _ => term.relationships.push(("is_a".into(), id)),
            }
        }
        "name" if term.name.is_empty() => term.name = value.to_owned(),
        "namespace" if term.namespace.is_none() => {
            term.namespace =
                Some(GoNamespace::from_obo(value).ok_or_else(|| {
                    row_error("OBO", row, format!("unknown GO namespace {value}"))
                })?);
        }
        "def" if term.definition.is_empty() => term.definition = value.to_owned(),
        "synonym" => term.synonyms.push(value.to_owned()),
        "is_obsolete" if matches!(value, "true" | "false") => term.obsolete = value == "true",
        "relationship" => {
            let mut values = value.split_ascii_whitespace();
            let relation = values.next().unwrap_or_default();
            let target = reference(values.next().unwrap_or_default());
            if !valid_id(relation) || !valid_id(target) {
                return Err(row_error("OBO", row, "invalid typed relationship"));
            }
            term.relationships
                .push((relation.to_owned(), target.to_owned()));
        }
        "name" | "namespace" | "def" | "is_obsolete" => {
            return Err(row_error(
                "OBO",
                row,
                format!("invalid or repeated {tag} field"),
            ));
        }
        _ => term.metadata.push((tag.to_owned(), value.to_owned())),
    }
    Ok(())
}

impl Ontology {
    /// Read GO OBO 1.2. Non-term stanzas are outside the compiled GO graph.
    pub fn from_obo(reader: impl BufRead) -> Result<Self> {
        let mut header = Vec::new();
        let mut terms = Vec::new();
        let mut current = None;
        let mut in_header = true;
        for (row, line) in reader.lines().enumerate() {
            let line = line?;
            let line = strip_obo_comment(line.trim());
            if line.is_empty() {
                continue;
            }
            if line.starts_with('[') && line.ends_with(']') {
                if let Some(term) = current.take() {
                    terms.push(term);
                }
                current = (line == "[Term]").then(OntologyTerm::default);
                in_header = false;
                continue;
            }
            if in_header || current.is_some() {
                let (tag, value) = line
                    .split_once(':')
                    .ok_or_else(|| row_error("OBO", row, "expected tag: value"))?;
                let (tag, value) = (tag.trim(), value.trim());
                if let Some(term) = &mut current {
                    parse_term_field(term, tag, value, row)?;
                } else {
                    header.push((tag.to_owned(), value.to_owned()));
                }
            }
        }
        if let Some(term) = current {
            terms.push(term);
        }
        Self::compile(terms, header)
    }

    fn compile(mut terms: Vec<OntologyTerm>, header: Vec<(String, String)>) -> Result<Self> {
        if terms.is_empty() {
            return Err(invalid("no GO terms found in OBO input"));
        }
        terms.sort_unstable_by(|a, b| a.id.cmp(&b.id));
        let mut index = BTreeMap::new();
        for (position, term) in terms.iter().enumerate() {
            if !go_id(&term.id)
                || term.name.is_empty()
                || (!term.obsolete && term.namespace.is_none())
            {
                return Err(invalid(format!("incomplete GO term {:?}", term.id)));
            }
            if term.replacements.iter().any(|id| !go_id(id))
                || term.consider.iter().any(|id| !valid_id(id))
                || term.relationships.iter().any(|(relation, target)| {
                    !valid_id(relation)
                        || !valid_id(target)
                        || (relation == "is_a" && !go_id(target))
                })
            {
                return Err(invalid(format!(
                    "malformed reference in GO term {}",
                    term.id
                )));
            }
            for id in std::iter::once(&term.id).chain(&term.alternative_ids) {
                if !go_id(id) {
                    return Err(invalid(format!("malformed GO identifier {id}")));
                }
                if index.insert(id.clone(), position).is_some() {
                    return Err(invalid(format!("duplicate GO identifier {id}")));
                }
            }
        }
        let mut parents = vec![Vec::new(); terms.len()];
        let mut children = vec![Vec::new(); terms.len()];
        for (child, term) in terms.iter().enumerate().filter(|(_, term)| !term.obsolete) {
            for (relation, target) in &term.relationships {
                let edge = match relation.as_str() {
                    "is_a" => Edge::IsA,
                    "part_of" | "BFO:0000050" if go_id(target) => Edge::PartOf,
                    _ => continue,
                };
                let parent = index.get(target).copied().ok_or_else(|| {
                    invalid(format!(
                        "GO term {} has unknown {relation} target {target}",
                        term.id
                    ))
                })?;
                if terms[parent].obsolete {
                    return Err(invalid(format!(
                        "GO term {} has obsolete {relation} target {target}",
                        term.id
                    )));
                }
                if terms[parent].namespace == term.namespace {
                    parents[child].push((parent, edge));
                }
            }
            parents[child].sort_unstable();
            parents[child].dedup();
            for &(parent, edge) in &parents[child] {
                children[parent].push((child, edge));
            }
        }

        let mut remaining: Vec<_> = children.iter().map(Vec::len).collect();
        let mut queue: VecDeque<_> = (0..terms.len()).filter(|&i| remaining[i] == 0).collect();
        let mut leaf_to_root = Vec::with_capacity(terms.len());
        while let Some(child) = queue.pop_front() {
            leaf_to_root.push(child);
            for &(parent, _) in &parents[child] {
                remaining[parent] -= 1;
                if remaining[parent] == 0 {
                    queue.push_back(parent);
                }
            }
        }
        if leaf_to_root.len() != terms.len() {
            return Err(invalid("cycle in GO is_a/part_of graph"));
        }
        Ok(Self {
            terms,
            index,
            parents,
            children,
            leaf_to_root,
            header,
        })
    }

    pub fn terms(&self) -> &[OntologyTerm] {
        &self.terms
    }

    pub fn term(&self, id: &str) -> Option<&OntologyTerm> {
        self.index.get(id).map(|&index| &self.terms[index])
    }

    pub fn ancestors(&self, id: &str, propagation: Propagation) -> Result<Vec<&str>> {
        self.related(id, propagation, &self.parents)
    }

    pub fn descendants(&self, id: &str, propagation: Propagation) -> Result<Vec<&str>> {
        self.related(id, propagation, &self.children)
    }

    /// Calculate graph-based Wang similarity using weights 0.8 for is_a and
    /// 0.6 for part_of. Cross-aspect pairs have undefined similarity.
    pub fn wang_similarity(&self, left: &str, right: &str) -> Result<Option<f64>> {
        let resolve = |id: &str| {
            self.index
                .get(id)
                .copied()
                .filter(|&i| !self.terms[i].obsolete)
                .ok_or_else(|| invalid(format!("unknown or obsolete GO term {id}")))
        };
        let left = resolve(left)?;
        let right = resolve(right)?;
        if self.terms[left].namespace != self.terms[right].namespace {
            return Ok(None);
        }
        let contribution = |term| {
            let mut weights: BTreeMap<_, f64> = BTreeMap::from([(term, 1.0)]);
            for child in self.leaf_to_root.iter().copied() {
                let Some(&weight) = weights.get(&child) else {
                    continue;
                };
                for &(parent, relation) in &self.parents[child] {
                    let factor = match relation {
                        Edge::IsA => 0.8,
                        Edge::PartOf => 0.6,
                    };
                    let next = weights.entry(parent).or_default();
                    *next = next.max(weight * factor);
                }
            }
            weights
        };
        let a = contribution(left);
        let b = contribution(right);
        let common: f64 = a
            .iter()
            .filter_map(|(node, x)| b.get(node).map(|y| x + y))
            .sum();
        let combined: f64 = a.values().chain(b.values()).sum();
        Ok(Some(common / combined))
    }

    fn related(
        &self,
        id: &str,
        propagation: Propagation,
        adjacency: &[Vec<(usize, Edge)>],
    ) -> Result<Vec<&str>> {
        let start = self
            .index
            .get(id)
            .copied()
            .ok_or_else(|| invalid(format!("unknown GO identifier {id}")))?;
        let mut seen = BTreeSet::from([start]);
        let mut pending = vec![start];
        while let Some(index) = pending.pop() {
            for &(target, edge) in &adjacency[index] {
                if propagation.allows(edge) && seen.insert(target) {
                    pending.push(target);
                }
            }
        }
        seen.remove(&start);
        Ok(seen
            .into_iter()
            .map(|i| self.terms[i].id.as_str())
            .collect())
    }

    fn annotation_target(&self, id: &str, replace_obsolete: bool) -> Option<usize> {
        let mut position = *self.index.get(id)?;
        let mut seen = BTreeSet::new();
        while self.terms[position].obsolete {
            let [replacement] = self.terms[position].replacements.as_slice() else {
                return None;
            };
            if !replace_obsolete || !seen.insert(position) {
                return None;
            }
            position = *self.index.get(replacement)?;
        }
        Some(position)
    }
}

/// The identifier written into a GO gene set from its GAF row.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum GafIdentifier {
    /// Base DB Object ID, with conflicting DB namespaces rejected.
    #[default]
    Accession,
    /// The DB and DB Object ID joined by a colon.
    QualifiedAccession,
    /// The file author's DB Object Symbol, as supplied.
    Symbol,
}

#[derive(Debug, Clone)]
pub struct GafOptions {
    pub taxonomy_id: u32,
    pub propagation: Propagation,
    pub identifier: GafIdentifier,
    pub include_evidence: BTreeSet<String>,
    pub exclude_evidence: BTreeSet<String>,
    pub replace_obsolete: bool,
    /// Keep every parsed row for the selected primary taxon, including excluded evidence.
    pub retain_annotations: bool,
}

impl GafOptions {
    pub fn new(taxonomy_id: u32) -> Self {
        Self {
            taxonomy_id,
            propagation: Propagation::default(),
            identifier: GafIdentifier::default(),
            include_evidence: BTreeSet::new(),
            exclude_evidence: BTreeSet::new(),
            replace_obsolete: false,
            retain_annotations: false,
        }
    }
}

#[derive(Debug, Default, Clone, PartialEq, Eq, Serialize)]
pub struct GafReport {
    pub rows: usize,
    pub other_taxa: usize,
    pub not_annotations: usize,
    pub no_biological_data: usize,
    pub filtered_evidence: usize,
    pub obsolete_excluded: usize,
    pub obsolete_replaced: usize,
    pub alternate_ids_resolved: usize,
    pub positive_rows: usize,
}

#[derive(Debug)]
pub struct Annotation {
    pub line: usize,
    /// Original GAF 2.2 fields in standard column order.
    pub fields: [String; 17],
}

#[derive(Debug)]
pub struct GafImport {
    pub sets: Vec<RawGeneSet>,
    pub report: GafReport,
    pub annotations: Vec<Annotation>,
    pub header: Vec<String>,
}

fn is_go_evidence(value: &str) -> bool {
    matches!(
        value,
        "EXP"
            | "IDA"
            | "IPI"
            | "IMP"
            | "IGI"
            | "IEP"
            | "HTP"
            | "HDA"
            | "HMP"
            | "HGI"
            | "HEP"
            | "IBA"
            | "IBD"
            | "IKR"
            | "IRD"
            | "ISS"
            | "ISO"
            | "ISA"
            | "ISM"
            | "IGC"
            | "RCA"
            | "TAS"
            | "NAS"
            | "IC"
            | "ND"
            | "IEA"
    )
}

fn gaf_taxon(field: &str) -> Option<u32> {
    let parse = |value: &str| {
        value
            .strip_prefix("taxon:")
            .or_else(|| value.strip_prefix("NCBITaxon:"))
            .and_then(|id| id.parse::<u32>().ok())
            .filter(|&taxon| taxon != 0)
    };
    if let Some((primary, interacting)) = field.split_once('|') {
        parse(interacting)?;
        parse(primary)
    } else {
        parse(field)
    }
}

fn gaf_negation(field: &str) -> Option<bool> {
    let (is_not, relation) = match field.strip_prefix("NOT|") {
        Some(relation) => (true, relation),
        None => (false, field),
    };
    (relation != "NOT" && valid_id(relation) && !relation.contains('|')).then_some(is_not)
}

/// Build gene sets from positive GAF 2.2 records by primary taxon, evidence, and GO aspect.
///
/// Negative records never contribute membership. A conflicting positive record remains
/// positive evidence and both rows remain available in the optional original-row ledger.
pub fn read_gaf(
    reader: impl BufRead,
    ontology: &Ontology,
    options: &GafOptions,
) -> Result<GafImport> {
    if options.taxonomy_id == 0 {
        return Err(invalid(
            "GAF import requires a nonzero primary NCBI taxonomy ID",
        ));
    }
    for evidence in options
        .include_evidence
        .iter()
        .chain(&options.exclude_evidence)
    {
        if !is_go_evidence(evidence) {
            return Err(invalid(format!("unknown GAF evidence filter {evidence}")));
        }
    }
    if !options
        .include_evidence
        .is_disjoint(&options.exclude_evidence)
    {
        return Err(invalid(
            "GAF evidence inclusion and exclusion filters overlap",
        ));
    }

    let mut report = GafReport::default();
    let mut header = Vec::new();
    let mut version_seen = false;
    let mut annotations = Vec::new();
    let mut gene_index = BTreeMap::<String, (usize, String)>::new();
    let mut memberships = vec![BTreeSet::new(); ontology.terms.len()];
    let mut fields: [&str; 17];
    for (row, line) in reader.lines().enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        if line.starts_with('!') {
            if let Some(version) = line.strip_prefix("!gaf-version:") {
                if version.trim() != "2.2" || version_seen || report.rows != 0 {
                    return Err(row_error(
                        "GAF",
                        row,
                        "expected one GAF 2.2 header before records",
                    ));
                }
                version_seen = true;
            }
            header.push(line);
            continue;
        }
        if !version_seen {
            return Err(row_error("GAF", row, "missing !gaf-version: 2.2 header"));
        }
        let mut columns = line.split('\t');
        fields = std::array::from_fn(|_| columns.next().unwrap_or("\0"));
        if fields.contains(&"\0") || columns.next().is_some() {
            return Err(row_error(
                "GAF",
                row,
                "expected exactly 17 tab-separated fields",
            ));
        }

        let taxon =
            gaf_taxon(fields[12]).ok_or_else(|| row_error("GAF", row, "invalid taxonomy field"))?;
        report.rows += 1;
        if taxon != options.taxonomy_id {
            report.other_taxa += 1;
            continue;
        }
        let [
            db,
            accession,
            symbol,
            qualifier,
            id,
            reference,
            evidence,
            _,
            aspect,
            _,
            _,
            kind,
            _,
            date,
            assigned,
            _,
            _,
        ] = fields;
        let negated = gaf_negation(qualifier)
            .ok_or_else(|| row_error("GAF", row, "invalid annotation relation"))?;
        let aspect = GoNamespace::from_aspect(aspect)
            .ok_or_else(|| row_error("GAF", row, "invalid annotation aspect"))?;
        if ![db, accession, symbol, reference, kind, assigned]
            .iter()
            .all(|value| valid_id(value))
            || !go_id(id)
            || !is_go_evidence(evidence)
            || date.len() != 8
            || !date.bytes().all(|b| b.is_ascii_digit())
        {
            return Err(row_error(
                "GAF",
                row,
                "invalid or missing required annotation field",
            ));
        }
        if options.retain_annotations {
            annotations.push(Annotation {
                line: row + 1,
                fields: fields.map(str::to_owned),
            });
        }
        if negated {
            report.not_annotations += 1;
            continue;
        }
        if evidence == "ND" {
            report.no_biological_data += 1;
            continue;
        }
        if (!options.include_evidence.is_empty() && !options.include_evidence.contains(evidence))
            || options.exclude_evidence.contains(evidence)
        {
            report.filtered_evidence += 1;
            continue;
        }
        let input = ontology
            .term(id)
            .ok_or_else(|| row_error("GAF", row, format!("unknown ontology term {id}")))?;
        let Some(target) = ontology.annotation_target(id, options.replace_obsolete) else {
            report.obsolete_excluded += 1;
            continue;
        };
        if ontology.terms[target].namespace != Some(aspect) {
            return Err(row_error(
                "GAF",
                row,
                format!("GAF aspect disagrees with ontology term {id}"),
            ));
        }
        report.obsolete_replaced += usize::from(input.obsolete);
        report.alternate_ids_resolved += usize::from(id != input.id);

        let gene = match options.identifier {
            GafIdentifier::Accession => accession.to_owned(),
            GafIdentifier::QualifiedAccession => format!("{db}:{accession}"),
            GafIdentifier::Symbol => symbol.to_owned(),
        };
        let next = gene_index.len();
        let (gene, source) = gene_index
            .entry(gene)
            .or_insert_with(|| (next, db.to_owned()));
        if options.identifier == GafIdentifier::Accession && source != db {
            return Err(row_error(
                "GAF",
                row,
                format!("ambiguous unqualified GAF accession {accession}"),
            ));
        }
        memberships[target].insert(*gene);
        report.positive_rows += 1;
    }
    if !version_seen {
        return Err(invalid("missing !gaf-version: 2.2 header"));
    }
    if report.rows == report.other_taxa {
        return Err(invalid(format!(
            "no GAF records found for primary taxon {}",
            options.taxonomy_id
        )));
    }

    for &child in &ontology.leaf_to_root {
        if memberships[child].is_empty() {
            continue;
        }
        for &(parent, edge) in &ontology.parents[child] {
            if options.propagation.allows(edge) {
                // The validated graph guarantees the child and parent are distinct.
                let [child_members, parent_members] = memberships
                    .get_disjoint_mut([child, parent])
                    .expect("validated ontology edge indices");
                parent_members.extend(child_members.iter().copied());
            }
        }
    }

    let mut genes = vec![String::new(); gene_index.len()];
    for (gene, (position, _)) in gene_index {
        genes[position] = gene;
    }
    let mut sets = Vec::new();
    for (term, members) in ontology.terms.iter().zip(memberships) {
        let Some(namespace) = term.namespace else {
            continue;
        };
        if members.is_empty() {
            continue;
        }
        let mut set = new_set(
            &term.id,
            &term.name,
            &term.definition,
            namespace.collection(),
        );
        set.members = members
            .into_iter()
            .map(|gene| genes[gene].clone())
            .collect();
        set.members.sort_unstable();
        sets.push(set);
    }
    Ok(GafImport {
        sets,
        report,
        annotations,
        header,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const OBO: &str = r#"format-version: 1.2
data-version: synthetic-test
[Term]
id: GO:9000101
name: Root
namespace: biological_process
[Term]
id: GO:9000102
name: Region
namespace: biological_process
is_a: GO:9000101 ! Root
[Term]
id: GO:9000103
alt_id: GO:9000109
name: Feature
namespace: biological_process
def: "A feature with ! and \"escaping\"." [TEST:X] ! Outside the definition
synonym: "Feature" EXACT []
relationship: part_of GO:9000102 ! Region
relationship: regulates GO:9000104 ! Other
relationship: has_part GO:9000106 ! Another
[Term]
id: GO:9000104
name: Other
namespace: biological_process
[Term]
id: GO:9000105
name: Obsolete feature
namespace: biological_process
is_obsolete: true
replaced_by: GO:9000103
[Term]
id: GO:9000106
name: Another
namespace: biological_process
[Term]
id: GO:9000107
name: Location
namespace: cellular_component
"#;

    fn gaf_row(
        accession: &str,
        qualifier: &str,
        term: &str,
        evidence: &str,
        taxon: &str,
    ) -> String {
        [
            "TEST", accession, accession, qualifier, term, "TEST:123", evidence, "", "P", "", "",
            "protein", taxon, "20261210", "TEST", "", "",
        ]
        .join("\t")
    }

    #[test]
    fn ontology_resolves_aliases_and_follows_only_safe_edges() {
        let ontology = Ontology::from_obo(OBO.as_bytes()).unwrap();
        let feature = ontology.term("GO:9000109").unwrap();
        assert_eq!(feature.id, "GO:9000103");
        assert_eq!(
            feature.definition,
            r#""A feature with ! and \"escaping\"." [TEST:X]"#
        );
        assert_eq!(
            ontology
                .ancestors("GO:9000109", Propagation::IsAAndPartOf)
                .unwrap(),
            ["GO:9000101", "GO:9000102"]
        );
        assert!(
            ontology
                .ancestors("GO:9000109", Propagation::IsA)
                .unwrap()
                .is_empty()
        );
        assert_eq!(
            ontology
                .descendants("GO:9000101", Propagation::IsAAndPartOf)
                .unwrap(),
            ["GO:9000102", "GO:9000103"]
        );

        // Region contributes 1 to itself and 0.8 to Root. Feature contributes
        // 1 to itself, 0.6 to Region, and 0.48 to Root.
        let expected = (1.0 + 0.6 + 0.8 + 0.48) / (1.0 + 0.8 + 1.0 + 0.6 + 0.48);
        let observed = ontology
            .wang_similarity("GO:9000102", "GO:9000103")
            .unwrap()
            .unwrap();
        assert!((observed - expected).abs() < 1.0e-14);
        assert_eq!(
            ontology
                .wang_similarity("GO:9000102", "GO:9000107")
                .unwrap(),
            None
        );
    }

    #[test]
    fn graph_validation_applies_after_deserialization() {
        let ontology = Ontology::from_obo(OBO.as_bytes()).unwrap();
        let mut encoded = serde_json::to_value(&ontology).unwrap();
        assert_eq!(encoded.as_object().unwrap().len(), 2);
        let decoded: Ontology = serde_json::from_value(encoded.clone()).unwrap();
        assert_eq!(
            ontology
                .ancestors("GO:9000103", Propagation::default())
                .unwrap(),
            decoded
                .ancestors("GO:9000103", Propagation::default())
                .unwrap()
        );
        encoded["terms"][0]["relationships"] = serde_json::json!([["is_a", "GO:9000103"]]);
        let error = serde_json::from_value::<Ontology>(encoded).unwrap_err();
        assert!(error.to_string().contains("cycle"));
    }

    #[test]
    fn gaf_filters_use_primary_taxon_evidence_and_polarity() {
        let ontology = Ontology::from_obo(OBO.as_bytes()).unwrap();
        let gaf = [
            "!gaf-version: 2.2".to_owned(),
            gaf_row(
                "A",
                "involved_in",
                "GO:9000109",
                "IDA",
                "taxon:9606|taxon:10090",
            ),
            gaf_row("A", "NOT|involved_in", "GO:9000103", "IDA", "taxon:9606"),
            gaf_row("B", "NOT|involved_in", "GO:9000103", "EXP", "taxon:9606"),
            gaf_row("C", "involved_in", "GO:9000103", "IEA", "taxon:9606"),
            gaf_row(
                "D",
                "involved_in",
                "GO:9000103",
                "EXP",
                "taxon:10090|taxon:9606",
            ),
            gaf_row("E", "involved_in", "GO:9000105", "EXP", "taxon:9606"),
            gaf_row("F", "involved_in", "GO:9000101", "ND", "taxon:9606"),
        ]
        .join("\n");
        let mut options = GafOptions::new(9606);
        options.exclude_evidence.insert("IEA".into());
        options.replace_obsolete = true;
        options.retain_annotations = true;
        let import = read_gaf(gaf.as_bytes(), &ontology, &options).unwrap();
        assert_eq!(import.annotations.len(), 6);
        assert_eq!(import.annotations[1].fields[3], "NOT|involved_in");
        assert_eq!(
            import.report,
            GafReport {
                rows: 7,
                other_taxa: 1,
                not_annotations: 2,
                no_biological_data: 1,
                filtered_evidence: 1,
                obsolete_excluded: 0,
                obsolete_replaced: 1,
                alternate_ids_resolved: 1,
                positive_rows: 2,
            }
        );
        assert_eq!(
            import
                .sets
                .iter()
                .map(|s| s.id.as_str())
                .collect::<Vec<_>>(),
            ["GO:9000101", "GO:9000102", "GO:9000103"]
        );
        assert!(import.sets.iter().all(|s| s.members == ["A", "E"]));

        options.propagation = Propagation::None;
        options.replace_obsolete = false;
        let import = read_gaf(gaf.as_bytes(), &ontology, &options).unwrap();
        assert_eq!(import.report.obsolete_excluded, 1);
        assert_eq!(import.sets.len(), 1);
        assert_eq!(import.sets[0].members, ["A"]);
    }

    #[test]
    fn sequence_and_column_collections_normalize_exact_members() {
        let gmt = read_gmt("SetA\tDescription\tB\tA\tA\n".as_bytes(), "custom").unwrap();
        assert_eq!(gmt[0].members, ["A", "B"]);
        assert_eq!(gmt[0].description, "Description");

        let gmx = read_gmx(
            "SetA\tSetB\nDescription\tSecond\nB\tZ\nA\t\n".as_bytes(),
            "custom",
        )
        .unwrap();
        assert_eq!(gmx[0], gmt[0]);
        assert_eq!(gmx[1].members, ["Z"]);

        let mut names: &[u8] = b"SetA\tFirst set\n";
        let sets =
            read_term2gene("SetA\tA\nSetA\tB\n".as_bytes(), Some(&mut names), "custom").unwrap();
        assert_eq!(sets[0].name, "First set");
        assert_eq!(sets[0].members, gmt[0].members);
        assert!(read_gmt("SetA\tDescription\t\n".as_bytes(), "custom").is_err());
    }

    #[test]
    fn local_pathway_import_preserves_species_and_deduplicates_members() {
        let mut names: &[u8] = b"hsa12345\tExample pathway\n";
        let sets = read_kegg(
            "hsa:16\tpath:hsa12345\nhsa:16\tpath:hsa12345\n".as_bytes(),
            Some(&mut names),
            "hsa",
        )
        .unwrap();
        assert_eq!(sets[0].name, "Example pathway");
        assert_eq!(sets[0].id, "hsa12345");
        assert_eq!(sets[0].members, ["hsa:16"]);
        assert!(read_kegg("mmu:16\tpath:hsa12345\n".as_bytes(), None, "hsa").is_err());
        assert!(read_kegg("hsa:16\tpath:ko12345\n".as_bytes(), None, "hsa").is_err());
        let links = concat!(
            "100\tR-HSA-99999\thttps://example.org/human\tExample human pathway\tTAS\tHomo sapiens\n",
            "100\tR-HSA-99999\thttps://example.org/human\tExample human pathway\tIEA\tHomo sapiens\n",
            "200\tR-MMU-99999\thttps://example.org/mouse\tExample mouse pathway\tIEA\tMus musculus\n",
        );
        let sets = read_reactome(links.as_bytes(), "Homo sapiens").unwrap();
        assert_eq!(sets.len(), 1);
        assert_eq!(sets[0].id, "R-HSA-99999");
        assert_eq!(sets[0].members, ["100"]);
        let filtered = read_reactome_filtered(
            links.as_bytes(),
            "Homo sapiens",
            &BTreeSet::from(["IEA".into()]),
            true,
        )
        .unwrap();
        assert_eq!(filtered.selected_rows, 2);
        assert_eq!(filtered.filtered_evidence, 1);
        assert_eq!(filtered.memberships[0].evidence, "IEA");
        assert_eq!(filtered.sets[0].members, ["100"]);
    }

    #[test]
    fn reactome_hierarchy_preserves_multiple_parents_and_rejects_cycles() {
        let relations = concat!(
            "R-HSA-90001\tR-HSA-90002\n",
            "R-HSA-90003\tR-HSA-90002\n",
            "R-MMU-90001\tR-MMU-90002\n",
        );
        let hierarchy = read_reactome_hierarchy(relations.as_bytes(), "HSA").unwrap();
        assert_eq!(
            hierarchy.parents("R-HSA-90002"),
            Some(&BTreeSet::from([
                "R-HSA-90001".into(),
                "R-HSA-90003".into()
            ]))
        );
        assert_eq!(
            hierarchy.children("R-HSA-90001"),
            Some(&BTreeSet::from(["R-HSA-90002".into()]))
        );
        assert!(hierarchy.parents("R-MMU-90002").is_none());
        let cycle = format!("{relations}R-HSA-90002\tR-HSA-90001\n");
        assert!(read_reactome_hierarchy(cycle.as_bytes(), "HSA").is_err());
    }
}
