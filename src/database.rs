//! Species-scoped dictionaries, incidence indexes and immutable snapshots.

mod index;
mod layout;
mod snapshot;

use std::{
    cmp::Ordering,
    collections::{BTreeMap, BTreeSet},
    fmt,
    ops::{Deref, Range},
    path::Path,
    sync::{Arc, OnceLock},
};

use serde::{Deserialize, Serialize};

use crate::{Error, GeneId, Result, knowledge::Ontology};
use index::{Index, Words};
use layout::{Access, Kind, Region, VERSION};

fn invalid(detail: impl fmt::Display) -> Error {
    Error::Invalid(format!("KENRICH {detail}"))
}

fn reserve<T>(count: usize) -> Result<Vec<T>> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(count)
        .map_err(|_| invalid(format!("cannot reserve {count} elements")))?;
    Ok(values)
}

fn valid_label(label: &str) -> bool {
    !label.is_empty() && label.trim() == label && !label.chars().any(char::is_control)
}

fn sorted_unique<T: Ord>(values: &[T]) -> bool {
    values.windows(2).all(|pair| pair[0] < pair[1])
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct Species {
    pub taxonomy_id: u32,
    pub name: String,
    pub canonical_namespace: String,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct Resource {
    pub collection: String,
    pub release: String,
    pub source: String,
    pub license: String,
    pub sha256: String,
}

#[derive(Clone)]
enum TextStorage {
    Owned(String),
    Packed {
        section: Arc<Region>,
        start: u32,
        end: u32,
    },
}

/// Text stored directly in a verified string section or owned by an in-memory build.
#[derive(Clone)]
pub struct SnapshotText(TextStorage);

impl SnapshotText {
    pub fn as_str(&self) -> &str {
        match &self.0 {
            TextStorage::Owned(s) => s,
            TextStorage::Packed {
                section,
                start,
                end,
            } => {
                let bytes = &section.bytes()[*start as usize..*end as usize];
                // SAFETY: these immutable bounds and their UTF-8 content are
                // verified before constructing the text reference.
                unsafe { std::str::from_utf8_unchecked(bytes) }
            }
        }
    }

    fn resident_bytes(&self) -> usize {
        match &self.0 {
            TextStorage::Owned(s) => s.capacity(),
            TextStorage::Packed { .. } => 0,
        }
    }
}

impl From<String> for SnapshotText {
    fn from(s: String) -> Self {
        Self(TextStorage::Owned(s))
    }
}

impl Deref for SnapshotText {
    type Target = str;
    fn deref(&self) -> &str {
        self.as_str()
    }
}

impl AsRef<str> for SnapshotText {
    fn as_ref(&self) -> &str {
        self.as_str()
    }
}

impl fmt::Display for SnapshotText {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self.as_str(), out)
    }
}

impl fmt::Debug for SnapshotText {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(self.as_str(), out)
    }
}

impl PartialEq for SnapshotText {
    fn eq(&self, other: &Self) -> bool {
        self.as_str() == other.as_str()
    }
}

impl Eq for SnapshotText {}

impl PartialEq<String> for SnapshotText {
    fn eq(&self, other: &String) -> bool {
        self.as_str() == other.as_str()
    }
}

impl PartialEq<&str> for SnapshotText {
    fn eq(&self, other: &&str) -> bool {
        self.as_str() == *other
    }
}

impl Ord for SnapshotText {
    fn cmp(&self, other: &Self) -> Ordering {
        self.as_str().cmp(other.as_str())
    }
}

impl PartialOrd for SnapshotText {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Serialize for SnapshotText {
    fn serialize<S: serde::Serializer>(
        &self,
        serializer: S,
    ) -> std::result::Result<S::Ok, S::Error> {
        serializer.serialize_str(self.as_str())
    }
}

#[derive(Clone, Debug)]
pub struct Memberships(Words<GeneId>);

impl Memberships {
    pub fn is_mapped(&self) -> bool {
        self.0.is_mapped()
    }
}

impl AsRef<[GeneId]> for Memberships {
    fn as_ref(&self) -> &[GeneId] {
        self.0.as_slice()
    }
}

impl Deref for Memberships {
    type Target = [GeneId];
    fn deref(&self) -> &[GeneId] {
        self.as_ref()
    }
}

impl PartialEq for Memberships {
    fn eq(&self, other: &Self) -> bool {
        self.as_ref() == other.as_ref()
    }
}

impl Eq for Memberships {}

impl Serialize for Memberships {
    fn serialize<S: serde::Serializer>(
        &self,
        serializer: S,
    ) -> std::result::Result<S::Ok, S::Error> {
        self.as_ref().serialize(serializer)
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct GeneSet<M = Memberships> {
    pub id: SnapshotText,
    pub collection: SnapshotText,
    pub name: SnapshotText,
    pub description: SnapshotText,
    pub members: M,
    /// Canonical unprojected cardinality in the source snapshot.
    #[serde(skip)]
    pub original_size: usize,
}

impl<M> GeneSet<M> {
    fn key(&self) -> (&str, &str) {
        (self.collection.as_str(), self.id.as_str())
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Mapping<'a> {
    Mapped(GeneId),
    Ambiguous(&'a [GeneId]),
    Unmapped,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct DatabaseMetadata {
    pub format_version: u32,
    pub species: Species,
    pub gene_count: usize,
    pub collections: BTreeMap<String, usize>,
    pub resources: Vec<Resource>,
    pub ontology_terms: usize,
    pub incidence_count: u64,
    pub file_bytes: Option<u64>,
    pub snapshot_id: Option<String>,
    pub section_bytes: BTreeMap<String, u64>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Summary {
    species: Species,
    collections: BTreeMap<String, usize>,
    resources: Vec<Resource>,
}

impl Summary {
    fn validate(&self, genes: usize, terms: usize) -> Result<()> {
        if self.species.taxonomy_id == 0
            || !valid_label(&self.species.name)
            || !valid_label(&self.species.canonical_namespace)
        {
            return Err(invalid(
                "species requires a nonzero taxon, name and namespace",
            ));
        }
        let n = self
            .collections
            .iter()
            .try_fold(0_usize, |n, (collection, &count)| {
                if count == 0 || !valid_label(collection) {
                    None
                } else {
                    n.checked_add(count)
                }
            });
        if n != Some(terms) || genes > u32::MAX as usize {
            return Err(invalid("invalid collection or dictionary counts"));
        }
        if self.resources.iter().any(|r| {
            !valid_label(&r.collection)
                || !valid_label(&r.release)
                || !valid_label(&r.source)
                || !valid_label(&r.license)
                || r.sha256.len() != 64
                || !r.sha256.bytes().all(|b| b.is_ascii_hexdigit())
        }) || self
            .resources
            .windows(2)
            .any(|w| resource_key(&w[0]) > resource_key(&w[1]))
        {
            return Err(invalid("invalid resource provenance"));
        }
        Ok(())
    }
}

fn resource_key(r: &Resource) -> (&str, &str, &str, &str, &str) {
    (&r.collection, &r.release, &r.source, &r.sha256, &r.license)
}

#[derive(Clone, Debug)]
struct Alias {
    namespace: SnapshotText,
    identifier: SnapshotText,
    targets: Memberships,
}

impl Alias {
    fn key(&self) -> (&str, &str) {
        (self.namespace.as_str(), self.identifier.as_str())
    }
}

#[derive(Debug)]
enum Graph {
    Missing,
    Built(Ontology, usize),
    Encoded {
        section: Arc<Region>,
        count: u32,
        result: OnceLock<std::result::Result<(Ontology, usize), String>>,
    },
    Unavailable,
}

impl Graph {
    fn get(&self) -> Result<Option<&Ontology>> {
        match self {
            Self::Missing => Ok(None),
            Self::Unavailable => Err(invalid(
                "ontology was outside the selective verification plan",
            )),
            Self::Built(graph, _) => Ok(Some(graph)),
            Self::Encoded {
                section,
                count,
                result,
            } => match result.get_or_init(|| {
                let graph: Ontology =
                    serde_json::from_slice(section.bytes()).map_err(|e| e.to_string())?;
                if graph.terms().len() != *count as usize {
                    return Err("ontology term count disagrees with structural header".to_owned());
                }
                let bytes = graph_resident_estimate(&graph);
                Ok((graph, bytes))
            }) {
                Ok((graph, _)) => Ok(Some(graph)),
                Err(error) => Err(invalid(format!("ontology: {error}"))),
            },
        }
    }
}

impl Graph {
    fn resident_estimate(&self) -> usize {
        match self {
            Self::Built(_, bytes) => *bytes,
            Self::Encoded { result, .. } => match result.get() {
                Some(Ok((_, bytes))) => *bytes,
                Some(Err(error)) => error.capacity(),
                None => 0,
            },
            _ => 0,
        }
    }
}

fn graph_resident_estimate(graph: &Ontology) -> usize {
    let string_vector_bytes = |values: &Vec<String>| {
        values.capacity() * size_of::<String>() + values.iter().map(String::capacity).sum::<usize>()
    };
    let pair_vector_bytes = |values: &Vec<(String, String)>| {
        values.capacity() * size_of::<(String, String)>()
            + values
                .iter()
                .map(|(a, b)| a.capacity() + b.capacity())
                .sum::<usize>()
    };
    // Charge decoded heap buffers and conservatively estimate the lookup
    // tree, parent and child vectors and the topological traversal array.
    let mut bytes = std::mem::size_of_val(graph.terms()) + pair_vector_bytes(&graph.header);
    for term in graph.terms() {
        bytes = bytes.saturating_add(
            term.id.capacity() * 2
                + term.name.capacity()
                + term.definition.capacity()
                + string_vector_bytes(&term.synonyms)
                + string_vector_bytes(&term.alternative_ids)
                + string_vector_bytes(&term.replacements)
                + string_vector_bytes(&term.consider)
                + pair_vector_bytes(&term.relationships)
                + pair_vector_bytes(&term.metadata)
                + 192 * (1 + term.alternative_ids.len())
                + 64 * term.relationships.len(),
        );
    }
    bytes
}

#[derive(Clone, Debug)]
struct Shared {
    metadata: DatabaseMetadata,
    genes: Arc<Vec<SnapshotText>>,
    aliases: Arc<Vec<Alias>>,
    graph: Arc<Graph>,
    access: Access,
    file_sha256: Option<String>,
    resident_bytes: usize,
}

impl Shared {
    fn resolve(&self, namespace: &str, identifier: &str) -> Mapping<'_> {
        if namespace == self.metadata.species.canonical_namespace {
            return self
                .genes
                .binary_search_by(|gene| gene.as_str().cmp(identifier))
                .map_or(Mapping::Unmapped, |id| Mapping::Mapped(id as GeneId));
        }
        match self
            .aliases
            .binary_search_by(|alias| alias.key().cmp(&(namespace, identifier)))
        {
            Ok(index) => match self.aliases[index].targets.as_ref() {
                [id] => Mapping::Mapped(*id),
                ids => Mapping::Ambiguous(ids),
            },
            Err(_) => Mapping::Unmapped,
        }
    }
    fn has_namespace(&self, namespace: &str) -> bool {
        namespace == self.metadata.species.canonical_namespace
            || self
                .aliases
                .binary_search_by(|alias| alias.namespace.as_str().cmp(namespace))
                .is_ok()
    }
    fn gene(&self, id: GeneId) -> Option<&str> {
        self.genes.get(id as usize).map(SnapshotText::as_str)
    }
    fn resolve_required(&self, namespace: &str, identifier: &str) -> Result<GeneId> {
        match self.resolve(namespace, identifier) {
            Mapping::Mapped(id) => Ok(id),
            Mapping::Unmapped => Err(Error::Invalid(format!(
                "unmapped {namespace} identifier {identifier:?}"
            ))),
            Mapping::Ambiguous(ids) => {
                let names: Vec<_> = ids.iter().filter_map(|&id| self.gene(id)).collect();
                Err(Error::Invalid(format!(
                    "ambiguous {namespace} identifier {identifier:?}: {}",
                    names.join(", ")
                )))
            }
        }
    }
    fn access_mode(&self) -> &'static str {
        if self.access.mapped_bytes == 0 {
            "owned"
        } else {
            "mapped"
        }
    }
}

/// A validated numerical snapshot or completed in-memory build.
#[derive(Clone, Debug)]
pub struct Database<M = Memberships> {
    shared: Arc<Shared>,
    sets: Arc<Vec<GeneSet<M>>>,
    index: Arc<Index>,
}

/// A database whose sections can be backed by a safely mapped file.
pub type MappedDatabase = Database;

fn term_ordinal<M>(sets: &[GeneSet<M>], collection: &str, id: &str) -> Option<usize> {
    sets.binary_search_by(|set| set.key().cmp(&(collection, id)))
        .ok()
}

fn collection_range<M>(sets: &[GeneSet<M>], collection: &str) -> Range<usize> {
    sets.partition_point(|s| s.collection.as_str() < collection)
        ..sets.partition_point(|s| s.collection.as_str() <= collection)
}

impl<M: AsRef<[GeneId]>> Database<M> {
    pub fn species(&self) -> &Species {
        &self.shared.metadata.species
    }
    pub fn gene_count(&self) -> usize {
        self.shared.metadata.gene_count
    }
    pub fn genes(&self) -> &[SnapshotText] {
        &self.shared.genes
    }
    pub fn sets(&self) -> &[GeneSet<M>] {
        &self.sets
    }
    pub fn ontology(&self) -> Result<Option<&Ontology>> {
        self.shared.graph.get()
    }
    pub fn resources(&self) -> &[Resource] {
        &self.shared.metadata.resources
    }
    pub fn gene(&self, id: GeneId) -> Option<&str> {
        self.shared.gene(id)
    }
    pub fn has_namespace(&self, namespace: &str) -> bool {
        self.shared.has_namespace(namespace)
    }
    pub fn resolve(&self, namespace: &str, identifier: &str) -> Mapping<'_> {
        self.shared.resolve(namespace, identifier)
    }
    pub fn resolve_required(&self, namespace: &str, identifier: &str) -> Result<GeneId> {
        self.shared.resolve_required(namespace, identifier)
    }
    /// Exhaustive validation. Numerical invariants were validated when opening the
    /// immutable snapshot. Check the GO structure and cache the result here.
    pub fn validate(&self) -> Result<()> {
        self.ontology().map(|_| ())
    }
    pub fn metadata(&self) -> DatabaseMetadata {
        self.shared.metadata.clone()
    }
    pub fn file_sha256(&self) -> Option<&str> {
        self.shared.file_sha256.as_deref()
    }
    pub fn access_mode(&self) -> &'static str {
        self.shared.access_mode()
    }
    pub fn access_fallback(&self) -> Option<&'static str> {
        self.shared.access.fallback
    }
    pub fn mapped_bytes(&self) -> usize {
        self.shared.access.mapped_bytes
    }
    /// Capacity of retained numerical sections and decoded dictionary and term records.
    pub fn resident_bytes(&self) -> usize {
        self.shared
            .resident_bytes
            .saturating_add(self.shared.graph.resident_estimate())
    }
    pub fn postings(&self, gene: GeneId) -> &[u32] {
        self.index.posting(gene)
    }
    pub fn bitmap(&self, term: usize) -> Option<&[u64]> {
        self.index.bitmap(term)
    }
    pub fn bitmap_span(&self, first: usize, end: usize) -> Option<&[u64]> {
        self.index.bitmap_span(first, end)
    }
    pub fn collection_range(&self, collection: &str) -> Range<usize> {
        collection_range(&self.sets, collection)
    }
    pub fn term_ordinal(&self, collection: &str, id: &str) -> Option<usize> {
        term_ordinal(&self.sets, collection, id)
    }
    pub fn save(&self, path: impl AsRef<Path>) -> Result<()> {
        snapshot::save(self, path.as_ref())
    }
}

/// A selectively verified, read-only query. It cannot be used for analysis.
#[derive(Clone, Debug)]
pub struct SnapshotQuery {
    shared: Arc<Shared>,
    sets: Arc<Vec<GeneSet>>,
    verified: Vec<&'static str>,
}

impl SnapshotQuery {
    pub fn species(&self) -> &Species {
        &self.shared.metadata.species
    }
    pub fn metadata(&self) -> DatabaseMetadata {
        self.shared.metadata.clone()
    }
    pub fn gene_count(&self) -> usize {
        self.shared.metadata.gene_count
    }
    pub fn gene(&self, id: GeneId) -> Option<&str> {
        self.shared.gene(id)
    }
    pub fn has_namespace(&self, namespace: &str) -> bool {
        self.shared.has_namespace(namespace)
    }
    pub fn resolve(&self, namespace: &str, identifier: &str) -> Mapping<'_> {
        self.shared.resolve(namespace, identifier)
    }
    pub fn resolve_required(&self, namespace: &str, identifier: &str) -> Result<GeneId> {
        self.shared.resolve_required(namespace, identifier)
    }
    /// Terms-only plans expose the stored original cardinality without memberships.
    pub fn sets(&self) -> &[GeneSet] {
        &self.sets
    }
    pub fn term_ordinal(&self, collection: &str, id: &str) -> Option<usize> {
        term_ordinal(&self.sets, collection, id)
    }
    pub fn collection_range(&self, collection: &str) -> Range<usize> {
        collection_range(&self.sets, collection)
    }
    pub fn ontology(&self) -> Result<Option<&Ontology>> {
        self.shared.graph.get()
    }
    pub fn access_mode(&self) -> &'static str {
        self.shared.access_mode()
    }
    pub fn access_fallback(&self) -> Option<&'static str> {
        self.shared.access.fallback
    }
    pub fn verified_sections(&self) -> &[&'static str] {
        &self.verified
    }
}

impl Database {
    pub fn inspect(path: impl AsRef<Path>) -> Result<DatabaseMetadata> {
        Self::open_selective(path, "owned", "summary").map(|snapshot| snapshot.metadata())
    }
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        Self::open_access(path, "owned")
    }

    pub fn open_access(path: impl AsRef<Path>, mode: &str) -> Result<Self> {
        Self::open_budgeted(path, mode, layout::LIMIT as usize)
    }
    /// Open with a conservative preflight limit for owned section and index allocations.
    pub fn open_budgeted(path: impl AsRef<Path>, mode: &str, limit: usize) -> Result<Self> {
        let (dir, sections, digest, access) = layout::open(path.as_ref(), mode, None, limit)?;
        snapshot::decode_full(&dir, &sections, digest, access)
    }
    pub fn open_selective(path: impl AsRef<Path>, mode: &str, plan: &str) -> Result<SnapshotQuery> {
        let kinds = match plan {
            "summary" => &[Kind::Summary][..],
            "dictionary" => &[
                Kind::Summary,
                Kind::StringOffsets,
                Kind::Strings,
                Kind::Genes,
                Kind::AliasRecords,
                Kind::AliasTargets,
            ],
            "terms" => &[
                Kind::Summary,
                Kind::StringOffsets,
                Kind::Strings,
                Kind::Terms,
            ],
            "members" | "forward" => &[
                Kind::Summary,
                Kind::StringOffsets,
                Kind::Strings,
                Kind::Genes,
                Kind::Terms,
                Kind::ForwardOffsets,
                Kind::ForwardKeys,
            ],
            "ontology" => &[Kind::Summary, Kind::Ontology],
            _ => return Err(invalid("unknown selective verification plan")),
        };
        let (dir, sections, _, access) =
            layout::open(path.as_ref(), mode, Some(kinds), layout::LIMIT as usize)?;
        let (shared, sets) = snapshot::decode(&dir, &sections, None, access)?;
        Ok(SnapshotQuery {
            shared: Arc::new(shared),
            sets,
            verified: kinds.iter().map(|k| k.name()).collect(),
        })
    }

    pub fn from_reader(mut reader: impl std::io::Read, length: u64) -> Result<Self> {
        let (dir, prefix) = layout::Directory::read(&mut reader, length)?;
        layout::preflight(&dir, None, false, layout::LIMIT as usize)?;
        let (sections, digest) = layout::read_all(&mut reader, &dir, &prefix)?;
        snapshot::decode_full(&dir, &sections, Some(digest), Access::default())
    }

    pub fn has_mapped_memberships(&self) -> bool {
        self.access_mode() == "mapped" && cfg!(target_endian = "little")
    }

    /// Open a user-managed immutable file with a read-only mapping.
    ///
    /// # Safety
    ///
    /// The opened file must be immutable for the lifetime of every database
    /// handle and cloned term or membership view, including all other file
    /// descriptors and aliases. Replacing the pathname with a separate file
    /// is permitted. Use `open_access` when immutability cannot be guaranteed.
    pub unsafe fn open_mapped_immutable(path: impl AsRef<Path>) -> Result<Self> {
        use std::fs::File;
        let mut file = File::open(path)?;
        let metadata = file.metadata()?;
        if !metadata.is_file() {
            return Err(invalid("expected a regular snapshot file"));
        }
        let (directory, prefix) = layout::Directory::read(&mut file, metadata.len())?;
        // SAFETY: the caller guarantees immutability, and the validated header
        // establishes that the requested extent is within the file and bounded.
        let map = unsafe {
            memmap2::MmapOptions::new()
                .len(directory.file_length as usize)
                .map(&file)?
        };
        let access = Access {
            mapped_bytes: map.len(),
            fallback: None,
        };
        let (sections, digest) = layout::map_sections(map, &directory, &prefix, None)?;
        snapshot::decode_full(&directory, &sections, digest, access)
    }
}

#[derive(Clone)]
pub struct DatabaseBuilder {
    species: Species,
    genes: BTreeSet<String>,
    aliases: BTreeMap<String, BTreeMap<String, BTreeSet<String>>>,
    sets: Vec<(GeneSet, BTreeSet<String>)>,
    resources: Vec<Resource>,
    ontology: Option<Ontology>,
}

impl DatabaseBuilder {
    pub fn new(species: Species) -> Self {
        Self {
            species,
            genes: BTreeSet::new(),
            aliases: BTreeMap::new(),
            sets: Vec::new(),
            resources: Vec::new(),
            ontology: None,
        }
    }
    pub fn add_gene(&mut self, canonical: impl Into<String>) {
        self.genes.insert(canonical.into());
    }

    /// Registers an explicit projection into the canonical namespace.
    pub fn add_alias(&mut self, namespace: &str, identifier: &str, canonical: &str) {
        self.add_gene(canonical);
        self.aliases
            .entry(namespace.to_owned())
            .or_default()
            .entry(identifier.to_owned())
            .or_default()
            .insert(canonical.to_owned());
    }

    /// Members must be canonical identifiers. Collection members enter the dictionary.
    pub fn add_set<I, S>(
        &mut self,
        collection: &str,
        id: &str,
        name: &str,
        description: &str,
        members: I,
    ) where
        I: IntoIterator<Item = S>,
        S: Into<String>,
    {
        let names: BTreeSet<_> = members.into_iter().map(Into::into).collect();
        self.genes.extend(names.iter().cloned());
        self.sets.push((
            GeneSet {
                id: id.to_owned().into(),
                collection: collection.to_owned().into(),
                name: name.to_owned().into(),
                description: description.to_owned().into(),
                original_size: names.len(),
                members: Memberships(Words::Owned(Vec::new())),
            },
            names,
        ));
    }

    pub fn set_ontology(&mut self, ontology: Ontology) {
        self.ontology = Some(ontology);
    }
    pub fn add_resource(&mut self, resource: Resource) {
        self.resources.push(resource);
    }

    pub fn build(self) -> Result<Database> {
        self.build_budgeted(usize::MAX)
    }

    /// Admit the compiler's staging, indexes and writer scratch within an
    /// estimated managed memory limit. Source parsing is owned by the caller.
    pub fn build_budgeted(mut self, limit: usize) -> Result<Database> {
        let genes = self.genes.len();
        let sets = self.sets.len();
        let mut bytes = 128_usize.saturating_mul(1024);
        bytes = bytes
            .saturating_add(genes.saturating_mul(160))
            .saturating_add(sets.saturating_mul(512));
        for gene in &self.genes {
            bytes = bytes.saturating_add(gene.capacity());
        }
        let mut dense = 0_usize;
        for (set, members) in &self.sets {
            let words = genes.div_ceil(64);
            if members.len() >= 512.max(words.saturating_mul(4)) {
                dense = dense
                    .saturating_add(words.saturating_mul(8))
                    .min(index::BITMAP_LIMIT as usize);
            }
            bytes = bytes
                .saturating_add(set.id.resident_bytes())
                .saturating_add(set.collection.resident_bytes())
                .saturating_add(set.name.resident_bytes())
                .saturating_add(set.description.resident_bytes())
                .saturating_add(members.len().saturating_mul(64));
            for member in members {
                bytes = bytes.saturating_add(member.capacity());
            }
        }
        for (namespace, aliases) in &self.aliases {
            bytes = bytes.saturating_add(96 + namespace.capacity());
            for (id, targets) in aliases {
                bytes = bytes
                    .saturating_add(id.capacity())
                    .saturating_add(namespace.capacity())
                    .saturating_add(208)
                    .saturating_add(targets.len().saturating_mul(64));
                for target in targets {
                    bytes = bytes.saturating_add(target.capacity());
                }
            }
        }
        for resource in &self.resources {
            bytes = bytes.saturating_add(
                128 + resource.collection.capacity()
                    + resource.release.capacity()
                    + resource.source.capacity()
                    + resource.license.capacity()
                    + resource.sha256.capacity(),
            );
        }
        bytes = bytes
            .saturating_add(dense)
            .saturating_add(self.ontology.as_ref().map_or(0, graph_resident_estimate));
        if bytes > limit {
            return Err(invalid(format!(
                "snapshot build needs at least {bytes} managed bytes by the preflight estimate, limit {limit}. Raise the memory limit or reduce input size"
            )));
        }
        if self.genes.len() > u32::MAX as usize || self.sets.len() > u32::MAX as usize {
            return Err(invalid("dictionary or term count exceeds the u32 limit"));
        }
        if self.genes.iter().any(|gene| !valid_label(gene)) {
            return Err(invalid("invalid canonical gene dictionary"));
        }
        let mut genes = reserve(self.genes.len())?;
        genes.extend(self.genes.into_iter().map(SnapshotText::from));
        let id = |gene: &str| {
            // The builder registers every canonical target before assigning keys.
            let index = genes
                .binary_search_by(|candidate| candidate.as_str().cmp(gene))
                .unwrap();
            index as GeneId
        };
        let mut aliases = reserve(self.aliases.values().map(BTreeMap::len).sum())?;
        for (namespace, entries) in self.aliases {
            if namespace == self.species.canonical_namespace || !valid_label(&namespace) {
                return Err(invalid("invalid alias namespace"));
            }
            for (identifier, targets) in entries {
                if !valid_label(&identifier) || targets.is_empty() {
                    return Err(invalid("invalid alias identifier or targets"));
                }
                let mut keys = reserve(targets.len())?;
                keys.extend(targets.iter().map(|gene| id(gene)));
                aliases.push(Alias {
                    namespace: namespace.clone().into(),
                    identifier: identifier.into(),
                    targets: Memberships(Words::Owned(keys)),
                });
            }
        }
        let mut sets = reserve(self.sets.len())?;
        self.sets
            .sort_unstable_by(|(a, _), (b, _)| a.key().cmp(&b.key()));
        let mut collections = BTreeMap::new();
        for (mut set, members) in self.sets {
            if !valid_label(&set.id)
                || !valid_label(&set.collection)
                || sets.last().is_some_and(|p: &GeneSet| p.key() >= set.key())
            {
                return Err(invalid("invalid or duplicate collection/term key"));
            }
            let mut keys = reserve(members.len())?;
            keys.extend(members.iter().map(|gene| id(gene)));
            set.members = Memberships(Words::Owned(keys));
            *collections.entry(set.collection.to_string()).or_insert(0) += 1;
            sets.push(set);
        }
        self.resources
            .sort_unstable_by(|a, b| resource_key(a).cmp(&resource_key(b)));
        let summary = Summary {
            species: self.species,
            resources: self.resources,
            collections,
        };
        summary.validate(genes.len(), sets.len())?;
        let index = Index::build(genes.len(), &sets)?;
        let resident_bytes = index
            .capacity_bytes()
            .saturating_add(record_bytes(&sets, &genes, &aliases));
        let metadata = DatabaseMetadata {
            format_version: VERSION,
            species: summary.species,
            gene_count: genes.len(),
            collections: summary.collections,
            resources: summary.resources,
            ontology_terms: self
                .ontology
                .as_ref()
                .map_or(0, |graph| graph.terms().len()),
            incidence_count: index.keys().len() as u64,
            file_bytes: None,
            snapshot_id: None,
            section_bytes: BTreeMap::new(),
        };
        let shared = Shared {
            metadata,
            genes: Arc::new(genes),
            aliases: Arc::new(aliases),
            graph: Arc::new(self.ontology.map_or(Graph::Missing, |graph| {
                let bytes = graph_resident_estimate(&graph);
                Graph::Built(graph, bytes)
            })),
            resident_bytes,
            access: Access::default(),
            file_sha256: None,
        };
        Ok(Database {
            shared: Arc::new(shared),
            sets: Arc::new(sets),
            index: Arc::new(index),
        })
    }
}

fn record_bytes(sets: &[GeneSet], genes: &[SnapshotText], aliases: &[Alias]) -> usize {
    std::mem::size_of_val(sets)
        .saturating_add(std::mem::size_of_val(genes))
        .saturating_add(std::mem::size_of_val(aliases))
        .saturating_add(
            sets.iter()
                .map(|set| {
                    set.id.resident_bytes()
                        + set.collection.resident_bytes()
                        + set.name.resident_bytes()
                        + set.description.resident_bytes()
                        + set.members.0.capacity_bytes()
                })
                .sum(),
        )
        .saturating_add(genes.iter().map(SnapshotText::resident_bytes).sum())
        .saturating_add(
            aliases
                .iter()
                .map(|a| {
                    a.namespace.resident_bytes()
                        + a.identifier.resident_bytes()
                        + a.targets.0.capacity_bytes()
                })
                .sum(),
        )
}
