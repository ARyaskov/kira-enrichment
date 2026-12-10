use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File, OpenOptions},
    io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::{Error, GeneId, Result, knowledge::Ontology};

const MAGIC: &[u8; 8] = b"KENRICH\0";
const VERSION: u32 = 1;
const HEADER_LEN: u64 = 92;
const MAX_PAYLOAD: u64 = 128 * 1024 * 1024;
const MAX_MEMBERS: u64 = 512 * 1024 * 1024;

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

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct GeneSet {
    pub id: String,
    pub collection: String,
    pub name: String,
    pub description: String,
    pub members: Vec<GeneId>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Mapping<'a> {
    Mapped(GeneId),
    Ambiguous(&'a [GeneId]),
    Unmapped,
}

#[derive(Clone, Debug, Serialize)]
pub struct Database {
    species: Species,
    genes: Vec<String>,
    aliases: BTreeMap<String, BTreeMap<String, Vec<GeneId>>>,
    sets: Vec<GeneSet>,
    resources: Vec<Resource>,
    ontology: Option<Ontology>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DatabaseMetadata {
    pub format_version: u32,
    pub species: Species,
    pub gene_count: usize,
    pub collections: BTreeMap<String, usize>,
    pub resources: Vec<Resource>,
    pub ontology_terms: usize,
}

#[derive(Serialize)]
struct SetHeaderView<'a> {
    id: &'a str,
    collection: &'a str,
    name: &'a str,
    description: &'a str,
    count: usize,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SetHeader {
    id: String,
    collection: String,
    name: String,
    description: String,
    count: usize,
}

#[derive(Serialize)]
struct IndexView<'a> {
    metadata: DatabaseMetadata,
    genes: &'a [String],
    aliases: &'a BTreeMap<String, BTreeMap<String, Vec<GeneId>>>,
    sets: Vec<SetHeaderView<'a>>,
    ontology: &'a Option<Ontology>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct DatabasePayload {
    metadata: DatabaseMetadata,
    genes: Vec<String>,
    aliases: BTreeMap<String, BTreeMap<String, Vec<GeneId>>>,
    sets: Vec<SetHeader>,
    ontology: Option<Ontology>,
}

struct SectionHeader {
    index: [u8; 32],
    memberships: [u8; 32],
    index_len: u64,
    memberships_len: u64,
}

impl SectionHeader {
    fn read(file: &mut BufReader<File>) -> Result<Self> {
        let mut header = [0; HEADER_LEN as usize];
        file.read_exact(&mut header)?;
        if &header[..8] != MAGIC || header[8..12] != VERSION.to_le_bytes() {
            return Err(Error::Invalid(
                "unsupported KENRICH magic or version".into(),
            ));
        }
        let index_len = u64::from_le_bytes(header[12..20].try_into().unwrap());
        let memberships_len = u64::from_le_bytes(header[20..28].try_into().unwrap());
        if index_len > MAX_PAYLOAD
            || memberships_len > MAX_MEMBERS
            || !memberships_len.is_multiple_of(4)
            || file.get_ref().metadata()?.len() != HEADER_LEN + index_len + memberships_len
        {
            return Err(Error::Invalid("invalid KENRICH section length".into()));
        }
        Ok(Self {
            index: header[28..60].try_into().unwrap(),
            memberships: header[60..92].try_into().unwrap(),
            index_len,
            memberships_len,
        })
    }

    fn index(&self, file: &mut BufReader<File>) -> Result<Vec<u8>> {
        let mut data = vec![0; self.index_len as usize];
        file.read_exact(&mut data)?;
        if Sha256::digest(&data)[..] != self.index {
            return Err(Error::Invalid("KENRICH index checksum mismatch".into()));
        }
        Ok(data)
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

fn valid_label(label: &str) -> bool {
    !label.is_empty() && label.trim() == label && !label.chars().any(char::is_control)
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
                id: id.to_owned(),
                collection: collection.to_owned(),
                name: name.to_owned(),
                description: description.to_owned(),
                members: Vec::new(),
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

    pub fn build(mut self) -> Result<Database> {
        if self.genes.len() > u32::MAX as usize {
            return Err(Error::Invalid(
                "gene dictionary exceeds the u32 limit".into(),
            ));
        }
        let genes: Vec<_> = self.genes.into_iter().collect();
        let id = |gene: &str| {
            // Builder registers every canonical target before assigning keys.
            genes
                .binary_search_by(|candidate| candidate.as_str().cmp(gene))
                .unwrap() as GeneId
        };
        let aliases = self
            .aliases
            .into_iter()
            .map(|(namespace, entries)| {
                let entries = entries
                    .into_iter()
                    .map(|(identifier, canonical)| {
                        (identifier, canonical.iter().map(|gene| id(gene)).collect())
                    })
                    .collect();
                (namespace, entries)
            })
            .collect();
        self.sets
            .sort_unstable_by(|(a, _), (b, _)| set_key(a).cmp(&set_key(b)));
        let sets = self
            .sets
            .into_iter()
            .map(|(mut set, members)| {
                set.members = members.iter().map(|gene| id(gene)).collect();
                set
            })
            .collect();
        self.resources.sort_by(|a, b| {
            (&a.collection, &a.release, &a.source, &a.sha256).cmp(&(
                &b.collection,
                &b.release,
                &b.source,
                &b.sha256,
            ))
        });
        let db = Database {
            species: self.species,
            genes,
            sets,
            aliases,
            resources: self.resources,
            ontology: self.ontology,
        };
        db.validate()?;
        Ok(db)
    }
}

fn set_key(set: &GeneSet) -> (&str, &str) {
    (&set.collection, &set.id)
}

fn sorted_unique<T: Ord>(values: &[T]) -> bool {
    values.windows(2).all(|pair| pair[0] < pair[1])
}

impl Database {
    pub fn species(&self) -> &Species {
        &self.species
    }
    pub fn gene_count(&self) -> usize {
        self.genes.len()
    }
    pub fn genes(&self) -> &[String] {
        &self.genes
    }
    pub fn sets(&self) -> &[GeneSet] {
        &self.sets
    }
    pub fn ontology(&self) -> Option<&Ontology> {
        self.ontology.as_ref()
    }
    pub fn resources(&self) -> &[Resource] {
        &self.resources
    }

    pub fn gene(&self, id: GeneId) -> Option<&str> {
        self.genes.get(id as usize).map(String::as_str)
    }

    pub fn resolve(&self, namespace: &str, identifier: &str) -> Mapping<'_> {
        if namespace == self.species.canonical_namespace {
            return self
                .genes
                .binary_search_by(|gene| gene.as_str().cmp(identifier))
                .map_or(Mapping::Unmapped, |id| Mapping::Mapped(id as GeneId));
        }
        match self
            .aliases
            .get(namespace)
            .and_then(|map| map.get(identifier))
            .map(Vec::as_slice)
        {
            Some([id]) => Mapping::Mapped(*id),
            Some(ids) => Mapping::Ambiguous(ids),
            None => Mapping::Unmapped,
        }
    }

    pub fn resolve_required(&self, namespace: &str, identifier: &str) -> Result<GeneId> {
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

    pub fn validate(&self) -> Result<()> {
        let valid_ids = |ids: &[GeneId]| {
            sorted_unique(ids)
                && ids
                    .last()
                    .is_none_or(|&id| (id as usize) < self.genes.len())
        };
        if self.species.taxonomy_id == 0
            || !valid_label(&self.species.name)
            || !valid_label(&self.species.canonical_namespace)
        {
            return Err(Error::Invalid(
                "species requires a nonzero taxon, name and canonical namespace".into(),
            ));
        }
        if self.genes.len() > u32::MAX as usize
            || !sorted_unique(&self.genes)
            || self.genes.iter().any(|gene| !valid_label(gene))
        {
            return Err(Error::Invalid("invalid canonical gene dictionary".into()));
        }
        if self
            .sets
            .windows(2)
            .any(|pair| set_key(&pair[0]) >= set_key(&pair[1]))
            || self.sets.iter().any(|set| {
                !valid_label(&set.id) || !valid_label(&set.collection) || !valid_ids(&set.members)
            })
        {
            return Err(Error::Invalid(
                "invalid or duplicate collection/term key or membership".into(),
            ));
        }
        if self.aliases.iter().any(|(namespace, aliases)| {
            namespace == &self.species.canonical_namespace
                || !valid_label(namespace)
                || aliases
                    .iter()
                    .any(|(id, genes)| !valid_label(id) || genes.is_empty() || !valid_ids(genes))
        }) {
            return Err(Error::Invalid(
                "invalid alias namespace, identifier or target".into(),
            ));
        }
        if self.resources.iter().any(|r| {
            !valid_label(&r.collection)
                || !valid_label(&r.release)
                || !valid_label(&r.source)
                || !valid_label(&r.license)
                || r.sha256.len() != 64
                || !r.sha256.bytes().all(|b| b.is_ascii_hexdigit())
        }) {
            return Err(Error::Invalid("invalid resource provenance".into()));
        }
        Ok(())
    }

    pub fn metadata(&self) -> DatabaseMetadata {
        let mut collections = BTreeMap::new();
        for set in &self.sets {
            *collections.entry(set.collection.clone()).or_insert(0) += 1;
        }
        DatabaseMetadata {
            format_version: VERSION,
            species: self.species.clone(),
            gene_count: self.genes.len(),
            collections,
            resources: self.resources.clone(),
            ontology_terms: self
                .ontology
                .as_ref()
                .map_or(0, |graph| graph.terms().len()),
        }
    }

    /// Reads and verifies the index section without loading member arrays.
    /// Use `open` to verify the entire database, including memberships.
    pub fn inspect(path: impl AsRef<Path>) -> Result<DatabaseMetadata> {
        #[derive(Deserialize)]
        struct IndexSummary {
            metadata: DatabaseMetadata,
        }
        let mut file = BufReader::new(File::open(path)?);
        let sections = SectionHeader::read(&mut file)?;
        let summary: IndexSummary = serde_json::from_slice(&sections.index(&mut file)?)?;
        if summary.metadata.format_version != VERSION {
            return Err(Error::Invalid("KENRICH version mismatch".into()));
        }
        Ok(summary.metadata)
    }

    /// Opens an owned snapshot and verifies the structure and both section digests.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let mut file = BufReader::new(File::open(path)?);
        let sections = SectionHeader::read(&mut file)?;
        let payload = sections.index(&mut file)?;
        let decoded: DatabasePayload = serde_json::from_slice(&payload)?;
        drop(payload);
        let expected = decoded.sets.iter().try_fold(0_u64, |total, set| {
            if set.count > decoded.genes.len() {
                return None;
            }
            total.checked_add((set.count as u64).checked_mul(4)?)
        });
        if expected != Some(sections.memberships_len) {
            return Err(Error::Invalid(
                "KENRICH set cardinality does not match the membership section".into(),
            ));
        }
        let mut hasher = Sha256::new();
        let mut storage = [0_u8; 16 * 1024];
        let mut sets = Vec::with_capacity(decoded.sets.len());
        for set in decoded.sets {
            let mut members = Vec::with_capacity(set.count);
            while members.len() < set.count {
                let words = (set.count - members.len()).min(storage.len() / 4);
                let chunk = &mut storage[..4 * words];
                file.read_exact(chunk)?;
                hasher.update(&*chunk);
                let (keys, _) = chunk.as_chunks::<4>();
                members.extend(keys.iter().copied().map(GeneId::from_le_bytes));
            }
            sets.push(GeneSet {
                id: set.id,
                collection: set.collection,
                name: set.name,
                description: set.description,
                members,
            });
        }
        if file.read(&mut [0])? != 0 || hasher.finalize()[..] != sections.memberships {
            return Err(Error::Invalid(
                "KENRICH membership checksum or length mismatch".into(),
            ));
        }
        let db = Self {
            species: decoded.metadata.species.clone(),
            genes: decoded.genes,
            aliases: decoded.aliases,
            sets,
            resources: decoded.metadata.resources.clone(),
            ontology: decoded.ontology,
        };
        db.validate()?;
        if db.metadata() != decoded.metadata {
            return Err(Error::Invalid(
                "KENRICH inspection metadata does not match the database".into(),
            ));
        }
        Ok(db)
    }

    /// Publishes an immutable snapshot. An existing destination is preserved.
    pub fn save(&self, path: impl AsRef<Path>) -> Result<()> {
        let index = IndexView {
            metadata: self.metadata(),
            genes: &self.genes,
            aliases: &self.aliases,
            sets: self
                .sets
                .iter()
                .map(|set| SetHeaderView {
                    id: &set.id,
                    collection: &set.collection,
                    name: &set.name,
                    description: &set.description,
                    count: set.members.len(),
                })
                .collect(),
            ontology: &self.ontology,
        };
        let mut payload = BoundedPayload(Vec::new());
        serde_json::to_writer(&mut payload, &index)?;
        let BoundedPayload(payload) = payload;
        let memberships_len = self
            .sets
            .iter()
            .try_fold(0_u64, |total, set| {
                total.checked_add((set.members.len() as u64).checked_mul(4)?)
            })
            .filter(|&len| len <= MAX_MEMBERS)
            .ok_or_else(|| Error::Invalid("KENRICH memberships exceed 512 MiB".into()))?;
        let dest = path.as_ref();
        let (temp, file) = Temporary::new(dest)?;
        let mut writer = BufWriter::new(file);
        writer.write_all(MAGIC)?;
        writer.write_all(&VERSION.to_le_bytes())?;
        writer.write_all(&(payload.len() as u64).to_le_bytes())?;
        writer.write_all(&memberships_len.to_le_bytes())?;
        writer.write_all(&Sha256::digest(&payload))?;
        writer.write_all(&[0; 32])?;
        writer.write_all(&payload)?;
        let mut hasher = Sha256::new();
        let mut scratch = Vec::with_capacity(16 * 1024);
        for set in &self.sets {
            for chunk in set.members.chunks(4096) {
                scratch.clear();
                scratch.extend(chunk.iter().flat_map(|key| key.to_le_bytes()));
                hasher.update(&scratch);
                writer.write_all(&scratch)?;
            }
        }
        writer.seek(SeekFrom::Start(60))?;
        writer.write_all(&hasher.finalize())?;
        writer.flush()?;
        writer.get_ref().sync_all()?;
        drop(writer);
        fs::hard_link(&temp.0, dest)?;
        #[cfg(unix)]
        if let Some(directory) = dest.parent() {
            File::open(if directory.as_os_str().is_empty() {
                Path::new(".")
            } else {
                directory
            })?
            .sync_all()?;
        }
        Ok(())
    }
}

struct BoundedPayload(Vec<u8>);

impl Write for BoundedPayload {
    fn write(&mut self, buffer: &[u8]) -> std::io::Result<usize> {
        if buffer.len() > MAX_PAYLOAD as usize - self.0.len() {
            return Err(std::io::Error::other("KENRICH payload exceeds 128 MiB"));
        }
        self.0.write(buffer)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

struct Temporary(PathBuf);

impl Temporary {
    fn new(dest: &Path) -> Result<(Self, File)> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        for _ in 0..128 {
            let file = dest.with_file_name(format!(
                ".kenrich-{}-{}.tmp",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            match OpenOptions::new().write(true).create_new(true).open(&file) {
                Ok(handle) => return Ok((Self(file), handle)),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(error) => return Err(error.into()),
            }
        }
        Err(Error::Invalid(
            "could not reserve a temporary database file".into(),
        ))
    }
}

impl Drop for Temporary {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}
