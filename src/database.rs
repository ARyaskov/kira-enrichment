use std::{
    collections::{BTreeMap, BTreeSet},
    fs::{self, File, OpenOptions},
    io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
    sync::{
        Arc,
        atomic::{AtomicU64, Ordering},
    },
};

use memmap2::{Mmap, MmapOptions};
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
pub struct GeneSet<M = Vec<GeneId>> {
    pub id: String,
    pub collection: String,
    pub name: String,
    pub description: String,
    pub members: M,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Mapping<'a> {
    Mapped(GeneId),
    Ambiguous(&'a [GeneId]),
    Unmapped,
}

#[derive(Clone, Debug, Serialize)]
pub struct Database<M = Vec<GeneId>> {
    species: Species,
    genes: Vec<String>,
    aliases: BTreeMap<String, BTreeMap<String, Vec<GeneId>>>,
    sets: Vec<GeneSet<M>>,
    resources: Vec<Resource>,
    ontology: Option<Ontology>,
}

/// An analyzed snapshot whose membership storage can retain a read-only mapping.
pub type MappedDatabase = Database<Memberships>;

#[derive(Clone, Debug)]
pub struct Memberships(MemberStorage);

#[derive(Clone, Debug)]
enum MemberStorage {
    Owned(Vec<GeneId>),
    Mapped {
        file: Arc<Mmap>,
        offset: usize,
        count: usize,
    },
}

impl Memberships {
    pub fn is_mapped(&self) -> bool {
        matches!(self.0, MemberStorage::Mapped { .. })
    }
}

impl AsRef<[GeneId]> for Memberships {
    fn as_ref(&self) -> &[GeneId] {
        match &self.0 {
            MemberStorage::Owned(genes) => genes,
            MemberStorage::Mapped {
                file,
                offset,
                count,
            } => {
                let bytes = &file[*offset..*offset + *count * size_of::<GeneId>()];
                // SAFETY: the constructor proves alignment and bounds. Every bit
                // pattern of GeneId (u32) is valid, and the immutable mapping is
                // retained by the Arc for at least the lifetime of the returned slice.
                unsafe { std::slice::from_raw_parts(bytes.as_ptr().cast(), *count) }
            }
        }
    }
}

impl std::ops::Deref for Memberships {
    type Target = [GeneId];

    fn deref(&self) -> &Self::Target {
        self.as_ref()
    }
}

impl Serialize for Memberships {
    fn serialize<S: serde::Serializer>(
        &self,
        serializer: S,
    ) -> std::result::Result<S::Ok, S::Error> {
        self.as_ref().serialize(serializer)
    }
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

impl DatabasePayload {
    fn check_cardinalities(&self, section_len: u64) -> Result<()> {
        let expected = self.sets.iter().try_fold(0_u64, |total, set| {
            if set.count > self.genes.len() {
                return None;
            }
            total.checked_add((set.count as u64).checked_mul(4)?)
        });
        if expected == Some(section_len) {
            Ok(())
        } else {
            Err(Error::Invalid(
                "KENRICH set cardinality does not match the membership section".into(),
            ))
        }
    }
}

struct SectionHeader {
    index: [u8; 32],
    memberships: [u8; 32],
    index_len: u64,
    memberships_len: u64,
}

impl SectionHeader {
    fn read(file: &mut impl Read, length: u64) -> Result<Self> {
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
            || length != HEADER_LEN + index_len + memberships_len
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

    fn index(&self, file: &mut impl Read) -> Result<Vec<u8>> {
        let mut data = vec![0; self.index_len as usize];
        file.read_exact(&mut data)?;
        self.check_index(&data)?;
        Ok(data)
    }

    fn check_index(&self, bytes: &[u8]) -> Result<()> {
        if Sha256::digest(bytes)[..] != self.index {
            return Err(Error::Invalid("KENRICH index checksum mismatch".into()));
        }
        Ok(())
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

fn set_key<M>(set: &GeneSet<M>) -> (&str, &str) {
    (&set.collection, &set.id)
}

fn sorted_unique<T: Ord>(values: &[T]) -> bool {
    values.windows(2).all(|pair| pair[0] < pair[1])
}

impl<M: AsRef<[GeneId]>> Database<M> {
    pub fn species(&self) -> &Species {
        &self.species
    }
    pub fn gene_count(&self) -> usize {
        self.genes.len()
    }
    pub fn genes(&self) -> &[String] {
        &self.genes
    }
    pub fn sets(&self) -> &[GeneSet<M>] {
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

    pub fn has_namespace(&self, namespace: &str) -> bool {
        namespace == self.species.canonical_namespace || self.aliases.contains_key(namespace)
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
                !valid_label(&set.id)
                    || !valid_label(&set.collection)
                    || !valid_ids(set.members.as_ref())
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

    fn from_parts(
        metadata: DatabaseMetadata,
        genes: Vec<String>,
        aliases: BTreeMap<String, BTreeMap<String, Vec<GeneId>>>,
        sets: Vec<GeneSet<M>>,
        ontology: Option<Ontology>,
    ) -> Result<Self> {
        let db = Self {
            species: metadata.species.clone(),
            genes,
            aliases,
            sets,
            resources: metadata.resources.clone(),
            ontology,
        };
        db.validate()?;
        if db.metadata() != metadata {
            return Err(Error::Invalid(
                "KENRICH inspection metadata does not match the database".into(),
            ));
        }
        Ok(db)
    }
}

impl Database {
    /// Reads and verifies the index section without loading member arrays.
    /// Use `open` to verify the entire database, including memberships.
    pub fn inspect(path: impl AsRef<Path>) -> Result<DatabaseMetadata> {
        #[derive(Deserialize)]
        struct IndexSummary {
            metadata: DatabaseMetadata,
        }
        let file = File::open(path)?;
        let length = file.metadata()?.len();
        let mut file = BufReader::new(file);
        let sections = SectionHeader::read(&mut file, length)?;
        let summary: IndexSummary = serde_json::from_slice(&sections.index(&mut file)?)?;
        if summary.metadata.format_version != VERSION {
            return Err(Error::Invalid("KENRICH version mismatch".into()));
        }
        Ok(summary.metadata)
    }

    /// Opens an owned snapshot and verifies the structure and both section digests.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let file = File::open(path)?;
        let length = file.metadata()?.len();
        Self::from_reader(BufReader::new(file), length)
    }

    /// Read a complete KENRICH snapshot. Supply its exact encoded byte length.
    pub fn from_reader(mut file: impl Read, length: u64) -> Result<Self> {
        let sections = SectionHeader::read(&mut file, length)?;
        let payload = sections.index(&mut file)?;
        let decoded: DatabasePayload = serde_json::from_slice(&payload)?;
        drop(payload);
        decoded.check_cardinalities(sections.memberships_len)?;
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
        Self::from_parts(
            decoded.metadata,
            decoded.genes,
            decoded.aliases,
            sets,
            decoded.ontology,
        )
    }

    fn into_memberships(self) -> MappedDatabase {
        Database {
            species: self.species,
            genes: self.genes,
            aliases: self.aliases,
            resources: self.resources,
            ontology: self.ontology,
            sets: self
                .sets
                .into_iter()
                .map(|set| GeneSet {
                    id: set.id,
                    collection: set.collection,
                    name: set.name,
                    description: set.description,
                    members: Memberships(MemberStorage::Owned(set.members)),
                })
                .collect(),
        }
    }

    /// Prefer verified file mappings, falling back to the owned reader on ordinary
    /// writable files and platforms without an OS-backed immutability check.
    pub fn open_prefer_mapped(path: impl AsRef<Path>) -> Result<MappedDatabase> {
        let file = File::open(path)?;
        let length = file.metadata()?.len();
        match mapping_options(&file, length)?.map_if_safe(&file) {
            Ok(map) => MappedDatabase::from_mapping(map),
            Err(error) if error.not_safe() || error.not_supported() => {
                Ok(Self::from_reader(BufReader::new(file), length)?.into_memberships())
            }
            Err(error) => Err(std::io::Error::from(error).into()),
        }
    }

    /// Open a user-managed immutable file with a read-only mapping.
    ///
    /// # Safety
    ///
    /// From opening the file until every returned database and cloned membership
    /// is dropped, nothing may modify or truncate the opened file, including
    /// through an alias, existing writable descriptor, or another process.
    /// Replacing the pathname by an atomic rename of a separate file is allowed.
    /// Use `open_prefer_mapped` when the file's immutability cannot be guaranteed.
    pub unsafe fn open_mapped_immutable(path: impl AsRef<Path>) -> Result<MappedDatabase> {
        let file = File::open(path)?;
        let length = file.metadata()?.len();
        // SAFETY: the caller guarantees immutability of the opened file for the
        // entire lifetime of the map, and mapping_options bounds the region.
        let map = unsafe { mapping_options(&file, length)?.map(&file)? };
        MappedDatabase::from_mapping(map)
    }
}

fn mapping_options(file: &File, length: u64) -> Result<MmapOptions> {
    if !file.metadata()?.is_file()
        || !(HEADER_LEN..=HEADER_LEN + MAX_PAYLOAD + MAX_MEMBERS).contains(&length)
    {
        return Err(Error::Invalid(
            "invalid KENRICH file or length for mapping".into(),
        ));
    }
    let mut options = MmapOptions::new();
    options.len(length as usize);
    Ok(options)
}

impl MappedDatabase {
    /// Whether this snapshot borrows membership arrays from its mapping.
    pub fn has_mapped_memberships(&self) -> bool {
        self.sets.first().is_some_and(|set| set.members.is_mapped())
    }

    fn from_mapping(map: Mmap) -> Result<Self> {
        let length = map.len() as u64;
        let mut tail: &[u8] = &map;
        let sections = SectionHeader::read(&mut tail, length)?;
        let (index, members) = tail.split_at(sections.index_len as usize);
        if !cfg!(target_endian = "little")
            || members.as_ptr().align_offset(align_of::<GeneId>()) != 0
        {
            // Legacy v1 writers did not align the section. Decode instead of casting it.
            return Ok(Database::from_reader(&map[..], length)?.into_memberships());
        }
        sections.check_index(index)?;
        if Sha256::digest(members)[..] != sections.memberships {
            return Err(Error::Invalid(
                "KENRICH membership checksum or length mismatch".into(),
            ));
        }
        let decoded: DatabasePayload = serde_json::from_slice(index)?;
        decoded.check_cardinalities(sections.memberships_len)?;
        let map = Arc::new(map);
        let mut offset = HEADER_LEN as usize + sections.index_len as usize;
        let mut sets = Vec::with_capacity(decoded.sets.len());
        for set in decoded.sets {
            let members = Memberships(MemberStorage::Mapped {
                file: Arc::clone(&map),
                offset,
                count: set.count,
            });
            offset += set.count * size_of::<GeneId>();
            sets.push(GeneSet {
                id: set.id,
                collection: set.collection,
                name: set.name,
                description: set.description,
                members,
            });
        }
        Self::from_parts(
            decoded.metadata,
            decoded.genes,
            decoded.aliases,
            sets,
            decoded.ontology,
        )
    }
}

impl<M: AsRef<[GeneId]>> Database<M> {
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
                    count: set.members.as_ref().len(),
                })
                .collect(),
            ontology: &self.ontology,
        };
        let mut payload = BoundedPayload(Vec::new());
        serde_json::to_writer(&mut payload, &index)?;
        let BoundedPayload(mut payload) = payload;
        // JSON permits trailing whitespace. Align the membership section within
        // the existing v1 layout without introducing another format version.
        let aligned_len = payload.len().next_multiple_of(align_of::<GeneId>());
        payload.resize(aligned_len, b' ');
        let memberships_len = self
            .sets
            .iter()
            .try_fold(0_u64, |total, set| {
                total.checked_add((set.members.as_ref().len() as u64).checked_mul(4)?)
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
            for chunk in set.members.as_ref().chunks(4096) {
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
