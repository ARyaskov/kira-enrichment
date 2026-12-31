//! Snapshot validation and incremental publication.

use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

use super::{
    index::check_offsets,
    layout::{Directory, PREFIX, Sections, required, u32_at, u64_at, write_section},
    *,
};

fn text(sections: &Sections, count: u32) -> Result<Vec<SnapshotText>> {
    let region = required(sections, Kind::Strings);
    let offsets = required(sections, Kind::StringOffsets);
    let offsets = Words::<u64>::from_region(offsets, 0..offsets.bytes().len())?;
    check_offsets(offsets.as_slice(), region.bytes().len() as u64)?;
    let whole = std::str::from_utf8(region.bytes()).map_err(|_| invalid("invalid string UTF-8"))?;
    let mut strings: Vec<SnapshotText> = reserve(count as usize)?;
    for span in offsets.as_slice().windows(2) {
        let start = span[0] as usize;
        let end = span[1] as usize;
        if !whole.is_char_boundary(start) || !whole.is_char_boundary(end) {
            return Err(invalid("string offset splits a UTF-8 character"));
        }
        if let Some(previous) = strings.last()
            && previous.as_str() >= &whole[start..end]
        {
            return Err(invalid("invalid string table order"));
        }
        strings.push(SnapshotText(TextStorage::Packed {
            section: Arc::clone(region),
            start: start as u32,
            end: end as u32,
        }));
    }
    Ok(strings)
}

fn str_ref(strings: &[SnapshotText], key: u32) -> Result<SnapshotText> {
    strings
        .get(key as usize)
        .cloned()
        .ok_or_else(|| invalid("invalid string reference"))
}

fn gene_refs(
    sections: &Sections,
    strings: &[SnapshotText],
    count: u32,
) -> Result<Vec<SnapshotText>> {
    let mut genes = reserve(count as usize)?;
    if let Some(region) = &sections[Kind::Genes as usize] {
        for word in region.bytes().as_chunks::<4>().0 {
            let gene = str_ref(strings, u32::from_le_bytes(*word))?;
            if !valid_label(&gene) || genes.last().is_some_and(|previous| previous >= &gene) {
                return Err(invalid("invalid canonical gene dictionary"));
            }
            genes.push(gene);
        }
    }
    Ok(genes)
}

fn members(region: &Arc<Region>, start: u64, end: u64, genes: u32) -> Result<Memberships> {
    if start > end || end > region.bytes().len() as u64 / 4 {
        return Err(invalid("invalid membership extent"));
    }
    let data = Words::<u32>::from_region(region, start as usize * 4..end as usize * 4)?;
    if !sorted_unique(data.as_slice()) || data.as_slice().last().is_some_and(|&id| id >= genes) {
        return Err(invalid("invalid membership keys"));
    }
    Ok(Memberships(data))
}

fn alias_refs(
    dir: &Directory,
    sections: &Sections,
    summary: &Summary,
    strings: &[SnapshotText],
) -> Result<Vec<Alias>> {
    let Some(records) = &sections[Kind::AliasRecords as usize] else {
        return Ok(Vec::new());
    };
    let targets = required(sections, Kind::AliasTargets);
    let mut aliases = reserve(dir.aliases as usize)?;
    let mut offset = 0;
    for row in records.bytes().as_chunks::<24>().0 {
        let namespace = str_ref(strings, u32_at(row, 0))?;
        let identifier = str_ref(strings, u32_at(row, 4))?;
        let start = u64_at(row, 8);
        let end = u64_at(row, 16);
        if start != offset
            || end <= start
            || namespace == summary.species.canonical_namespace
            || !valid_label(&namespace)
            || !valid_label(&identifier)
        {
            return Err(invalid("invalid alias namespace, identifier or extent"));
        }
        let alias = Alias {
            namespace,
            identifier,
            targets: members(targets, start, end, dir.genes)?,
        };
        if aliases
            .last()
            .is_some_and(|p: &Alias| p.key() >= alias.key())
        {
            return Err(invalid("invalid alias order"));
        }
        aliases.push(alias);
        offset = end;
    }
    if offset * 4 != targets.bytes().len() as u64 {
        return Err(invalid("unreferenced alias targets"));
    }
    Ok(aliases)
}

fn term_refs(
    dir: &Directory,
    sections: &Sections,
    summary: &Summary,
    strings: &[SnapshotText],
) -> Result<Vec<GeneSet>> {
    let Some(terms) = &sections[Kind::Terms as usize] else {
        return Ok(Vec::new());
    };
    let mut expected = summary.collections.iter().peekable();
    let mut collection_remaining = 0;
    let mut sets = reserve(dir.terms as usize)?;
    let mut remaining_edges = dir.edges;
    let mut offsets = None;
    let keys = &sections[Kind::ForwardKeys as usize];
    if keys.is_some() {
        let region = required(sections, Kind::ForwardOffsets);
        let values = Words::<u64>::from_region(region, 0..region.bytes().len())?;
        check_offsets(values.as_slice(), dir.edges)?;
        offsets = Some(values);
    }
    for (ordinal, row) in terms.bytes().as_chunks::<20>().0.iter().enumerate() {
        let collection = str_ref(strings, u32_at(row, 0))?;
        let id = str_ref(strings, u32_at(row, 4))?;
        let name = str_ref(strings, u32_at(row, 8))?;
        let description = str_ref(strings, u32_at(row, 12))?;
        let count = u32_at(row, 16);
        if collection_remaining == 0 {
            collection_remaining = expected.peek().map_or(0, |(_, n)| **n);
        }
        if count > dir.genes
            || !valid_label(&id)
            || collection_remaining == 0
            || expected
                .peek()
                .is_none_or(|(key, _)| collection.as_str() != *key)
            || sets
                .last()
                .is_some_and(|s: &GeneSet| s.key() >= (collection.as_str(), id.as_str()))
        {
            return Err(invalid(
                "invalid term order, collection range or cardinality",
            ));
        }
        collection_remaining -= 1;
        if collection_remaining == 0 {
            expected.next();
        }
        remaining_edges = remaining_edges
            .checked_sub(u64::from(count))
            .ok_or_else(|| invalid("term cardinalities exceed incidence count"))?;
        let members = if let Some((offsets, keys)) = offsets.as_ref().zip(keys.as_ref()) {
            let offset = offsets.as_slice();
            let start = offset[ordinal];
            let end = offset[ordinal + 1];
            if end - start != u64::from(count) {
                return Err(invalid("term cardinality disagrees with forward offsets"));
            }
            members(keys, start, end, dir.genes)?
        } else {
            Memberships(Words::Owned(Vec::new()))
        };
        sets.push(GeneSet {
            collection,
            id,
            name,
            description,
            members,
            original_size: count as usize,
        });
    }
    if remaining_edges != 0 || collection_remaining != 0 || expected.next().is_some() {
        return Err(invalid(
            "term ranges or cardinalities disagree with directory",
        ));
    }
    Ok(sets)
}

pub(super) fn decode(
    dir: &Directory,
    sections: &Sections,
    digest: Option<String>,
    access: Access,
) -> Result<(Shared, Arc<Vec<GeneSet>>)> {
    let bytes = required(sections, Kind::Summary).bytes();
    let summary: Summary = serde_json::from_slice(bytes)?;
    summary.validate(dir.genes as usize, dir.terms as usize)?;
    if summary.species.taxonomy_id != dir.taxon || serde_json::to_vec(&summary)? != bytes {
        return Err(invalid(
            "summary is noncanonical or disagrees with structural header",
        ));
    }
    let has_strings = sections[Kind::Strings as usize].is_some();
    let strings = if has_strings {
        text(sections, dir.strings)?
    } else {
        Vec::new()
    };
    let genes = if sections[Kind::Genes as usize].is_some() {
        gene_refs(sections, &strings, dir.genes)?
    } else {
        Vec::new()
    };
    let aliases = alias_refs(dir, sections, &summary, &strings)?;
    let sets = term_refs(dir, sections, &summary, &strings)?;
    let graph = match (dir.graph, &sections[Kind::Ontology as usize]) {
        (false, _) => Graph::Missing,
        (true, Some(section)) => Graph::Encoded {
            section: Arc::clone(section),
            count: dir.graph_terms,
            result: OnceLock::new(),
        },
        (true, None) => Graph::Unavailable,
    };
    let numeric_bytes = sections
        .iter()
        .flatten()
        .map(|region| region.owned_capacity())
        .sum();
    let resident_bytes = record_bytes(&sets, &genes, &aliases).saturating_add(numeric_bytes);
    let metadata = DatabaseMetadata {
        format_version: VERSION,
        species: summary.species,
        gene_count: dir.genes as usize,
        collections: summary.collections,
        resources: summary.resources,
        ontology_terms: dir.graph_terms as usize,
        incidence_count: dir.edges,
        file_bytes: Some(dir.file_length),
        snapshot_id: Some(dir.identity.iter().map(|b| format!("{b:02x}")).collect()),
        section_bytes: Kind::ALL
            .iter()
            .map(|k| (k.name().to_owned(), dir.section(*k).length))
            .collect(),
    };
    let shared = Shared {
        metadata,
        genes: Arc::new(genes),
        aliases: Arc::new(aliases),
        graph: Arc::new(graph),
        access,
        file_sha256: digest,
        resident_bytes,
    };
    Ok((shared, Arc::new(sets)))
}

pub(super) fn decode_full(
    dir: &Directory,
    sections: &Sections,
    digest: Option<String>,
    access: Access,
) -> Result<Database> {
    let (mut shared, sets) = decode(dir, sections, digest, access)?;
    let index = Index::load(dir, sections, &sets)?;
    shared.resident_bytes = shared.resident_bytes.saturating_add(index.capacity_bytes());
    Ok(Database {
        shared: Arc::new(shared),
        sets,
        index: Arc::new(index),
    })
}

struct Temporary(PathBuf);

impl Temporary {
    fn new(dest: &Path) -> Result<(Self, File)> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        for _ in 0..128 {
            let name = dest.with_file_name(format!(
                ".kenrich-{}-{}.tmp",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            let mut options = OpenOptions::new();
            options.write(true).create_new(true);
            #[cfg(unix)]
            {
                use std::os::unix::fs::OpenOptionsExt;
                options.mode(0o600);
            }
            match options.open(&name) {
                Ok(handle) => return Ok((Self(name), handle)),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(error) => return Err(error.into()),
            }
        }
        Err(invalid("could not reserve a temporary file"))
    }
}

impl Drop for Temporary {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

fn u32_count(n: usize) -> Result<u32> {
    u32::try_from(n).map_err(|_| invalid("record count exceeds u32"))
}

fn write_words<const WIDTH: usize, T: Copy>(
    writer: &mut impl Write,
    values: &[T],
    to_bytes: impl Fn(T) -> [u8; WIDTH],
) -> Result<()> {
    let mut buffer = [0_u8; 8192];
    for chunk in values.chunks(buffer.len() / WIDTH) {
        for (i, value) in chunk.iter().enumerate() {
            buffer[i * WIDTH..(i + 1) * WIDTH].copy_from_slice(&to_bytes(*value));
        }
        writer.write_all(&buffer[..chunk.len() * WIDTH])?;
    }
    Ok(())
}

fn summarize<M>(db: &Database<M>) -> Summary {
    let metadata = &db.shared.metadata;
    Summary {
        species: metadata.species.clone(),
        collections: metadata.collections.clone(),
        resources: metadata.resources.clone(),
    }
}

pub(super) fn save<M: AsRef<[GeneId]>>(db: &Database<M>, dest: &Path) -> Result<()> {
    let graph = db.ontology()?;
    let mut strings = BTreeSet::new();
    strings.extend(db.genes().iter().map(SnapshotText::as_str));
    for set in db.sets() {
        strings.extend([
            set.collection.as_str(),
            set.id.as_str(),
            set.name.as_str(),
            set.description.as_str(),
        ]);
    }
    for alias in db.shared.aliases.iter() {
        strings.extend([alias.namespace.as_str(), alias.identifier.as_str()]);
    }
    let mut values = reserve(strings.len())?;
    values.extend(strings);
    let string_ref = |s: &str| {
        u32_count(
            values
                .binary_search(&s)
                .expect("registered snapshot string"),
        )
    };
    let text_bytes = values
        .iter()
        .try_fold(0_u64, |sum, s| sum.checked_add(s.len() as u64))
        .filter(|&n| n <= Kind::Strings.byte_limit())
        .ok_or_else(|| invalid("string table exceeds the byte limit"))?;
    let metadata = &db.shared.metadata;
    let summary = summarize(db);
    let mut dir = Directory {
        file_length: 0,
        genes: u32_count(db.gene_count())?,
        terms: u32_count(db.sets().len())?,
        aliases: u32_count(db.shared.aliases.len())?,
        strings: u32_count(values.len())?,
        edges: metadata.incidence_count,
        taxon: metadata.species.taxonomy_id,
        graph_terms: u32_count(metadata.ontology_terms)?,
        graph: graph.is_some(),
        sections: Default::default(),
        identity: [0; 32],
    };
    let alias_targets = db
        .shared
        .aliases
        .iter()
        .try_fold(0_u64, |n, a| n.checked_add(a.targets.len() as u64))
        .ok_or_else(|| invalid("alias target count overflow"))?;
    let known_lower_bound = [
        PREFIX as u64,
        text_bytes,
        (u64::from(dir.strings) + 1) * 8,
        u64::from(dir.genes) * 4,
        u64::from(dir.terms) * 20,
        u64::from(dir.aliases) * 24,
        alias_targets.saturating_mul(4),
        (u64::from(dir.terms) + 1) * 8,
        dir.edges.saturating_mul(8),
        (u64::from(dir.genes) + 1) * 8,
        u64::from(dir.terms) * 4,
        (db.index.words().len() as u64).saturating_mul(8),
    ]
    .into_iter()
    .fold(0_u64, u64::saturating_add);
    if known_lower_bound > layout::LIMIT {
        return Err(invalid("minimum encoded length exceeds the byte limit"));
    }
    let (temp, file) = Temporary::new(dest)?;
    let mut writer = BufWriter::with_capacity(64 * 1024, file);
    writer.write_all(&[0; PREFIX])?;
    let mut end = PREFIX as u64;
    for kind in Kind::ALL {
        dir.sections[kind as usize] = write_section(&mut writer, kind, &mut end, |out| {
            match kind {
                Kind::Summary => serde_json::to_writer(out, &summary)?,
                Kind::StringOffsets => {
                    let mut offset = 0_u64;
                    out.write_all(&offset.to_le_bytes())?;
                    for value in &values {
                        offset += value.len() as u64;
                        out.write_all(&offset.to_le_bytes())?;
                    }
                }
                Kind::Strings => {
                    for value in &values {
                        out.write_all(value.as_bytes())?;
                    }
                }
                Kind::Genes => {
                    for gene in db.genes() {
                        out.write_all(&string_ref(gene)?.to_le_bytes())?;
                    }
                }
                Kind::Terms => {
                    for set in db.sets() {
                        for label in [&set.collection, &set.id, &set.name, &set.description] {
                            out.write_all(&string_ref(label)?.to_le_bytes())?;
                        }
                        out.write_all(&u32_count(set.members.as_ref().len())?.to_le_bytes())?;
                    }
                }
                Kind::AliasRecords => {
                    let mut offset = 0_u64;
                    for alias in db.shared.aliases.iter() {
                        out.write_all(&string_ref(&alias.namespace)?.to_le_bytes())?;
                        out.write_all(&string_ref(&alias.identifier)?.to_le_bytes())?;
                        out.write_all(&offset.to_le_bytes())?;
                        offset += alias.targets.len() as u64;
                        out.write_all(&offset.to_le_bytes())?;
                    }
                }
                Kind::AliasTargets => {
                    for alias in db.shared.aliases.iter() {
                        write_words(out, &alias.targets, u32::to_le_bytes)?;
                    }
                }
                Kind::ForwardOffsets => {
                    let mut offset = 0_u64;
                    out.write_all(&offset.to_le_bytes())?;
                    for set in db.sets() {
                        offset += set.members.as_ref().len() as u64;
                        out.write_all(&offset.to_le_bytes())?;
                    }
                }
                Kind::ForwardKeys => {
                    for set in db.sets() {
                        write_words(out, set.members.as_ref(), u32::to_le_bytes)?;
                    }
                }
                Kind::ReverseOffsets => write_words(out, db.index.offsets(), u64::to_le_bytes)?,
                Kind::ReverseKeys => write_words(out, db.index.keys(), u32::to_le_bytes)?,
                Kind::BitmapSlots => write_words(out, db.index.slots(), u32::to_le_bytes)?,
                Kind::BitmapWords => write_words(out, db.index.words(), u64::to_le_bytes)?,
                Kind::Ontology => {
                    if let Some(graph) = graph {
                        serde_json::to_writer(out, graph)?;
                    }
                }
            }
            Ok(())
        })?;
    }
    dir.file_length = end;
    writer.seek(SeekFrom::Start(0))?;
    dir.write(&mut writer)?;
    writer.flush()?;
    writer.get_ref().sync_all()?;
    drop(writer);
    fs::hard_link(&temp.0, dest)?;
    #[cfg(unix)]
    {
        let parent = dest
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        File::open(parent)?.sync_all()?;
    }
    Ok(())
}
