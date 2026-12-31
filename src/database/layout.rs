//! The little-endian KENRICH snapshot directory and its section storage.

use std::{
    fmt,
    fs::File,
    io::{Read, Seek, SeekFrom, Write},
    ops::Range,
    sync::Arc,
};

use memmap2::{Mmap, MmapOptions};
use sha2::{Digest, Sha256};

use super::{invalid, reserve};

pub(super) const MAGIC: &[u8; 8] = b"KENRCH02";
pub(super) const VERSION: u32 = 2;
pub(super) fn hex(bytes: &[u8]) -> String {
    use std::fmt::Write as _;
    let mut result = String::with_capacity(bytes.len() * 2);
    for byte in bytes {
        write!(result, "{byte:02x}").expect("string formatting is infallible");
    }
    result
}

const HEADER: usize = 128;
const DESCRIPTOR: usize = 64;
const ALIGN: u64 = 64;
pub(super) const LIMIT: u64 = 1024 * 1024 * 1024;
pub(super) const GRAPH_LIMIT: u64 = 64 * 1024 * 1024;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    Summary,
    StringOffsets,
    Strings,
    Genes,
    Terms,
    AliasRecords,
    AliasTargets,
    ForwardOffsets,
    ForwardKeys,
    ReverseOffsets,
    ReverseKeys,
    BitmapSlots,
    BitmapWords,
    Ontology,
}

impl Kind {
    pub(super) const ALL: [Self; 14] = [
        Self::Summary,
        Self::StringOffsets,
        Self::Strings,
        Self::Genes,
        Self::Terms,
        Self::AliasRecords,
        Self::AliasTargets,
        Self::ForwardOffsets,
        Self::ForwardKeys,
        Self::ReverseOffsets,
        Self::ReverseKeys,
        Self::BitmapSlots,
        Self::BitmapWords,
        Self::Ontology,
    ];
    pub(super) fn width(self) -> u16 {
        match self {
            Self::Summary | Self::Strings | Self::Ontology => 1,
            Self::Genes
            | Self::AliasTargets
            | Self::ForwardKeys
            | Self::ReverseKeys
            | Self::BitmapSlots => 4,
            Self::StringOffsets
            | Self::ForwardOffsets
            | Self::ReverseOffsets
            | Self::BitmapWords => 8,
            Self::Terms => 20,
            Self::AliasRecords => 24,
        }
    }
    pub(super) fn name(self) -> &'static str {
        match self {
            Self::Summary => "summary",
            Self::StringOffsets => "string_offsets",
            Self::Strings => "strings",
            Self::Genes => "genes",
            Self::Terms => "terms",
            Self::AliasRecords => "alias_records",
            Self::AliasTargets => "alias_targets",
            Self::ForwardOffsets => "forward_offsets",
            Self::ForwardKeys => "forward_keys",
            Self::ReverseOffsets => "reverse_offsets",
            Self::ReverseKeys => "reverse_keys",
            Self::BitmapSlots => "bitmap_slots",
            Self::BitmapWords => "bitmap_words",
            Self::Ontology => "ontology",
        }
    }
    pub(super) fn byte_limit(self) -> u64 {
        match self {
            Self::Summary => 4 * 1024 * 1024,
            Self::Strings => 256 * 1024 * 1024,
            Self::BitmapWords => super::index::BITMAP_LIMIT,
            Self::Ontology => GRAPH_LIMIT,
            _ => LIMIT,
        }
    }
}

pub(super) const PREFIX: usize = HEADER + Kind::ALL.len() * DESCRIPTOR;

pub(super) fn u32_at(bytes: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap())
}

pub(super) fn u64_at(bytes: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap())
}

pub(super) fn u32_into(bytes: &mut [u8], at: usize, n: u32) {
    bytes[at..at + 4].copy_from_slice(&n.to_le_bytes());
}

fn u64_into(bytes: &mut [u8], at: usize, n: u64) {
    bytes[at..at + 8].copy_from_slice(&n.to_le_bytes());
}

fn aligned_position(end: u64) -> crate::Result<u64> {
    end.checked_next_multiple_of(ALIGN)
        .ok_or_else(|| invalid("section alignment overflows"))
}

#[derive(Clone, Debug, Default)]
pub(super) struct Descriptor {
    pub(super) start: u64,
    pub(super) length: u64,
    pub(super) count: u64,
    digest: [u8; 32],
}

impl Descriptor {
    fn encode(&self, kind: Kind, record: &mut [u8]) {
        record[..2].copy_from_slice(&((kind as u16) + 1).to_le_bytes());
        record[2..4].copy_from_slice(&kind.width().to_le_bytes());
        u32_into(record, 4, ALIGN as u32);
        u64_into(record, 8, self.start);
        u64_into(record, 16, self.length);
        u64_into(record, 24, self.count);
        record[32..64].copy_from_slice(&self.digest);
    }

    fn decode(kind: Kind, record: &[u8], end: u64, total: u64) -> crate::Result<Self> {
        let section = Self {
            start: u64_at(record, 8),
            length: u64_at(record, 16),
            count: u64_at(record, 24),
            digest: record[32..64].try_into().unwrap(),
        };
        if record[..2] != ((kind as u16) + 1).to_le_bytes()
            || record[2..4] != kind.width().to_le_bytes()
            || u32_at(record, 4) != ALIGN as u32
            || section.start != aligned_position(end)?
            || section.count.checked_mul(u64::from(kind.width())) != Some(section.length)
            || section.length > kind.byte_limit()
            || section
                .start
                .checked_add(section.length)
                .is_none_or(|end| end > total)
        {
            return Err(invalid(format!("invalid {} descriptor", kind.name())));
        }
        Ok(section)
    }

    fn range(&self) -> Range<usize> {
        self.start as usize..(self.start + self.length) as usize
    }

    fn verify(&self, bytes: &[u8], kind: Kind) -> crate::Result<()> {
        if Sha256::digest(bytes)[..] != self.digest {
            return Err(invalid(format!("{} checksum mismatch", kind.name())));
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub(super) struct Directory {
    pub(super) file_length: u64,
    pub(super) genes: u32,
    pub(super) terms: u32,
    pub(super) aliases: u32,
    pub(super) strings: u32,
    pub(super) edges: u64,
    pub(super) taxon: u32,
    pub(super) graph_terms: u32,
    pub(super) graph: bool,
    pub(super) sections: [Descriptor; Kind::ALL.len()],
    pub(super) identity: [u8; 32],
}

fn signature(prefix: &[u8; PREFIX]) -> [u8; 32] {
    let mut h = Sha256::new();
    h.update(&prefix[..64]);
    h.update(&prefix[HEADER..]);
    h.finalize().into()
}

impl Directory {
    pub(super) fn read(reader: &mut impl Read, length: u64) -> crate::Result<(Self, [u8; PREFIX])> {
        let mut prefix = [0; PREFIX];
        reader.read_exact(&mut prefix[..8])?;
        if &prefix[..8] != MAGIC {
            return Err(invalid(
                "unsupported layout. Rebuild from the original resources",
            ));
        }
        if !(PREFIX as u64..=LIMIT).contains(&length) || length > isize::MAX as u64 {
            return Err(invalid("invalid file length"));
        }
        reader.read_exact(&mut prefix[8..])?;
        let identity = signature(&prefix);
        let flags = u32_at(&prefix, 52);
        if u32_at(&prefix, 8) != PREFIX as u32
            || u32_at(&prefix, 12) != Kind::ALL.len() as u32
            || length != u64_at(&prefix, 16)
            || flags > 1
            || u32_at(&prefix, 60) != 0
            || prefix[64..96] != identity
            || prefix[96..HEADER].iter().any(|&x| x != 0)
        {
            return Err(invalid("invalid structural header or directory checksum"));
        }
        let mut sections: [Descriptor; Kind::ALL.len()] = Default::default();
        let mut end = PREFIX as u64;
        for (slot, kind) in sections.iter_mut().zip(Kind::ALL) {
            let descriptor_start = HEADER + kind as usize * DESCRIPTOR;
            *slot = Descriptor::decode(
                kind,
                &prefix[descriptor_start..descriptor_start + DESCRIPTOR],
                end,
                length,
            )?;
            end = slot.start + slot.length;
        }
        let directory = Self {
            file_length: length,
            genes: u32_at(&prefix, 24),
            terms: u32_at(&prefix, 28),
            aliases: u32_at(&prefix, 32),
            strings: u32_at(&prefix, 36),
            edges: u64_at(&prefix, 40),
            taxon: u32_at(&prefix, 48),
            graph_terms: u32_at(&prefix, 56),
            graph: flags == 1,
            sections,
            identity,
        };
        if end != length {
            return Err(invalid("trailing bytes"));
        }
        directory.validate_counts()?;
        Ok((directory, prefix))
    }

    fn validate_counts(&self) -> crate::Result<()> {
        for (kind, expected) in [
            (Kind::StringOffsets, u64::from(self.strings) + 1),
            (Kind::Genes, u64::from(self.genes)),
            (Kind::Terms, u64::from(self.terms)),
            (Kind::AliasRecords, u64::from(self.aliases)),
            (Kind::ForwardOffsets, u64::from(self.terms) + 1),
            (Kind::ForwardKeys, self.edges),
            (Kind::ReverseOffsets, u64::from(self.genes) + 1),
            (Kind::ReverseKeys, self.edges),
            (Kind::BitmapSlots, u64::from(self.terms)),
        ] {
            if self.section(kind).count != expected {
                return Err(invalid(format!(
                    "{} count disagrees with structural header",
                    kind.name()
                )));
            }
        }
        let words = u64::from(self.genes).div_ceil(64);
        let masks = self.section(Kind::BitmapWords).count;
        if self.taxon == 0
            || self.edges > u64::from(self.genes) * u64::from(self.terms)
            || self.graph != (self.section(Kind::Ontology).length > 0)
            || !self.graph && self.graph_terms != 0
            || if words == 0 {
                masks != 0
            } else {
                !masks.is_multiple_of(words) || masks / words > u64::from(self.terms)
            }
        {
            return Err(invalid("invalid structural counts"));
        }
        Ok(())
    }

    pub(super) fn section(&self, kind: Kind) -> &Descriptor {
        &self.sections[kind as usize]
    }

    pub(super) fn write(&self, writer: &mut impl Write) -> crate::Result<()> {
        let mut prefix = [0; PREFIX];
        prefix[..8].copy_from_slice(MAGIC);
        u32_into(&mut prefix, 8, PREFIX as u32);
        u32_into(&mut prefix, 12, Kind::ALL.len() as u32);
        u64_into(&mut prefix, 16, self.file_length);
        u32_into(&mut prefix, 24, self.genes);
        u32_into(&mut prefix, 28, self.terms);
        u32_into(&mut prefix, 32, self.aliases);
        u32_into(&mut prefix, 36, self.strings);
        u64_into(&mut prefix, 40, self.edges);
        u32_into(&mut prefix, 48, self.taxon);
        u32_into(&mut prefix, 52, u32::from(self.graph));
        u32_into(&mut prefix, 56, self.graph_terms);
        for kind in Kind::ALL {
            let at = HEADER + kind as usize * DESCRIPTOR;
            self.section(kind)
                .encode(kind, &mut prefix[at..at + DESCRIPTOR]);
        }
        let digest = signature(&prefix);
        prefix[64..96].copy_from_slice(&digest);
        self.validate_counts()?;
        writer.write_all(&prefix)?;
        Ok(())
    }
}

pub(super) fn check_padding(bytes: &[u8]) -> crate::Result<()> {
    if bytes.iter().any(|&byte| byte != 0) {
        return Err(invalid("nonzero section padding"));
    }
    Ok(())
}

pub(super) struct SectionWriter<'a, W> {
    writer: &'a mut W,
    hash: Sha256,
    length: u64,
    limit: u64,
}

impl<W: Write> Write for SectionWriter<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if bytes.len() as u64 > self.limit - self.length {
            return Err(std::io::Error::other(
                "KENRICH section exceeds the byte limit",
            ));
        }
        let written = self.writer.write(bytes)?;
        self.hash.update(&bytes[..written]);
        self.length += written as u64;
        Ok(written)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.writer.flush()
    }
}

pub(super) fn write_section<W: Write>(
    writer: &mut W,
    kind: Kind,
    end: &mut u64,
    encode: impl FnOnce(&mut SectionWriter<'_, W>) -> crate::Result<()>,
) -> crate::Result<Descriptor> {
    let start = aligned_position(*end)?;
    writer.write_all(&[0; ALIGN as usize][..(start - *end) as usize])?;
    let mut section = SectionWriter {
        writer,
        hash: Sha256::new(),
        length: 0,
        limit: (LIMIT - start).min(kind.byte_limit()),
    };
    encode(&mut section)?;
    if !section.length.is_multiple_of(u64::from(kind.width())) {
        return Err(invalid("writer produced a partial section record"));
    }
    *end = start + section.length;
    Ok(Descriptor {
        start,
        length: section.length,
        count: section.length / u64::from(kind.width()),
        digest: section.hash.finalize().into(),
    })
}

#[derive(Debug)]
enum Backing {
    Owned(Vec<u64>),
    Mapping {
        owner: Arc<Mmap>,
        bytes: Range<usize>,
    },
}

pub(super) struct Region {
    backing: Backing,
    len: usize,
}

impl fmt::Debug for Region {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        out.debug_struct("Region")
            .field("len", &self.len)
            .field("mapped", &self.is_mapped())
            .finish()
    }
}

impl Region {
    pub(super) fn read(reader: &mut impl Read, len: usize) -> crate::Result<Self> {
        let words = len.div_ceil(8);
        let mut data = reserve(words)?;
        data.resize(words, 0_u64);
        // SAFETY: the initialized u64 allocation can hold any byte representation.
        // The mutable borrow is exclusive and the file writes only within len.
        let raw = unsafe { std::slice::from_raw_parts_mut(data.as_mut_ptr().cast(), len) };
        reader.read_exact(raw)?;
        Ok(Self {
            backing: Backing::Owned(data),
            len,
        })
    }

    pub(super) fn bytes(&self) -> &[u8] {
        match &self.backing {
            Backing::Mapping { owner, bytes } => &owner[bytes.clone()],
            Backing::Owned(words) => {
                // SAFETY: the initialized word storage has at least len bytes.
                unsafe { std::slice::from_raw_parts(words.as_ptr().cast(), self.len) }
            }
        }
    }

    pub(super) fn is_mapped(&self) -> bool {
        matches!(self.backing, Backing::Mapping { .. })
    }

    pub(super) fn owned_capacity(&self) -> usize {
        match &self.backing {
            Backing::Owned(words) => words.capacity() * 8,
            Backing::Mapping { .. } => 0,
        }
    }

    fn from_map(owner: &Arc<Mmap>, descriptor: &Descriptor) -> Self {
        Self {
            backing: Backing::Mapping {
                owner: Arc::clone(owner),
                bytes: descriptor.range(),
            },
            len: descriptor.length as usize,
        }
    }
}

pub(super) type Sections = [Option<Arc<Region>>; Kind::ALL.len()];

pub(super) fn required(sections: &Sections, kind: Kind) -> &Arc<Region> {
    sections[kind as usize]
        .as_ref()
        .expect("required section was loaded")
}

fn read_selected(
    reader: &mut (impl Read + Seek),
    directory: &Directory,
    plan: &[Kind],
) -> crate::Result<Sections> {
    let mut sections: Sections = Default::default();
    for &kind in plan {
        let descriptor = directory.section(kind);
        reader.seek(SeekFrom::Start(descriptor.start))?;
        let section = Region::read(reader, descriptor.length as usize)?;
        descriptor.verify(section.bytes(), kind)?;
        sections[kind as usize] = Some(Arc::new(section));
    }
    Ok(sections)
}

pub(super) fn read_all(
    reader: &mut impl Read,
    dir: &Directory,
    prefix: &[u8],
) -> crate::Result<(Sections, String)> {
    let mut sections: Sections = Default::default();
    let mut hash = Sha256::new();
    hash.update(prefix);
    let mut end = PREFIX as u64;
    for kind in Kind::ALL {
        let descriptor = dir.section(kind);
        let mut padding = [0; ALIGN as usize];
        let padding = &mut padding[..(descriptor.start - end) as usize];
        reader.read_exact(padding)?;
        check_padding(padding)?;
        hash.update(padding);
        let section = Region::read(reader, descriptor.length as usize)?;
        descriptor.verify(section.bytes(), kind)?;
        hash.update(section.bytes());
        sections[kind as usize] = Some(Arc::new(section));
        end = descriptor.start + descriptor.length;
    }
    if reader.read(&mut [0])? != 0 {
        return Err(invalid("trailing bytes"));
    }
    Ok((sections, hex(&hash.finalize())))
}

pub(super) fn map_sections(
    map: Mmap,
    directory: &Directory,
    prefix: &[u8],
    plan: Option<&[Kind]>,
) -> crate::Result<(Sections, Option<String>)> {
    let map = Arc::new(map);
    if map.len() != directory.file_length as usize || map.get(..PREFIX) != Some(prefix) {
        return Err(invalid("mapped file changed while opening"));
    }
    let mut sections: Sections = Default::default();
    let mut hash = Sha256::new();
    let mut end = PREFIX;
    if plan.is_none() {
        hash.update(prefix);
    }
    for &kind in plan.unwrap_or(&Kind::ALL) {
        let descriptor = directory.section(kind);
        let section = Region::from_map(&map, descriptor);
        descriptor.verify(section.bytes(), kind)?;
        if plan.is_none() {
            let padding = &map[end..descriptor.start as usize];
            check_padding(padding)?;
            hash.update(padding);
            hash.update(section.bytes());
            end = (descriptor.start + descriptor.length) as usize;
        }
        sections[kind as usize] = Some(Arc::new(section));
    }
    Ok((sections, plan.is_none().then(|| hex(&hash.finalize()))))
}

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Access {
    pub(super) mapped_bytes: usize,
    pub(super) fallback: Option<&'static str>,
}

pub(super) fn open(
    path: &std::path::Path,
    mode: &str,
    plan: Option<&[Kind]>,
    limit: usize,
) -> crate::Result<(Directory, Sections, Option<String>, Access)> {
    if !matches!(mode, "owned" | "auto" | "mapped") {
        return Err(invalid("database access must be auto, owned or mapped"));
    }
    let mut file = File::open(path)?;
    let metadata = file.metadata()?;
    if !metadata.is_file() {
        return Err(invalid("expected a regular snapshot file"));
    }
    let (directory, prefix) = Directory::read(&mut file, metadata.len())?;
    let mut access = Access::default();
    if mode != "owned" {
        // map_if_safe verifies kernel-backed immutability and extent. Restrict
        // the mapping to the validated extent, including if the file grows.
        match MmapOptions::new()
            .len(directory.file_length as usize)
            .map_if_safe(&file)
        {
            Ok(mapping) => {
                if file.metadata()?.len() != directory.file_length {
                    return Err(invalid("mapped file length changed while opening"));
                }
                preflight(&directory, plan, true, limit)?;
                access.mapped_bytes = mapping.len();
                let (sections, digest) = map_sections(mapping, &directory, &prefix, plan)?;
                return Ok((directory, sections, digest, access));
            }
            Err(error) if error.not_supported() || error.not_safe() => {
                let reason = if error.not_supported() {
                    "safe mapping is unavailable on this platform"
                } else {
                    "safe mapping requires kernel-backed file immutability"
                };
                if mode == "mapped" {
                    return Err(invalid(reason));
                }
                access.fallback = Some(reason);
            }
            Err(error) => return Err(std::io::Error::from(error).into()),
        }
    }
    preflight(&directory, plan, false, limit)?;
    let (sections, digest) = match plan {
        Some(plan) => (read_selected(&mut file, &directory, plan)?, None),
        None => {
            let (sections, hash) = read_all(&mut file, &directory, &prefix)?;
            (sections, Some(hash))
        }
    };
    Ok((directory, sections, digest, access))
}

pub(super) fn preflight(
    dir: &Directory,
    plan: Option<&[Kind]>,
    mapped: bool,
    limit: usize,
) -> crate::Result<()> {
    let kinds = plan.unwrap_or(&Kind::ALL);
    let owns_numeric_words = !cfg!(target_endian = "little");
    let mut bytes = 4096_usize;
    for &kind in kinds {
        let section = dir.section(kind);
        let len = section.length as usize;
        if !mapped || owns_numeric_words {
            bytes = bytes.saturating_add(len.next_multiple_of(8));
        }
        let element_size = match kind {
            Kind::Strings => size_of::<super::SnapshotText>(),
            Kind::Genes => size_of::<super::SnapshotText>(),
            Kind::Terms => size_of::<super::GeneSet>(),
            Kind::AliasRecords => size_of::<super::Alias>(),
            Kind::ReverseOffsets => size_of::<u64>(),
            _ => 0,
        };
        let decoded_count = if kind == Kind::Strings {
            dir.strings as usize
        } else {
            section.count as usize
        };
        bytes = bytes.saturating_add(decoded_count.saturating_mul(element_size));
        if kind == Kind::Ontology {
            bytes = bytes.saturating_add(len.saturating_mul(8));
        }
        if kind == Kind::Summary {
            // Bound metadata text and record allocation separately from section bytes.
            bytes = bytes.saturating_add(len.saturating_mul(8));
        }
    }
    if bytes > limit {
        return Err(invalid(format!(
            "snapshot open needs at least {bytes} managed bytes by the preflight estimate, limit {limit}. Raise the memory limit or safely map a sealed snapshot"
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;

    #[test]
    fn summary_plan_reads_only_header_and_selected_payload() {
        let mut dir = Directory {
            file_length: 0,
            genes: 0,
            terms: 0,
            aliases: 0,
            strings: 0,
            edges: 0,
            taxon: 1,
            graph_terms: 0,
            graph: false,
            sections: Default::default(),
            identity: [0; 32],
        };
        let mut writer = Cursor::new(vec![0; PREFIX]);
        writer.set_position(PREFIX as u64);
        let mut end = PREFIX as u64;
        for kind in Kind::ALL {
            dir.sections[kind as usize] = write_section(&mut writer, kind, &mut end, |out| {
                match kind {
                    Kind::Summary => out.write_all(b"{}")?,
                    Kind::StringOffsets | Kind::ForwardOffsets | Kind::ReverseOffsets => {
                        out.write_all(&0_u64.to_le_bytes())?
                    }
                    _ => (),
                }
                Ok(())
            })
            .unwrap();
        }
        dir.file_length = end;
        writer.set_position(0);
        dir.write(&mut writer).unwrap();

        struct Meter {
            inner: Cursor<Vec<u8>>,
            bytes: usize,
        }
        impl Read for Meter {
            fn read(&mut self, target: &mut [u8]) -> std::io::Result<usize> {
                let n = self.inner.read(target)?;
                self.bytes += n;
                Ok(n)
            }
        }
        impl Seek for Meter {
            fn seek(&mut self, at: SeekFrom) -> std::io::Result<u64> {
                self.inner.seek(at)
            }
        }
        writer.set_position(0);
        let mut input = Meter {
            inner: writer,
            bytes: 0,
        };
        let (verified, _) = Directory::read(&mut input, end).unwrap();
        let summary = read_selected(&mut input, &verified, &[Kind::Summary]).unwrap();
        assert_eq!(required(&summary, Kind::Summary).bytes(), b"{}");
        assert_eq!(input.bytes, PREFIX + 2);
        assert_eq!(summary.iter().flatten().count(), 1);
    }
}
