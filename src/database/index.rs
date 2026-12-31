//! Validated numerical slices and deterministic incidence indexes.

use std::{ops::Range, sync::Arc};

use super::{
    GeneSet, invalid,
    layout::{Directory, Kind, Region, Sections, required},
    reserve, sorted_unique,
};

pub(super) const BITMAP_LIMIT: u64 = 32 * 1024 * 1024;
const NO_BITMAP: u32 = u32::MAX;

/// A word array in native aligned storage or in a checked little-endian section.
#[derive(Clone, Debug)]
pub(super) enum Words<T> {
    Owned(Vec<T>),
    Section(Arc<Region>, Range<usize>),
}

macro_rules! words {
    ($word:ty, $width:literal) => {
        impl Words<$word> {
            pub(super) fn from_region(
                region: &Arc<Region>,
                bytes: Range<usize>,
            ) -> crate::Result<Self> {
                let source = region
                    .bytes()
                    .get(bytes.clone())
                    .ok_or_else(|| invalid("numeric section slice out of bounds"))?;
                if !source.len().is_multiple_of($width) {
                    return Err(invalid("invalid numeric section width"));
                }
                if cfg!(target_endian = "little")
                    && source.as_ptr().align_offset(align_of::<$word>()) == 0
                {
                    Ok(Self::Section(Arc::clone(region), bytes))
                } else {
                    let mut words = reserve(source.len() / $width)?;
                    words.extend(
                        source
                            .as_chunks::<$width>()
                            .0
                            .iter()
                            .map(|word| <$word>::from_le_bytes(*word)),
                    );
                    Ok(Self::Owned(words))
                }
            }

            pub(super) fn as_slice(&self) -> &[$word] {
                match self {
                    Self::Owned(words) => words,
                    Self::Section(region, range) => {
                        let bytes = &region.bytes()[range.clone()];
                        // SAFETY: construction checks bounds, element width,
                        // alignment and endianness. Every word pattern is valid.
                        // Region is immutable and lives at least as long as this view.
                        unsafe {
                            std::slice::from_raw_parts(bytes.as_ptr().cast(), bytes.len() / $width)
                        }
                    }
                }
            }

            pub(super) fn capacity_bytes(&self) -> usize {
                match self {
                    Self::Owned(words) => words.capacity().saturating_mul($width),
                    Self::Section(..) => 0,
                }
            }
        }
    };
}

words!(u32, 4);
words!(u64, 8);

impl Words<u32> {
    pub(super) fn is_mapped(&self) -> bool {
        matches!(self, Self::Section(region, _) if region.is_mapped())
    }
}

#[derive(Clone, Debug)]
pub(super) struct Index {
    offsets: Words<u64>,
    postings: Words<u32>,
    slots: Words<u32>,
    masks: Words<u64>,
    bitmap_width: usize,
}

fn zeros<T: Default + Clone>(len: usize) -> crate::Result<Vec<T>> {
    let mut v = reserve(len)?;
    v.resize(len, T::default());
    Ok(v)
}

fn slice_for_range<'a, T>(terms: &'a [T], i: usize, offsets: &[u64]) -> &'a [T] {
    &terms[offsets[i] as usize..offsets[i + 1] as usize]
}

pub(super) fn check_offsets(offsets: &[u64], end: u64) -> crate::Result<()> {
    if offsets.first().copied() != Some(0)
        || offsets.last().copied() != Some(end)
        || offsets.windows(2).any(|w| w[0] > w[1])
    {
        return Err(invalid("invalid offset table"));
    }
    Ok(())
}

fn dense_candidate(cardinality: usize, genes: usize) -> bool {
    // Four forward keys per bitmap word makes the mask at most half the
    // forward bytes. The floor avoids storing tiny masks by default.
    cardinality >= 512.max(genes.div_ceil(64) * 4)
}

impl Index {
    pub(super) fn build<M: AsRef<[u32]>>(genes: usize, sets: &[GeneSet<M>]) -> crate::Result<Self> {
        let offset_count = genes
            .checked_add(1)
            .ok_or_else(|| invalid("reverse offset overflow"))?;
        let mut degrees = zeros::<u64>(offset_count)?;
        for set in sets {
            for &gene in set.members.as_ref() {
                let degree = &mut degrees[gene as usize + 1];
                *degree = degree
                    .checked_add(1)
                    .ok_or_else(|| invalid("reverse degree overflow"))?;
            }
        }
        for gene in 1..offset_count {
            degrees[gene] = degrees[gene]
                .checked_add(degrees[gene - 1])
                .ok_or_else(|| invalid("edge count overflow"))?;
        }
        let edges = degrees[genes];
        // Aggregate lower bound including the reverse and forward keys,
        // both offset arrays, term and bitmap-slot records.
        let minimum_file_bytes = edges
            .saturating_mul(8)
            .saturating_add((offset_count as u64).saturating_mul(8))
            .saturating_add((sets.len() as u64).saturating_mul(32));
        if minimum_file_bytes > super::layout::LIMIT {
            return Err(invalid(
                "minimum index size exceeds the snapshot byte limit",
            ));
        }
        let mut postings = zeros::<u32>(
            usize::try_from(edges).map_err(|_| invalid("edge count exceeds addressable memory"))?,
        )?;
        let mut cursors = reserve(genes)?;
        cursors.extend_from_slice(&degrees[..genes]);
        for (term, set) in sets.iter().enumerate() {
            let ordinal = u32::try_from(term).map_err(|_| invalid("term ordinal exceeds u32"))?;
            for &gene in set.members.as_ref() {
                let cursor = &mut cursors[gene as usize];
                postings[*cursor as usize] = ordinal;
                *cursor += 1;
            }
        }
        if cursors != degrees[1..] {
            return Err(invalid("inverted index cursor invariant"));
        }
        let bitmap_width = genes.div_ceil(64);
        let available_words = (BITMAP_LIMIT / 8) as usize;
        let max_masks = available_words.checked_div(bitmap_width).unwrap_or(0);
        let stored = sets
            .iter()
            .filter(|s| dense_candidate(s.members.as_ref().len(), genes))
            .count()
            .min(max_masks);
        let mut masks = zeros::<u64>(stored * bitmap_width)?;
        let mut slots = reserve(sets.len())?;
        let mut next = 0;
        for set in sets {
            if next == stored || !dense_candidate(set.members.as_ref().len(), genes) {
                slots.push(NO_BITMAP);
                continue;
            }
            slots.push(next as u32);
            for &gene in set.members.as_ref() {
                let gene = gene as usize;
                masks[next * bitmap_width + gene / 64] |= 1_u64 << (gene % 64);
            }
            next += 1;
        }
        Ok(Self {
            offsets: Words::Owned(degrees),
            postings: Words::Owned(postings),
            slots: Words::Owned(slots),
            masks: Words::Owned(masks),
            bitmap_width,
        })
    }

    pub(super) fn load<M: AsRef<[u32]>>(
        dir: &Directory,
        sections: &Sections,
        sets: &[GeneSet<M>],
    ) -> crate::Result<Self> {
        let region = |kind| required(sections, kind);
        let u32_section =
            |kind| Words::<u32>::from_region(region(kind), 0..region(kind).bytes().len());
        let u64_section =
            |kind| Words::<u64>::from_region(region(kind), 0..region(kind).bytes().len());
        let index = Self {
            offsets: u64_section(Kind::ReverseOffsets)?,
            postings: u32_section(Kind::ReverseKeys)?,
            slots: u32_section(Kind::BitmapSlots)?,
            masks: u64_section(Kind::BitmapWords)?,
            bitmap_width: (dir.genes as usize).div_ceil(64),
        };
        index.validate(dir, sets)?;
        Ok(index)
    }

    fn validate<M: AsRef<[u32]>>(&self, dir: &Directory, sets: &[GeneSet<M>]) -> crate::Result<()> {
        check_offsets(self.offsets(), dir.edges)?;
        for pair in self.offsets().windows(2) {
            let posting = &self.keys()[pair[0] as usize..pair[1] as usize];
            if !sorted_unique(posting) || posting.last().is_some_and(|&term| term >= dir.terms) {
                return Err(invalid("invalid reverse posting"));
            }
        }
        let mut cursors = reserve(dir.genes as usize)?;
        cursors.extend_from_slice(&self.offsets()[..dir.genes as usize]);
        let mut next_slot = 0_usize;
        for (ordinal, set) in sets.iter().enumerate() {
            for &gene in set.members.as_ref() {
                let g = gene as usize;
                let cursor = &mut cursors[g];
                if *cursor >= self.offsets()[g + 1]
                    || self.keys()[*cursor as usize] != ordinal as u32
                {
                    return Err(invalid("forward and reverse indexes disagree on transpose"));
                }
                *cursor += 1;
            }
            let slot = self.slots()[ordinal];
            let has_bitmap = next_slot
                < ((BITMAP_LIMIT / 8) as usize)
                    .checked_div(self.bitmap_width)
                    .unwrap_or(0)
                && dense_candidate(set.members.as_ref().len(), dir.genes as usize);
            if !has_bitmap && slot == NO_BITMAP {
                continue;
            }
            if !has_bitmap || slot as usize != next_slot {
                return Err(invalid("invalid bitmap slot"));
            }
            let words = self
                .bitmap(ordinal)
                .ok_or_else(|| invalid("bitmap slot lies outside bitmap section"))?;
            let mut remaining = set.members.as_ref();
            for (word_index, &word) in words.iter().enumerate() {
                let mut expected = 0_u64;
                while let Some((&gene, tail)) = remaining.split_first() {
                    if gene as usize / 64 != word_index {
                        break;
                    }
                    expected |= 1 << (gene as usize % 64);
                    remaining = tail;
                }
                if expected != word {
                    return Err(invalid(
                        "bitmap membership or padding disagrees with forward index",
                    ));
                }
            }
            next_slot += 1;
        }
        if cursors != self.offsets()[1..] {
            return Err(invalid("forward and reverse indexes disagree on transpose"));
        }
        if next_slot.checked_mul(self.bitmap_width) != Some(self.words().len()) {
            return Err(invalid("unreferenced bitmap words"));
        }
        Ok(())
    }

    pub(super) fn posting(&self, key: u32) -> &[u32] {
        if key as usize >= self.offsets().len() - 1 {
            return &[];
        }
        slice_for_range(self.keys(), key as usize, self.offsets())
    }

    pub(super) fn bitmap(&self, ordinal: usize) -> Option<&[u64]> {
        let slot = *self.slots().get(ordinal)?;
        if slot == NO_BITMAP {
            return None;
        }
        let start = (slot as usize).checked_mul(self.bitmap_width)?;
        self.words()
            .get(start..start.checked_add(self.bitmap_width)?)
    }

    pub(super) fn bitmap_span(&self, first: usize, end: usize) -> Option<&[u64]> {
        let slots = self.slots().get(first..end)?;
        let &slot = slots.first()?;
        if slot == NO_BITMAP || slots.windows(2).any(|w| w[0].checked_add(1) != Some(w[1])) {
            return None;
        }
        let start = (slot as usize).checked_mul(self.bitmap_width)?;
        let length = slots.len().checked_mul(self.bitmap_width)?;
        self.words().get(start..start.checked_add(length)?)
    }

    pub(super) fn capacity_bytes(&self) -> usize {
        self.offsets
            .capacity_bytes()
            .saturating_add(self.postings.capacity_bytes())
            .saturating_add(self.slots.capacity_bytes())
            .saturating_add(self.masks.capacity_bytes())
    }

    pub(super) fn offsets(&self) -> &[u64] {
        self.offsets.as_slice()
    }
    pub(super) fn keys(&self) -> &[u32] {
        self.postings.as_slice()
    }
    pub(super) fn slots(&self) -> &[u32] {
        self.slots.as_slice()
    }
    pub(super) fn words(&self) -> &[u64] {
        self.masks.as_slice()
    }
}
