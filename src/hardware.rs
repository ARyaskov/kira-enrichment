//! Host capability checks and bounded bitmap kernels.

use crate::{Error, Result};

#[derive(Clone, Copy)]
pub struct Backend(Capability);

#[derive(Clone, Copy, Debug)]
enum Capability {
    #[cfg(target_arch = "x86_64")]
    Avx2,
    #[cfg(target_arch = "aarch64")]
    Neon,
}

impl std::fmt::Debug for Backend {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(out)
    }
}

/// Detects the processor feature and, for AVX, OS support for its register state.
pub fn detect() -> Result<Backend> {
    #[cfg(target_arch = "x86_64")]
    {
        backend_if(
            std::arch::is_x86_feature_detected!("avx2"),
            Capability::Avx2,
        )
    }
    #[cfg(target_arch = "aarch64")]
    {
        backend_if(
            std::arch::is_aarch64_feature_detected!("neon"),
            Capability::Neon,
        )
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    Err(unsupported())
}

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
fn backend_if(available: bool, capability: Capability) -> Result<Backend> {
    available
        .then_some(Backend(capability))
        .ok_or_else(unsupported)
}

fn unsupported() -> Error {
    Error::UnsupportedHardware(
        "enrichment requires x86_64 with OS-enabled AVX2 or aarch64 with NEON",
    )
}

pub fn check() -> Result<()> {
    detect().map(|_| ())
}

/// Counts the intersection of equal-length bitmaps.
pub fn bitmap_overlap(left: &[u64], right: &[u64]) -> Result<usize> {
    bitmap_overlap_detected(detect()?, left, right)
}

/// Counts an intersection using a previously verified host capability.
pub fn bitmap_overlap_detected(backend: Backend, left: &[u64], right: &[u64]) -> Result<usize> {
    if left.len() != right.len() {
        return Err(Error::Invalid("bitmap lengths differ".into()));
    }
    if left.len().checked_mul(64).is_none() {
        return Err(Error::Invalid(
            "bitmap bit count exceeds address space".into(),
        ));
    }
    Ok(and_popcount(backend, left, right))
}

/// Counts a selection against consecutive equal-width masks.
pub fn bitmap_overlap_many(
    backend: Backend,
    selection: &[u64],
    masks: &[u64],
    counts: &mut [usize],
) -> Result<()> {
    let width = selection.len();
    if width.checked_mul(counts.len()) != Some(masks.len()) || width.checked_mul(64).is_none() {
        return Err(Error::Invalid(
            "inconsistent batched bitmap dimensions".into(),
        ));
    }
    if width == 0 {
        counts.fill(0);
    } else {
        for (mask, count) in masks.chunks_exact(width).zip(counts) {
            *count = and_popcount(backend, selection, mask);
        }
    }
    Ok(())
}

/// Yields ascending bit IDs in the intersection, restricting the last word to
/// the logical bit length.
pub fn bitmap_intersection_ids<'a>(
    left: &'a [u64],
    right: &'a [u64],
    bits: usize,
) -> Result<impl Iterator<Item = usize> + 'a> {
    if left.len() != right.len() || left.len() != bits.div_ceil(64) {
        return Err(Error::Invalid("inconsistent bitmap dimensions".into()));
    }
    Ok(left
        .iter()
        .zip(right)
        .enumerate()
        .flat_map(move |(index, (a, b))| {
            let mut intersection = a & b;
            if index == bits / 64 {
                intersection &= (1_u64 << (bits % 64)) - 1;
            }
            std::iter::from_fn(move || {
                if intersection == 0 {
                    return None;
                }
                let bit = intersection.trailing_zeros() as usize;
                intersection &= intersection - 1;
                Some(index * 64 + bit)
            })
        }))
}

fn and_popcount(backend: Backend, left: &[u64], right: &[u64]) -> usize {
    match backend.0 {
        #[cfg(target_arch = "x86_64")]
        Capability::Avx2 => {
            // SAFETY: the private capability requires detected hardware and OS
            // register support. The callers verify lengths and count capacity.
            unsafe { avx2(left, right) }
        }
        #[cfg(target_arch = "aarch64")]
        Capability::Neon => {
            // SAFETY: the private capability requires detected hardware
            // support. The callers verify lengths and count capacity.
            unsafe { neon(left, right) }
        }
    }
}

fn tail(left: &[u64], right: &[u64]) -> usize {
    left.iter()
        .zip(right)
        .map(|(a, b)| (a & b).count_ones() as usize)
        .sum()
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn avx2(left: &[u64], right: &[u64]) -> usize {
    use std::arch::x86_64::*;
    let table = _mm256_setr_epi8(
        0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, 0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3,
        3, 4,
    );
    let mask = _mm256_set1_epi8(15);
    let zero = _mm256_setzero_si256();
    // Each u64 lane receives at most 64 per iteration. The public dimension
    // check bounds the total over lanes and tail by usize::MAX.
    let mut sums = zero;
    let (left_blocks, left_tail) = left.as_chunks::<4>();
    let (right_blocks, right_tail) = right.as_chunks::<4>();
    for (a, b) in left_blocks.iter().zip(right_blocks) {
        // SAFETY: each chunk has four u64 words and unaligned loads are permitted.
        let intersection = unsafe {
            _mm256_and_si256(
                _mm256_loadu_si256(a.as_ptr().cast()),
                _mm256_loadu_si256(b.as_ptr().cast()),
            )
        };
        let lo = _mm256_and_si256(intersection, mask);
        let hi = _mm256_and_si256(_mm256_srli_epi16::<4>(intersection), mask);
        let counts = _mm256_add_epi8(
            _mm256_shuffle_epi8(table, lo),
            _mm256_shuffle_epi8(table, hi),
        );
        sums = _mm256_add_epi64(sums, _mm256_sad_epu8(counts, zero));
    }
    let mut lanes = [0u64; 4];
    // SAFETY: lanes provides 32 writable bytes and unaligned stores are permitted.
    unsafe { _mm256_storeu_si256(lanes.as_mut_ptr().cast(), sums) };
    lanes.into_iter().sum::<u64>() as usize + tail(left_tail, right_tail)
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn neon(left: &[u64], right: &[u64]) -> usize {
    use std::arch::aarch64::*;
    let (left_blocks, left_tail) = left.as_chunks::<2>();
    let (right_blocks, right_tail) = right.as_chunks::<2>();
    let mut count = 0;
    for (a, b) in left_blocks.iter().zip(right_blocks) {
        // SAFETY: each chunk has two u64 words available for the vector load.
        let intersection = unsafe { vandq_u64(vld1q_u64(a.as_ptr()), vld1q_u64(b.as_ptr())) };
        // Widen the 16 byte lane counts before adding them. Each vector
        // contributes at most 128 to the checked usize-sized total.
        count += vaddlvq_u8(vcntq_u8(vreinterpretq_u8_u64(intersection))) as usize;
    }
    count + tail(left_tail, right_tail)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vectors_and_tails_agree_with_independent_bit_count() {
        for len in 0..37 {
            let a: Vec<_> = (0..len)
                .map(|i: u64| i.wrapping_mul(0x9e3779b97f4a7c15))
                .collect();
            let b: Vec<_> = a.iter().map(|v| !v.rotate_right(7)).collect();
            let expected = a
                .iter()
                .zip(&b)
                .map(|(x, y)| {
                    (0..64)
                        .filter(|i| (x >> i) & 1 == 1 && (y >> i) & 1 == 1)
                        .count()
                })
                .sum::<usize>();
            assert_eq!(bitmap_overlap(&a, &b).unwrap(), expected);
        }
    }

    #[test]
    fn unaligned_words_batches_and_partial_tail_match_bit_oracle() {
        let backend = detect().unwrap();
        for len in [0, 1, 2, 3, 4, 5, 7, 8, 15, 16, 31, 32, 63, 64, 65, 4096] {
            let words = vec![u64::MAX; len + 1];
            let selection = &words[1..];
            let mut masks = vec![0; 2 * len];
            masks[len..].fill(u64::MAX);
            let mut counts = [usize::MAX; 2];
            bitmap_overlap_many(backend, selection, &masks, &mut counts).unwrap();
            assert_eq!(counts, [0, len * 64]);
            if len == 0 {
                continue;
            }
            let bits = 64 * len - 17;
            assert!(
                bitmap_intersection_ids(selection, selection, bits)
                    .unwrap()
                    .eq(0..bits)
            );
            assert!(bitmap_overlap_detected(backend, selection, &masks).is_err());
        }
        assert!(bitmap_overlap_many(backend, &[1], &[2], &mut []).is_err());
        assert!(bitmap_intersection_ids(&[1], &[1], 0).is_err());
    }

    #[test]
    fn unsupported_native_cpu_is_rejected() {
        #[cfg(target_arch = "x86_64")]
        assert!(matches!(
            backend_if(false, Capability::Avx2),
            Err(Error::UnsupportedHardware(_))
        ));
        #[cfg(target_arch = "aarch64")]
        assert!(matches!(
            backend_if(false, Capability::Neon),
            Err(Error::UnsupportedHardware(_))
        ));
    }

    #[test]
    fn bitmap_tails_can_end_at_a_mapped_page_boundary() {
        let mut map = memmap2::MmapMut::map_anon(64 * 1024).unwrap();
        map.fill(255);
        // SAFETY: the anonymous map is exclusively borrowed. All byte patterns
        // are valid u64 values, and align_to identifies the aligned subrange.
        let (prefix, words, suffix) = unsafe { map.align_to::<u64>() };
        assert!(prefix.is_empty() && suffix.is_empty());
        let backend = detect().unwrap();
        for length in [1, 2, 3, 4, 5, 31, 65] {
            let tail = &words[words.len() - length..];
            assert_eq!(
                bitmap_overlap_detected(backend, tail, tail).unwrap(),
                length * 64
            );
        }
    }
}
