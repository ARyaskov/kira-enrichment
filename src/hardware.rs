//! Host capability checks and bounded bitmap kernels.

use crate::{Error, Result};

#[derive(Clone, Copy, Debug)]
pub enum Backend {
    Avx2,
    Neon,
}

/// Detects the processor feature and, for AVX, OS support for its register state.
pub fn detect() -> Result<Backend> {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        return Ok(Backend::Avx2);
    }
    #[cfg(target_arch = "aarch64")]
    if std::arch::is_aarch64_feature_detected!("neon") {
        return Ok(Backend::Neon);
    }
    Err(Error::UnsupportedHardware(
        "enrichment requires x86_64 with OS-enabled AVX2 or aarch64 with NEON",
    ))
}

pub fn check() -> Result<()> {
    detect().map(|_| ())
}

/// Counts the intersection of equal-length bitmaps.
pub fn bitmap_overlap(left: &[u64], right: &[u64]) -> Result<usize> {
    if left.len() != right.len() {
        return Err(Error::Invalid("bitmap lengths differ".into()));
    }
    let backend = detect()?;
    Ok(bitmap_overlap_detected(backend, left, right))
}

pub(crate) fn bitmap_overlap_detected(backend: Backend, left: &[u64], right: &[u64]) -> usize {
    debug_assert_eq!(left.len(), right.len());
    match backend {
        #[cfg(target_arch = "x86_64")]
        Backend::Avx2 => {
            // SAFETY: reachable only with the checked host capability and equal slice lengths.
            unsafe { avx2(left, right) }
        }
        #[cfg(target_arch = "aarch64")]
        Backend::Neon => {
            // SAFETY: reachable only with the checked host capability and equal slice lengths.
            unsafe { neon(left, right) }
        }
        _ => unreachable!("backend must come from host detection"),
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
}
