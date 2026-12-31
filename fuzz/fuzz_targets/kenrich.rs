#![no_main]

use kira_enrichment::Database;
use libfuzzer_sys::fuzz_target;
use sha2::{Digest, Sha256};

const HEADER_LEN: usize = 128;
const PREFIX_LEN: usize = 1024;
const DESCRIPTORS: usize = 14;
const DESCRIPTOR_LEN: usize = 64;

fn verify_snapshot(input: &[u8]) {
    if let Ok(database) = Database::from_reader(input, input.len() as u64) {
        // The graph may fail its independent semantic validation.
        let _ = database.validate();
        assert_eq!(database.metadata().gene_count, database.gene_count());
        for (gene, _) in database.genes().iter().enumerate() {
            for &term in database.postings(gene as u32) {
                assert!(
                    database.sets()[term as usize]
                        .members
                        .binary_search(&(gene as u32))
                        .is_ok()
                );
            }
        }
    }
}

fn word(bytes: &[u8]) -> Option<usize> {
    usize::try_from(u64::from_le_bytes(bytes.try_into().ok()?)).ok()
}

fn framed_snapshot(input: &[u8]) -> Option<Vec<u8>> {
    let prefix = input.get(..PREFIX_LEN)?;
    if &prefix[..8] != b"KENRCH02" {
        return None;
    }
    let mut framed = input.to_vec();
    framed[16..24].copy_from_slice(&(input.len() as u64).to_le_bytes());
    for slot in 0..DESCRIPTORS {
        let i = HEADER_LEN + slot * DESCRIPTOR_LEN;
        let offset = word(&prefix[i + 8..i + 16])?;
        let length = word(&prefix[i + 16..i + 24])?;
        let bytes = input.get(offset..offset.checked_add(length)?)?;
        framed[i + 32..i + 64].copy_from_slice(&Sha256::digest(bytes));
    }
    let mut structural = Sha256::new();
    structural.update(&framed[..64]);
    structural.update(&framed[HEADER_LEN..PREFIX_LEN]);
    framed[64..96].copy_from_slice(&structural.finalize());
    Some(framed)
}

fuzz_target!(|input: &[u8]| {
    verify_snapshot(input);
    // Retain valid framing while exercising index and graph structure.
    if let Some(framed) = framed_snapshot(input) {
        verify_snapshot(&framed);
    }
});
