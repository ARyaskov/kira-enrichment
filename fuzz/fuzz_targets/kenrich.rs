#![no_main]
use kira_enrichment::Database;
use libfuzzer_sys::fuzz_target;
use sha2::{Digest, Sha256};

const HEADER_LEN: usize = 92;

fn verify_snapshot(input: &[u8]) {
    if let Ok(database) = Database::from_reader(input, input.len() as u64) {
        database.validate().unwrap();
        assert_eq!(database.metadata().gene_count, database.gene_count());
    }
}

fn framed_snapshot(input: &[u8]) -> Option<Vec<u8>> {
    let header = input.get(..HEADER_LEN)?;
    if &header[..12] != b"KENRICH\0\x01\0\0\0" {
        return None;
    }
    let index_len = usize::try_from(u64::from_le_bytes(header[12..20].try_into().ok()?)).ok()?;
    let (index, members) = input[HEADER_LEN..].split_at_checked(index_len)?;
    let mut framed = input.to_vec();
    framed[20..28].copy_from_slice(&(members.len() as u64).to_le_bytes());
    framed[28..60].copy_from_slice(&Sha256::digest(index));
    framed[60..92].copy_from_slice(&Sha256::digest(members));
    Some(framed)
}

fuzz_target!(|input: &[u8]| {
    verify_snapshot(input);
    // Retain valid framing while libFuzzer explores the index and membership contents.
    if let Some(framed) = framed_snapshot(input) {
        verify_snapshot(&framed);
    }
});
