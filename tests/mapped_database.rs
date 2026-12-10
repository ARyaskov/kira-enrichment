use std::{
    fs,
    path::PathBuf,
    sync::atomic::{AtomicU64, Ordering},
};

use kira_enrichment::{Database, DatabaseBuilder, GeneUniverse, OraOptions, Species, ora};
use sha2::{Digest, Sha256};

struct Temp(PathBuf);

impl Temp {
    fn new() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "kira-mmap-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for Temp {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn fixture() -> Database {
    let mut builder = DatabaseBuilder::new(Species {
        taxonomy_id: 9606,
        name: "Homo sapiens".into(),
        canonical_namespace: "synthetic".into(),
    });
    builder.add_alias("symbol", "A", "a");
    builder.add_gene("c");
    builder.add_set("custom", "A", "First set", "", ["a", "b"]);
    builder.add_set("custom", "B", "Second set", "", ["b", "d"]);
    builder.add_set("custom", "C", "Empty set", "", [] as [&str; 0]);
    builder.build().unwrap()
}

#[test]
fn immutable_mapped_snapshot_and_owned_reader_agree() {
    let tmp = Temp::new();
    let source = tmp.0.join("source.kenrich");
    let copy = tmp.0.join("copy.kenrich");
    fixture().save(&source).unwrap();
    let owned = Database::open(&source).unwrap();
    let preferred = Database::open_prefer_mapped(&source).unwrap();
    assert_eq!(preferred.metadata(), owned.metadata());
    // SAFETY: this test exclusively owns this fixture inside a new directory and
    // does not modify or truncate it before all mapped views are dropped.
    let mapped = unsafe { Database::open_mapped_immutable(&source) }.unwrap();
    assert_eq!(mapped.metadata(), owned.metadata());
    assert_eq!(mapped.resolve("symbol", "A"), owned.resolve("symbol", "A"));
    assert_eq!(
        mapped.has_mapped_memberships(),
        cfg!(target_endian = "little")
    );
    for (actual, expected) in mapped.sets().iter().zip(owned.sets()) {
        assert_eq!(&*actual.members, expected.members);
    }
    let owned_universe = GeneUniverse::new(&owned, vec![0, 1, 2]).unwrap();
    let mapped_universe = GeneUniverse::new(&mapped, vec![0, 1, 2]).unwrap();
    let expected = ora(&owned_universe, &[1], &OraOptions::default()).unwrap();
    let actual = ora(&mapped_universe, &[1], &OraOptions::default()).unwrap();
    assert_eq!(
        serde_json::to_value(expected).unwrap(),
        serde_json::to_value(actual).unwrap()
    );
    mapped.save(&copy).unwrap();
    assert_eq!(fs::read(source).unwrap(), fs::read(copy).unwrap());
    let retained = mapped.sets()[0].members.clone();
    drop(mapped);
    assert_eq!(&*retained, &[0, 1]);
}

#[test]
fn older_unaligned_index_uses_the_owned_decoder_and_checks_digests() {
    let tmp = Temp::new();
    let source = tmp.0.join("aligned.kenrich");
    let legacy = tmp.0.join("unaligned.kenrich");
    let corrupt = tmp.0.join("corrupt.kenrich");
    fixture().save(&source).unwrap();
    let mut bytes = fs::read(source).unwrap();
    let index_len = u64::from_le_bytes(bytes[12..20].try_into().unwrap());
    let members_offset = 92 + index_len as usize;
    assert!(members_offset.is_multiple_of(4));
    bytes.insert(members_offset, b' ');
    let digest = Sha256::digest(&bytes[92..=members_offset]);
    bytes[12..20].copy_from_slice(&(index_len + 1).to_le_bytes());
    bytes[28..60].copy_from_slice(&digest);
    fs::write(&legacy, &bytes).unwrap();
    // SAFETY: the test keeps the fixture file immutable for both mapping calls.
    let mapped = unsafe { Database::open_mapped_immutable(&legacy) }.unwrap();
    assert!(!mapped.has_mapped_memberships());
    assert_eq!(&*mapped.sets()[0].members, &[0, 1]);
    *bytes.last_mut().unwrap() ^= 1;
    fs::write(&corrupt, bytes).unwrap();
    // SAFETY: corrupt is a separate completed file and is never modified while mapped.
    let error = unsafe { Database::open_mapped_immutable(&corrupt) }.unwrap_err();
    assert!(error.to_string().contains("membership checksum"));
}

#[cfg(target_os = "linux")]
#[test]
fn sealed_file_uses_the_safe_mmap_path_in_cli_and_library() {
    use std::{
        fs::File,
        io::Write,
        os::fd::{AsRawFd, FromRawFd},
        process::Command,
    };

    let tmp = Temp::new();
    let source = tmp.0.join("source.kenrich");
    fixture().save(&source).unwrap();
    // SAFETY: the name is a NUL-terminated string. A successful call returns
    // a new file descriptor, transferred exactly once to File below.
    let fd = unsafe { libc::memfd_create(c"kenrich-test".as_ptr(), libc::MFD_ALLOW_SEALING) };
    assert!(fd >= 0, "{}", std::io::Error::last_os_error());
    // SAFETY: fd is a newly created, owned descriptor.
    let mut file = unsafe { File::from_raw_fd(fd) };
    file.write_all(&fs::read(&source).unwrap()).unwrap();
    let path = PathBuf::from(format!("/proc/self/fd/{}", file.as_raw_fd()));
    assert!(
        !Database::open_prefer_mapped(&path)
            .unwrap()
            .has_mapped_memberships()
    );
    // SAFETY: the open descriptor refers to the memfd and F_ADD_SEALS has an integer argument.
    let status = unsafe {
        libc::fcntl(
            fd,
            libc::F_ADD_SEALS,
            libc::F_SEAL_WRITE | libc::F_SEAL_SHRINK | libc::F_SEAL_GROW,
        )
    };
    assert_eq!(status, 0, "{}", std::io::Error::last_os_error());
    let mapped = Database::open_prefer_mapped(&path).unwrap();
    assert_eq!(
        mapped.has_mapped_memberships(),
        cfg!(target_endian = "little")
    );

    let genes = tmp.0.join("foreground.txt");
    let universe = tmp.0.join("universe.txt");
    fs::write(&genes, "a\n").unwrap();
    fs::write(&universe, "a\nb\nc\nd\n").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-enrichment"))
        .arg("ora")
        .arg("--db")
        .arg(&path)
        .arg("--genes")
        .arg(&genes)
        .arg("--universe")
        .arg(&universe)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let result: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(result["results"][0]["id"], "A");
    let expected = if cfg!(target_endian = "little") {
        "mapped"
    } else {
        "owned"
    };
    assert_eq!(result["provenance"]["database_memberships"], expected);
}

#[test]
fn aligned_mapping_rejects_invalid_keys_even_with_a_matching_checksum() {
    let tmp = Temp::new();
    let source = tmp.0.join("original.kenrich");
    let invalid = tmp.0.join("out-of-range.kenrich");
    fixture().save(&source).unwrap();
    let mut bytes = fs::read(source).unwrap();
    let offset = 92 + u64::from_le_bytes(bytes[12..20].try_into().unwrap()) as usize;
    bytes[offset + 4..offset + 8].copy_from_slice(&4_u32.to_le_bytes());
    let digest = Sha256::digest(&bytes[offset..]);
    bytes[60..92].copy_from_slice(&digest);
    fs::write(&invalid, bytes).unwrap();
    // SAFETY: this fixture is written once and remains immutable while opened.
    let error = unsafe { Database::open_mapped_immutable(&invalid) }.unwrap_err();
    assert!(error.to_string().contains("membership"));
}
