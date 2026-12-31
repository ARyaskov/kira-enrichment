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
    let preferred = Database::open_access(&source, "auto").unwrap();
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
        assert_eq!(*actual.members, *expected.members);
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
fn rejects_unsupported_layout_and_accepts_unaligned_memory() {
    let tmp = Temp::new();
    let source = tmp.0.join("current.kenrich");
    fixture().save(&source).unwrap();
    let bytes = fs::read(source).unwrap();
    let mut unaligned = vec![0];
    unaligned.extend(&bytes);
    let opened = Database::from_reader(&unaligned[1..], bytes.len() as u64).unwrap();
    assert_eq!(opened.postings(1), &[0, 1]);
    assert!(opened.postings(2).is_empty());
    let mut unsupported = bytes;
    unsupported[..8].copy_from_slice(b"KENRICH\0");
    let error = Database::from_reader(&unsupported[..], unsupported.len() as u64).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("Rebuild from the original resources")
    );
}

#[test]
fn inspection_skips_corrupt_memberships_and_forced_mapping_is_explicit() {
    let tmp = Temp::new();
    let source = tmp.0.join("owned.kenrich");
    fixture().save(&source).unwrap();
    let owned = Database::open_access(&source, "owned").unwrap();
    assert_eq!(owned.access_mode(), "owned");
    assert!(!owned.has_mapped_memberships());
    let error = Database::open_access(&source, "mapped").unwrap_err();
    assert!(error.to_string().contains("safe mapping"));
    let mut bytes = fs::read(&source).unwrap();
    let members = section(&bytes, 9);
    bytes[members.start] ^= 1;
    fs::write(&source, &bytes).unwrap();
    assert_eq!(Database::inspect(&source).unwrap().gene_count, 4);
    let list = Database::open_selective(&source, "owned", "terms").unwrap();
    assert_eq!(list.sets().len(), 3);
    assert!(!list.verified_sections().contains(&"forward_keys"));
    assert!(
        Database::open(&source)
            .unwrap_err()
            .to_string()
            .contains("checksum")
    );
    let changed: String = Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_ne!(owned.file_sha256().unwrap(), changed);
    let error = Database::open_budgeted(&source, "owned", 1).unwrap_err();
    assert!(error.to_string().contains("at least"));
}

fn section(bytes: &[u8], kind: usize) -> std::ops::Range<usize> {
    let descriptor = 128 + (kind - 1) * 64;
    let word = |i| u64::from_le_bytes(bytes[i..i + 8].try_into().unwrap()) as usize;
    let start = word(descriptor + 8);
    start..start + word(descriptor + 16)
}

fn refresh_directory(bytes: &mut [u8]) {
    let mut hasher = Sha256::new();
    hasher.update(&bytes[..64]);
    hasher.update(&bytes[128..1024]);
    bytes[64..96].copy_from_slice(&hasher.finalize());
}

fn refresh_section(bytes: &mut [u8], kind: usize) {
    let payload = Sha256::digest(&bytes[section(bytes, kind)]);
    let descriptor = 128 + (kind - 1) * 64;
    bytes[descriptor + 32..descriptor + 64].copy_from_slice(&payload);
    refresh_directory(bytes);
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
        !Database::open_access(&path, "auto")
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
    let mapped = Database::open_access(&path, "auto").unwrap();
    assert_eq!(
        mapped.has_mapped_memberships(),
        cfg!(target_endian = "little")
    );

    let genes = tmp.0.join("foreground.txt");
    let universe = tmp.0.join("universe.txt");
    fs::write(&genes, "a\n").unwrap();
    fs::write(&universe, "a\nb\nc\nd\n").unwrap();
    let executable = std::env::var_os("KIRA_ENRICHMENT_TEST_BINARY")
        .unwrap_or_else(|| env!("CARGO_BIN_EXE_kira-enrichment").into());
    let output = Command::new(executable)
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
fn parser_rejects_semantically_invalid_snapshots_after_rehashing() {
    let tmp = Temp::new();
    let source = tmp.0.join("original.kenrich");
    fixture().save(&source).unwrap();
    let bytes = fs::read(source).unwrap();
    for length in 0..bytes.len() {
        assert!(
            Database::from_reader(&bytes[..length], length as u64).is_err(),
            "{length}"
        );
    }
    for (kind, offset, replacement, expected) in [
        (9, 4, 4_u32, "membership"),
        (11, 0, 1, "transpose"),
        (6, 0, u32::MAX, "string"),
    ] {
        let mut damaged = bytes.clone();
        let start = section(&bytes, kind).start + offset;
        damaged[start..start + 4].copy_from_slice(&replacement.to_le_bytes());
        refresh_section(&mut damaged, kind);
        let error = Database::from_reader(&damaged[..], damaged.len() as u64).unwrap_err();
        assert!(error.to_string().contains(expected), "{error}");
    }
    let mut bad_alignment = bytes.clone();
    bad_alignment[128 + 8] ^= 1;
    refresh_directory(&mut bad_alignment);
    assert!(
        Database::from_reader(&bad_alignment[..], bad_alignment.len() as u64)
            .unwrap_err()
            .to_string()
            .contains("descriptor")
    );
}

#[test]
fn randomized_snapshot_matches_independent_incidence_maps() {
    use kira_enrichment::Mapping;
    use std::collections::BTreeSet;
    let tmp = Temp::new();
    let species = Species {
        taxonomy_id: 9606,
        name: "Synthetic fixture".into(),
        canonical_namespace: "custom".into(),
    };
    let name = |gene| format!("G{gene:04}");
    for seed in 0..8 {
        let mut state = seed + 1_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            state >> 32
        };
        let terms: Vec<_> = (0..60)
            .map(|_| {
                let mut expected = BTreeSet::from([0]);
                expected.extend((0..(next() % 60)).map(|_| (next() % 66 + 1) as u32));
                expected.into_iter().collect::<Vec<_>>()
            })
            .collect();
        let build = |reverse: bool| {
            let mut db = DatabaseBuilder::new(species.clone());
            for g in 0..68 {
                db.add_gene(name(g));
            }
            db.add_alias("aliases", "shared", &name(0));
            db.add_alias("aliases", "shared", &name(1));
            for ordinal in 0..terms.len() {
                let i = if reverse {
                    terms.len() - ordinal - 1
                } else {
                    ordinal
                };
                db.add_set(
                    if i < 30 { "alpha" } else { "beta" },
                    &format!("T{:03}", i % 30),
                    "Beta pathway \u{2192} target",
                    "UTF-8 description",
                    terms[i].iter().chain(&terms[i]).map(|&g| name(g)),
                );
            }
            db.build().unwrap()
        };
        let first = tmp.0.join(format!("{seed}-first.kenrich"));
        let second = tmp.0.join(format!("{seed}-second.kenrich"));
        build(false).save(&first).unwrap();
        build(true).save(&second).unwrap();
        assert_eq!(
            fs::read(&first).unwrap(),
            fs::read(&second).unwrap(),
            "seed {seed}"
        );
        assert!(build(false).save(&first).is_err());
        let db = Database::open(&first).unwrap();
        assert_eq!(db.resolve("aliases", "shared"), Mapping::Ambiguous(&[0, 1]));
        assert_eq!(db.resolve("aliases", "unknown"), Mapping::Unmapped);
        assert_eq!(db.collection_range("alpha"), 0..30);
        assert_eq!(db.collection_range("beta"), 30..60);
        assert!(db.collection_range("absent").is_empty());
        assert_eq!(db.term_ordinal("beta", "T000"), Some(30));
        for (set, expected) in db.sets().iter().zip(&terms) {
            assert_eq!(set.members.as_ref(), expected, "seed {seed}");
            assert_eq!(set.name, "Beta pathway \u{2192} target");
        }
        for g in 0..68 {
            let expected: Vec<_> = terms
                .iter()
                .enumerate()
                .filter(|(_, set)| set.contains(&g))
                .map(|(i, _)| i as u32)
                .collect();
            assert_eq!(db.postings(g), expected, "seed {seed}, gene {g}");
        }
        assert!(db.postings(67).is_empty());
    }
}

#[test]
fn bitmap_word_padding_and_packed_strings_are_validated_after_rehashing() {
    let tmp = Temp::new();
    let source = tmp.0.join("bitmaps.kenrich");
    let mut builder = DatabaseBuilder::new(fixture().species().clone());
    builder.add_set(
        "set",
        "dense",
        "Dense \u{00d7} one",
        "",
        (0..513).map(|g| format!("G{g:04}")),
    );
    builder.add_set(
        "set",
        "dense2",
        "Dense \u{00d7} two",
        "",
        (0..512).map(|g| format!("G{g:04}")),
    );
    builder.build().unwrap().save(&source).unwrap();
    let valid = fs::read(&source).unwrap();
    let db = Database::open(&source).unwrap();
    assert_eq!(db.bitmap(0).unwrap()[8], 1);
    assert_eq!(db.bitmap_span(0, 2).unwrap().len(), 18);
    let mut padding = valid.clone();
    padding[section(&valid, 13).start + 8 * 9 - 1] = 0x80;
    refresh_section(&mut padding, 13);
    let err = Database::from_reader(&padding[..], padding.len() as u64).unwrap_err();
    assert!(err.to_string().contains("bitmap membership or padding"));
    let mut bad_text = valid.clone();
    let text = section(&valid, 3);
    bad_text[text.end - 1] = 0xff;
    refresh_section(&mut bad_text, 3);
    assert!(
        Database::from_reader(&bad_text[..], bad_text.len() as u64)
            .unwrap_err()
            .to_string()
            .contains("UTF-8")
    );
}

#[test]
fn lazy_ontology_shares_concurrent_success_and_caches_errors() {
    use kira_enrichment::knowledge::Ontology;
    let tmp = Temp::new();
    let file = tmp.0.join("graph.kenrich");
    let mut builder = DatabaseBuilder::new(fixture().species().clone());
    let obo = &b"format-version: 1.2\n\n[Term]\nid: GO:0000001\nname: root\nnamespace: biological_process\nalt_id: GO:0000011\n"[..];
    builder.set_ontology(Ontology::from_obo(obo).unwrap());
    builder.build().unwrap().save(&file).unwrap();
    let opened = Database::open(&file).unwrap();
    let before = opened.resident_bytes();
    let pointers: Vec<_> = std::thread::scope(|scope| {
        let tasks: Vec<_> = (0..4)
            .map(|_| {
                let db = &opened;
                scope.spawn(move || {
                    let graph = db.ontology().unwrap().unwrap();
                    assert_eq!(graph.terms().len(), 1);
                    graph as *const Ontology as usize
                })
            })
            .collect();
        tasks.into_iter().map(|task| task.join().unwrap()).collect()
    });
    assert!(pointers.iter().all(|x| *x == pointers[0]));
    assert!(opened.resident_bytes() > before);
    let mut damaged = fs::read(&file).unwrap();
    let json = section(&damaged, 14);
    damaged[json.start] = b'[';
    refresh_section(&mut damaged, 14);
    let damaged_db = Database::from_reader(&damaged[..], damaged.len() as u64).unwrap();
    assert_eq!(damaged_db.metadata().ontology_terms, 1);
    let first = damaged_db.ontology().unwrap_err().to_string();
    assert!(first.contains("ontology"));
    assert_eq!(first, damaged_db.validate().unwrap_err().to_string());
    assert_eq!(
        first,
        damaged_db.clone().ontology().unwrap_err().to_string()
    );
}
