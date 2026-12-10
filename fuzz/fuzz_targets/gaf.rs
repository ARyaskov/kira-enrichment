#![no_main]
use std::sync::LazyLock;

use kira_enrichment::knowledge::{GafIdentifier, GafOptions, Ontology, read_gaf};
use libfuzzer_sys::fuzz_target;

static ONTOLOGY: LazyLock<Ontology> = LazyLock::new(|| {
    Ontology::from_obo(&include_bytes!("../../tests/fixtures/go.obo")[..]).unwrap()
});

fuzz_target!(|input: &[u8]| {
    let mut options = GafOptions::new(9606);
    options.identifier = GafIdentifier::QualifiedAccession;
    options.retain_annotations = true;
    if let Ok(imported) = read_gaf(input, &ONTOLOGY, &options) {
        assert!(imported.report.positive_rows <= imported.annotations.len());
        for set in &imported.sets {
            assert!(ONTOLOGY.term(&set.id).is_some());
            assert!(set.members.windows(2).all(|pair| pair[0] < pair[1]));
        }
    }
});
