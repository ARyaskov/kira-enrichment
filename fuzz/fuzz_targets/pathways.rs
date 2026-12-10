#![no_main]
use std::collections::BTreeSet;

use kira_enrichment::knowledge::{read_kegg, read_reactome_filtered, read_reactome_hierarchy};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|input: &[u8]| {
    let delimiter = input.iter().position(|&byte| byte == 0);
    let mut names = delimiter.map(|index| &input[index + 1..]);
    let memberships = delimiter.map_or(input, |index| &input[..index]);
    if let Ok(sets) = read_kegg(
        memberships,
        names
            .as_mut()
            .map(|reader| reader as &mut dyn std::io::BufRead),
        "hsa",
    ) {
        for set in sets {
            assert!(set.members.iter().all(|gene| gene.starts_with("hsa:")));
        }
    }
    if let Ok(result) = read_reactome_filtered(input, "Homo sapiens", &BTreeSet::new(), true) {
        assert_eq!(result.selected_rows, result.memberships.len());
    }
    let _ = read_reactome_hierarchy(input, "HSA");
});
