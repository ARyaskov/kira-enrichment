#![no_main]
use kira_enrichment::knowledge::{Ontology, Propagation};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|input: &[u8]| {
    if let Ok(graph) = Ontology::from_obo(input) {
        let terms = graph.terms();
        assert!(!terms.is_empty());
        assert!(terms.windows(2).all(|pair| pair[0].id < pair[1].id));
        let term = &terms[input.len() % terms.len()];
        assert_eq!(
            graph.term(&term.id).map(|entry| entry.id.as_str()),
            Some(term.id.as_str())
        );
        if !term.obsolete {
            let ancestors = graph
                .ancestors(&term.id, Propagation::IsAAndPartOf)
                .unwrap();
            assert!(!ancestors.contains(&term.id.as_str()));
        }
    }
});
