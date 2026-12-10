#![no_main]
use kira_enrichment::knowledge::{read_gmt, read_gmx, read_term2gene};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|input: &[u8]| {
    let delimiter = input.iter().position(|&byte| byte == 0);
    let mut names = delimiter.map(|index| &input[index + 1..]);
    let memberships = delimiter.map_or(input, |index| &input[..index]);
    for sets in [
        read_gmt(input, "custom"),
        read_gmx(input, "custom"),
        read_term2gene(
            memberships,
            names
                .as_mut()
                .map(|reader| reader as &mut dyn std::io::BufRead),
            "custom",
        ),
    ]
    .into_iter()
    .flatten()
    {
        assert!(sets.windows(2).all(|pair| pair[0].id < pair[1].id));
        for set in sets {
            assert!(set.members.windows(2).all(|pair| pair[0] < pair[1]));
        }
    }
});
