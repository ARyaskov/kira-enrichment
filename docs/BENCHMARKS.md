# Measured benchmarks

Release examples ran on Linux x86_64 with an Intel Core i7-12700, 32,066,980 kB of reported RAM, kernel 7.0.0-48-generic, and Rust 1.100.1. The host backend was AVX2. Sparse ORA and GSEA paths do not require vectorized inner loops. Test datasets are synthetic, with no biological species or provider release. Five consecutive process runs per configuration produced the medians and ranges below. The measurements use ordinary warm OS caching and did not pin cores.

```sh
cargo build --release --locked --examples --bin kira-enrichment
python3 scripts/benchmark/run.py new-result.json
python3 tools/validate_fisher.py target/release/kira-enrichment
```

Raw measurements are in [linux-x86_64-synthetic.json](../benchmarks/linux-x86_64-synthetic.json). The library timings exclude fixture generation, validation, and output. Process wall time and peak RSS include them.

| Operation | Universe | Foreground | Sets | Groups | Workers requested | Analysis median, range | Process wall median | Process peak RSS median |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| ORA, greater Fisher and BH | 20,000 | 250 | 4,000 | 32 | 1 | 128.94 ms, 127.84–138.42 | 0.34 s | 41,404 KiB |
| ORA, greater Fisher and BH | 20,000 | 250 | 4,000 | 32 | 4 | 38.35 ms, 37.31–44.06 | 0.24 s | 71,728 KiB |
| Simple weighted GSEA | 20,000 | — | 2,000 | 1 | 1 | 106.78 ms, 103.77–107.08 | 0.15 s | 16,108 KiB |
| Simple weighted GSEA | 20,000 | — | 2,000 | 1 | 4 | 43.18 ms, 42.86–43.24 | 0.09 s | 16,212 KiB |

The four-worker/one-worker library speed ratios were 3.36 for ORA and 2.47 for simple GSEA. ORA peak RSS increased by about 73 percent. The ORA index contained 2,842,908 bytes. Single-worker configuration medians were 192.34 ms to build from already generated IDs and memberships, 4.03 ms to save, and 3.79 ms to reopen. The benchmark independently checked 2,560 ORA overlaps per run using a HashSet. This ORA workload uses a full catalog universe and mostly sparse gene sets. It does not measure the AVX2/NEON bitmap crossover.

Simple GSEA used set sizes 16–95, exponent 1, seed 0, and 1,000 size-matched draws per effective size. No row was unresolved. Separate tests compare sparse ES, NES, and leading edges with independent oracles. External reference measurements use a separate, smaller fixture below.

## Multilevel rare-tail check

| Scenario | Ranking size | Set size | Weight | Seeds | Simple draws per seed | Estimator evaluations per seed | Exact conditional p | Mean estimated p | Relative bias | Approximate interval coverage | Unresolved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Unique highest ES, positive scoring | 24 | 4 | 0 | 32 | 1,000 | 83,985–105,057 | 0.0000941088 | 0.0000902357 | −4.12% | 28/32 at nominal 95% | 0/32 |

The 32-seed calibration took 131.31 ms in the estimation loop, with GNU time recording 3,576 KiB process peak RSS. This provides a single exact rare-tail scenario and a rough check of log-scale uncertainty. Null and alternative ensembles, empirical FDR and power, NES agreement between implementations, and broader uncertainty coverage were unmeasured.

## External comparisons

[SciPy 1.16.3](STATISTICAL_VALIDATION.md) served as a correctness oracle for ORA. No competitor performance or memory ratio was measured at representative scale. Real biological results, competitor versions for timed cases, cold-cache timings, allocation counts, hardware counters, and disk bandwidth remain unmeasured.

## Pinned yeast GO positive control

The GO release dated August 5, 2026 contributed 48,340 ontology terms and 142,056 GAF rows. The public CLI imported 8,210 annotated GO terms spanning 7,096 eligible SGD keys. Build took 0.568 s, including CLI start, annotation read, compilation, and snapshot publication. A separate GNU time import recorded 0.60 s wall time and 150,616 KiB peak RSS.

Using a declared annotated background and 132 ribosomal-symbol genes as the foreground, ORA tested 2,609 projected terms in 0.206 s, including database reopen, statistical work, and JSON output. Fifty crossed BH 0.05. Cytosolic ribosome GO:0022626 contained all 132 foreground genes. This is a positive control selected using ribosomal gene nomenclature. It does not estimate pathway significance from expression data. Independent Python traversal verified three projected memberships and exact integer tails for the two among them meeting the size limits.

Use [the GO archive](https://release.geneontology.org/2026-08-05/) with the checksums in [the recorded result](../benchmarks/yeast-go-2026-08-05.json). The [offline validation tool](../tools/validate_go_release.py) accepts the previously acquired `go-basic.obo` and `YEAST-mod.gaf.gz`. No GO files are distributed with this repository.

## Reactome 98 human positive control

The provider's NCBI mapping produced 2,337 pathways and 11,492 human gene identifiers. Compilation took 0.112 s and the index occupied 693,735 bytes. A separate GNU time build recorded 0.11 s and 10,624 KiB peak RSS. With 59 known members of R-HSA-72702 as the foreground, ORA tested 1,226 terms in 0.023 s, including index reopen and JSON output. The check verified pathway membership and exact integer tails for three reference terms.

Since the foreground is a known pathway, this measures mapping and statistical mechanics rather than biological discovery. The resource checksum and raw result are in [the Reactome 98 validation](../benchmarks/reactome-98.json). The [offline validator](../tools/validate_reactome_release.py) accepts the local release mapping. The archive was acquired while the Reactome version endpoint returned 98 before and after download. [Reactome downloads](https://reactome.org/download-data)

## External GSEA fixture

GSEApy 1.3.2 and PyFgsea 0.2.0 were compared with the same 200-gene ranking and three weighted sets of size 14 or 16. The maximum absolute ES difference was 1.11e-16, the maximum absolute NES difference was 0.00934, and the maximum absolute nominal p difference was 0.01064. GSEApy's leading-edge list matched all three native rows. PyFgsea selected its simple estimator for these rows and did not expose leading-edge lists through the checked output.

A single comparison recorded 19.8 ms for the native CLI, 184.5 ms for the GSEApy call, and 21.3 ms for the PyFgsea call. The native time includes subprocess startup and file access, and Python import and fixture preparation are outside the competitor timings. PyFgsea used a smaller NES null sample. These measurements do not establish performance ratios at equivalent accuracy. RSS was unmeasured in this fixture.

On a 24-gene unweighted rare-event example, the exact sign-conditional p-value was 0.00020024. The native multilevel estimate was 0.00016205, compared with 0.00022846 from GSEApy and 0.00008935 from PyFgsea using different seeds. See [raw comparator measurements](../benchmarks/gsea-comparators.json) and the [reproduction script](../tools/validate_gsea_comparators.py).

## Verified KENRICH mmap startup

On Linux x86_64 (Intel Core i7-12700, Rust 1.100.1), the reader verified the pinned yeast GO snapshot with 8,210 sets and 379,883 memberships. Across five paired runs on the same sealed in-memory file, median open time was 139.47 ms for owned loading and 128.57 ms for mmap. Process peak RSS was 122,216 KiB and 124,104 KiB respectively. The mmap path avoided copying the membership arrays, but process peak RSS was higher in this workload. Both readers still read and validate all sections and decode the ontology.

To reproduce, compile an aligned KENRICH snapshot from the pinned inputs above, build `cargo build --release --example kenrich_open`, and run `python3 scripts/benchmark/kenrich_open.py target/release/examples/kenrich_open yeast.kenrich` on Linux. This is a warm sealed-file comparison. It does not predict cold-storage behavior or RSS across several processes. [Raw measurements](../benchmarks/kenrich-mmap-yeast.json)
