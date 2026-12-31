# Measured benchmarks

## Reproduce the paired comparison

Run from the repository root with Bash, the pinned Rust compiler and Python 3.11 or newer on a POSIX host. The two release directories must contain the CLI and the measurement examples. Each executable builds its own snapshot from identical inputs. Source files remain outside the tree. A full Git history containing the baseline object is required for the archive step.

```bash
set -euo pipefail
work="$(mktemp -d)"
mkdir "$work/base"
git archive 569a25131b5c6201025648a39192f968cc137c2c21a81f137b837aca3645b891 | tar -x -C "$work/base"
(cd "$work/base" && cargo build --release --locked --examples --bins)
cargo build --release --locked --examples --bins
pair=(python3 -B scripts/benchmark/paired.py --baseline "$work/base/target/release"
      --candidate target/release --candidate-revision "$(git rev-parse HEAD)")
"${pair[@]}" --output "$work/smoke.json"
"${pair[@]}" --full --output "$work/paired.json"
python3 -B scripts/benchmark/run.py "$work/current.json" --repetitions 7
```

With licensed local resource files, add `--controls-dir "$RESOURCES"` to the full command. That directory must contain `go-basic.obo`, `YEAST-mod.gaf.gz` and `NCBI2Reactome.txt`. The harness rejects any difference from the pinned [GO](../benchmarks/yeast-go-2026-08-05.json) and [Reactome](../benchmarks/reactome-98.json) SHA-256 values. The recorded full run included those controls. Use `--cpu` and `--ram-bytes` if the host prevents sysctl reads. A manual dispatch of the benchmark workflow runs the synthetic suite on the native POSIX matrix. Normal tests exercise deterministic regressions without timing thresholds.

## Native Apple M1 results

The [seven-repetition example run](../benchmarks/current-m1.json) complements the matched experiments. The [raw paired observations](../benchmarks/paired-m1.json) contain 50 cases, the two sets of release binary hashes, exact command vectors with path substitutions, fixture hashes, section sizes, first-process samples, individual measurements and untimed profiles. The host was an eight-core Apple M1 with 8 GiB RAM on macOS arm64 and rustc 1.100.1. The baseline was clean 569a2513. The candidate was the performance working tree on that revision. File-backed runs used ordinary local files and owned access. The library GSEA example constructs a database in memory.

Each case uses one warmup pair, alternating order and seven measured pairs for short runs or three for heavy runs. Values below are medians. The raw data also includes MAD, ranges and median within-pair ratios. Throughput counts groups per second for grouped analyses and operations per second for single-process operations. Example analysis times exclude fixture construction and serialization. RSS always covers the entire child process, including setup. CLI wall time includes launch, verification, computation and output. The driver decodes output and checks canonical row hashes outside timing. SCG compares all three result arrays. The library examples retain their own numerical checks. Independent tests compare complete rows and diagnostics. First process means first touch in that case, with no cache eviction. Driver memory, hardware counters, controlled cold opens and native macOS PSS are unavailable.

| Case | Pairs | Before / after ms | Before / after rate | Before / after RSS KiB | Candidate workers |
| --- | ---: | ---: | ---: | ---: | ---: |
| `single` | 3 | 3.86 / 3.67 | 259.3 / 272.6 | 38848 / 41920 | 1 |
| `ora_1` | 7 | 115.49 / 111.38 | 277.1 / 287.3 | 64640 / 68544 | 1 |
| `ora_4` | 7 | 34.18 / 32.32 | 936.1 / 990.2 | 69248 / 69040 | 4 |
| `gsea_1` | 7 | 106.94 / 106.72 | 9.4 / 9.4 | 18976 / 19776 | 1 |
| `gsea_4` | 7 | 44.30 / 30.95 | 22.6 / 32.3 | 18992 / 19984 | 4 |
| `ora_dense` | 7 | 9.61 / 9.17 | 104.0 / 109.0 | 7328 / 5600 | 1 |
| `rank_multilevel` | 7 | 8.49 / 8.31 | 117.7 / 120.3 | 4496 / 4816 | 4 |
| `gsea-multilevel_8` | 7 | 34.87 / 29.48 | 229.4 / 271.4 | 6960 / 5680 | 4 |
| `per-group_1024` | 3 | 210.93 / 100.58 | 4854.7 / 10180.8 | 120688 / 10544 | 1 |
| `global_1024` | 3 | 248.60 / 176.05 | 4119.1 / 5816.4 | 121168 / 12208 | 1 |
| `spill_1024` | 3 | 223.67 / 482.77 | 4578.2 / 2121.1 | 121216 / 12016 | 1 |
| `scg_split` | 7 | 9.14 / 8.95 | 109.4 / 111.7 | 4464 / 5120 | n/a |
| `yeast_build` | 3 | 674.30 / 691.50 | 1.5 / 1.4 | 158304 / 124464 | n/a |
| `yeast_inspect` | 7 | 51.93 / 4.35 | 19.3 / 229.8 | 40320 / 4224 | n/a |
| `yeast_validate` | 3 | 132.00 / 154.22 | 7.6 / 6.5 | 118704 / 116368 | n/a |
| `yeast_ora` | 3 | 190.83 / 173.63 | 5.2 / 5.8 | 136528 / 117216 | 1 |
| `reactome_build` | 3 | 132.59 / 137.96 | 7.5 / 7.2 | 12480 / 13392 | n/a |
| `reactome_ora` | 3 | 17.60 / 14.09 | 56.8 / 71.0 | 14448 / 7056 | 1 |

The 32-query ORA example keeps one handle and projects once. The other 31 requests hit the cache. Its first foreground scanned 6,606 postings, touched 2,483 terms and retained all 4,000 eligible rows. The simple GSEA fixture shares one null across terms of each size. The 1, 2, 4, 8, 12 and 16 requested workers were admitted for both repeated examples. The small 16-term comparison requested four and used one. [Forced plans and SIMD](HARDWARE.md) compare sparse, dense, mixed and partial-universe kernels independently. The dense end-to-end fixture selected postings. Its gain cannot be attributed solely to vectorization.

The large comparison uses 1,024 groups with 160 genes and 16 terms each. It recorded 1,023 cache hits after the first projection. Default global adjustment kept the probability sort in memory and wrote 6,917,120 bytes of replay data. Forcing 512-byte sort buffers produced a spill, 12,160,000 total scratch bytes written and a 7,435,392-byte scratch high-water mark. The same scientific row hash matched all runs. The profile accounts for scheduled cache capacity separately from actual process memory. Minor faults fell from 8,286 to 983 under default global correction. No drop in RSS is claimed for every workload.

## Costs and regressions

The synthetic 4,000-term file grew from 2,842,908 to 5,149,440 bytes. The one-worker median build, save and open times changed from 191.73, 19.99 and 4.24 ms to 194.03, 30.10 and 9.52 ms. The extra 17.7 ms of setup divided by the measured 4.1 ms saving per 32-query batch suggests about five batches to amortize setup on this fixture. This estimate depends on the foreground mix and storage. The yeast file grew from 39,356,668 to 40,999,735 bytes. The new reverse keys, reverse offsets and dense words occupied 1,519,532, 56,776 and 119,880 bytes. Reactome grew from 693,732 to 1,050,048 bytes. The additional sections also increase some process peaks.

The full yeast validator took 16.8% longer. It checks the exact transpose, masks and graph, while inspection can skip untouched sections and reduced median minor faults from 2,742 to 487. Small mixed inspection and validation lost 11% and 8% respectively, each below 0.5 ms absolute overhead. Reactome validation lost 5.4%. The single-group global path paid about 0.32 ms for admission, separate correction and replay. The 512-byte forced sort splits sixteen thousand hypotheses into hundreds of runs and performs two bounded merges. It is deliberately slower than the default. Full records fitting an existing read buffer now decode directly from it. Longer records use incremental decoding. See [execution](EXECUTION.md). Shared-host variability makes regression review more useful than an absolute timing gate.

[Sealed Linux arm64 results](KENRICH_FORMAT.md) give the staging cost, true mapped access and private/PSS measurements for 1, 2 and 4 readers. The [R comparison](EXTERNAL_PERFORMANCE.md) separates initialization from analysis. See the [validation matrix](PERFORMANCE_VALIDATION.md) for release gaps, calibration and exact positive controls. The Intel figures below are historical. No new native AVX2 measurement was available.

## Earlier Intel observations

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

## Historical Linux startup

On Linux x86_64 (Intel Core i7-12700, Rust 1.100.1), the reader verified the pinned yeast GO snapshot with 8,210 sets and 379,883 memberships. Across five paired runs on the same sealed in-memory file, median open time was 139.47 ms for owned loading and 128.57 ms for mmap. Process peak RSS was 122,216 KiB and 124,104 KiB respectively. The mmap path avoided copying the membership arrays, but process peak RSS was higher in this workload. Both readers still read and validate all sections and decode the ontology.
