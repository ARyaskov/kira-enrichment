# Matched-input external measurements

The benchmark generates a shared synthetic GMT, a 4,096-gene catalog and a complete signed ranking. ORA uses 3,072 background genes and 108 foreground genes. GSEA uses all 4,096 genes, absolute rank weight one, 1,000 size-matched draws and BH correction. The two engines use seed 42 with independent random-number generators. The ranks are unique small integers, which retain their exact ratios under fgsea's integer weight rescaling.

Independent base R projection, `phyper` and `p.adjust` agreed on all 479 eligible ORA terms including 268 with no overlap. Supporting genes and significance decisions matched. The maximum absolute raw log p error was 2.89e-15. R `fgseaSimple` agreed on all 480 GSEA sizes, signed enrichment scores and ordered leading edges. Maximum absolute ES error was 1.94e-16. All estimates passed the existing pooled-binomial p tolerance and NES tolerance. The largest absolute NES difference was 0.07344 and the largest nominal p difference 0.08473. R and Rust report independent stochastic estimates. [Raw samples and input hashes](../benchmarks/external-performance.json).

| Operation | Native full process, median and range, ms | Warm R with row construction, median and range, ms | Native peak RSS median, KiB |
| --- | ---: | ---: | ---: |
| Upper-tail ORA | 16.54 (12.69 to 24.42) | 154 (113 to 165) | 5,296 |
| Simple preranked GSEA | 73.82 (67.15 to 104.11) | 267 (209 to 335) | 6,784 |

Seven samples followed one warmup for each path on Apple M1, macOS arm64, Rust 1.100.1, R 4.6.2 and fgsea 1.40.0. Native commands use one worker and reopen the same owned snapshot, verify all sections, and emit JSON and profiling. Snapshot build is measured separately. R uses serial BiocParallel and a single process with retained inputs. Package initialization took 3.373 seconds and input loading took 14 ms. Peak R process RSS was 308,240 KiB for both tasks combined. R external serialization records one output per task after all sampled runs. Process CPU times, faults and work sizes are in the raw artifact. Other local validation processes were active during this run. The reported ranges describe these observed timings. A cross-engine speedup ratio would require aligning initialization, result schemas and serialization. PSS was unavailable on this macOS host.

```sh
cargo build --release --locked --bin kira-enrichment
python3 -B scripts/benchmark/external.py --binary target/release/kira-enrichment \
  --revision "$(git rev-parse HEAD)" --output external-performance.json
```

Use the [pinned R environment](../validation/references/README.md) with `jsonlite`, `BiocParallel` and `fgsea` before running the benchmark. The program fails if the matched families or evidence disagree. It also fails if the GSEA p or NES estimates fall outside the existing diagnostic tolerances. Output speed measurements are saved after those checks pass.
