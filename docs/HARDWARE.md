# Hardware and resource use

Production analysis requires x86_64 with OS-enabled AVX2 or aarch64 with NEON. Apple Silicon starts at M1. Hardware detection creates a capability with private construction. Dispatch checks bitmap dimensions and total bit count before reaching a target-specific function. The build uses ordinary target flags. Scalar traversal is used for sparse lists, exact bit enumeration and vector tails.

## Bitmap operations

AVX2 intersects four u64 words per vector. It counts low and high nibbles with shuffle tables and adds byte sums into u64 lanes. Each chunk adds at most 64 to a lane. NEON intersects two u64 words and widens the sum of 16 byte counts. Each vector contributes at most 128. The public dimension bound ensures the total fits usize. Vector loads stay inside complete chunks and support unaligned vector starts. Set-bit enumeration masks the final word to the logical gene count.

The index retains a mask only for a term with at least 512 members and at least four members per bitmap word, with a 32 MiB bitmap payload limit. The storage rule is deterministic across hosts. Projecting the background or counting a foreground uses the same stored masks. The foreground builds the selection once and visits 32 consecutive masks per batch when present. Evidence can enumerate the bitmap intersection after posting accumulation. Sparse evidence uses sorted list intersection.

ORA projects an entire dictionary from term cardinalities. For partial backgrounds it estimates work from posting degree, list lengths, bitmap width and the cost of traversing the complement. Sorted intersections use an ordered merge or binary searches for skewed lengths. Sparse foreground accumulation touches only the selected postings and resets only nonzero counters when reusing a workspace. The planner weighs a bitmap word as two work units and uses the order-of-growth cost of sorted traversal. For projection it considers two work units per sorted comparison, since each can branch. The estimates are deterministic and apply across supported backends. The examples below measure individual paths with identical full evidence.

## Native Apple M1 observations

The plan fixture has 8,192 genes, 240 terms and 120 stored dense masks. It mixes short lists with lists covering one eighth or one half of the dictionary. The benchmark discards its first sample, rotates strategy order and records seven samples per strategy and shape. It checks a shared digest of all scientific rows outside the timed region. Timings use a prebuilt in-memory handle, one requested worker and an already projected background for repeated queries. [Raw ORA plan measurements](../benchmarks/ora-plan-crossover.json).

| Background genes | Foreground genes | Auto count, microseconds | Auto repeated query, microseconds | Sorted repeated query, microseconds | Bitmap hybrid repeated query, microseconds |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 4 | 2.5 | 93.4 | 112.8 | 165.0 |
| 4,096 | 64 | 6.4 | 283.5 | 958.6 | 302.5 |
| 4,096 | 512 | 35.7 | 1,498.7 | 2,637.4 | 1,599.1 |
| 4,096 | 2,048 | 128.2 | 3,387.0 | 5,163.6 | 3,492.0 |
| 8,184 | 64 | 5.4 | 225.5 | 830.9 | 245.1 |
| 8,192 | 32 | 3.4 | 102.6 | 410.5 | 126.7 |
| 8,192 | 4,096 | 184.4 | 2,938.1 | 5,428.1 | 2,970.8 |

The 8,184-gene background scanned 299 excluded postings and projected in 22.6 microseconds. The forced sorted projection took 1,536.8 microseconds. In the 4,096-by-512 case, forced bitmap projection took 206.4 microseconds and forced postings took 150.0. The automatic projection chose the bitmap hybrid and took 202.7. On the smallest foreground, direct posting forcing took 81.7 microseconds for the repeated query. Planning and result construction matter at this scale. The automatic planner and the forced bitmap hybrid both use sorted intersection on terms without masks.

An isolated bitmap example tests 32 consecutive masks with one-word vector offsets and pitches of 16, 128, 1,024 and 8,192 u64 words. With dense selections the fused NEON batch took median 0.139, 0.913, 8.195 and 70.880 microseconds per batch. Writing a temporary intersection and then counting it took 0.262, 1.392, 13.453 and 159.568 microseconds. Allocation is outside timing. Both paths verify equal integer counts on every sample. These native measurements cover NEON. AVX2 throughput requires a native x86_64 host. [Raw bitmap measurements](../benchmarks/bitmap-kernels.json).

```sh
cargo build --release --locked --example ora_plans --example bitmap_overlap
target/release/examples/ora_plans --repetitions 7 > ora-plans.json
target/release/examples/bitmap_overlap --repetitions 7 > bitmap-kernels.json
```

## Dependency and resource boundaries

The inspected `kira-simd` 0.1.0 dispatch covers byte matching and numeric operations. It has no guarded, equal-width u64 bitmap overlap primitive. `kira-matrix-core` offers a borrowed compressed sparse view with validated offsets, indices and a parallel value buffer. The incidence relation here has no values and uses two linked directions and checksummed sections. `kira_kv_engine` 0.13.2 offers static lookups including explicit stored-key verification. Mapping its slots to canonical ordinals would add another index and maintain a second identity scheme. The snapshot uses exact lexical dictionary lookups and builds without these dependencies.

Aim for a host with at least 4 GiB RAM. The memory budget accounts for managed analysis allocations and caps admitted workers. Every ORA worker uses a private, bounded fixed-margin cache, and a collected batch retains caller-owned result rows. A request-bound projection cache compares whole canonical backgrounds and database identity in addition to its hash. Mapped virtual bytes, page cache, allocator slack and thread stacks have separate resource costs. [Execution resource model](EXECUTION.md).

The native suite exercised odd word offsets, mismatched dimensions, all-one vectors, partial lengths, end-of-map loads and a simulated missing hardware capability on macOS arm64. Historical Linux AVX2 validation and the pinned toolchain details are in the [original 0.2.0 report](VALIDATION_0.2.0.md).
