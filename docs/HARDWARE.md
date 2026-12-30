# Hardware and resource use

The supported design baseline uses x86_64 with OS-enabled AVX2 or aarch64 with NEON, with at least 4 GiB RAM. Apple Silicon starts at M1. Rust feature detection precedes dispatch; builds avoid global architecture flags that could execute optional instructions before checks.

AVX2 bitmap intersection loads 256-bit chunks and combines nibble population counts. NEON intersects 128-bit chunks and sums byte population counts. Scalar tails handle partial chunks. A sparse term uses exact ordered intersection with a binary-search path for asymmetric sizes. Dense term and universe bitmaps use a simple density heuristic. It is an engineering default pending crossover measurements. There is no independent SSE or general scalar compatibility backend.

The runtime uses owned, size-limited snapshot sections and worker-local scratch. GSEA retains one sorted permutation vector per active size worker and bounds multilevel particles and evaluations. ORA retains result rows and gene evidence across groups. The GSEA CLI memory limit checks estimated worker-private null scratch. Process-wide RAM and cgroup limits are not automatically enforced. Worker counts are explicit and can increase retained memory. Set a suitable thread count for workload and host memory.

AVX2 was exercised against a bit-level oracle on Linux. Linux aarch64, Windows x86_64 MSVC, and macOS aarch64 were cross-checked for compilation with Rust 1.100.1. The [0.2.0 run](VALIDATION_0.2.0.md) exercised NEON on macOS arm64. Linux arm64, Windows and numerical agreement across architectures still require runtime checks.
