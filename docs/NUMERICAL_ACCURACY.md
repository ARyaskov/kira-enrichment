# Numerical accuracy

Terms and overlaps are exactly reproducible for valid inputs. Probabilities and scores use IEEE-754 double precision. Log probabilities are retained whenever representable in the engine and are the sort and significance keys. JSON uses null for unavailable values. ORA marks infinite sample odds ratios explicitly. GSEA reports permutation resolution and multilevel failure states.

The independent SciPy differential checks use tolerances of 5e-12 for ordinary probabilities and 2e-9 for log probabilities. These are local fixture checks. Native aarch64 and cross-architecture floating-point tolerances are unverified. Seeded GSEA test outputs are identical across tested thread counts on the same host.
