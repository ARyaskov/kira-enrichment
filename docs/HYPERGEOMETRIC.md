# Hypergeometric probabilities

The support is max(0, n + K − N) through min(n, K). At adjacent counts, the probability ratio is ((K−x)(n−x))/((x+1)(N−K+x+1−n)). The engine locates a mode in integer arithmetic, assigns it relative log mass zero, then walks the support outward. Log-sum-exp normalizes the selected tail by the total relative mass.

This method avoids subtracting two large log-factorial sums and avoids taking one minus a rounded cumulative probability. Finite log probabilities remain available when a probability underflows to zero. Runtime grows with the exact support. Full log-tail tests compare implementation output with arbitrary-size integer binomial coefficients.
