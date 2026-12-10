# Adaptive multilevel inference

The experimental multilevel method uses simple permutations first. For rare-event tails it estimates the same sign-conditional probability with sequential Monte Carlo. A pilot defines strict score levels independently of the estimating replicates. The estimator multiplies conditional survival fractions in log space. Within each level, multinomial resampling and lazy symmetric swaps produce restricted transitions. The final event includes scores equal to the observed score.

Estimates carry levels, evaluation counts, reuse, probability and log probability, and uncertainty when available. The reported log uncertainty is a delta-method estimate from independent replicates. It is not fgsea's log2err. Budget exhaustion, a stalled pilot, and insufficient precision produce an explicit unresolved status.

Exact enumeration and one repeated rare-tail synthetic scenario have been checked. One sign-conditional rare-tail scenario was also compared with GSEApy and PyFgsea. R fgsea comparison, GSEA FDR calibration, and general interval coverage remain release requirements.
