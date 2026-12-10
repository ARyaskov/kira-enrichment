# Gene universes

An analysis uses an explicit eligible gene list. For ORA it might be the tested differential-expression family or the set of reliably measured genes, depending on the scientific question. For GSEA it is the exact set of genes eligible for the ranked statistic. Record why genes were eligible and carry that definition into each comparison.

The effective universe retains mapped eligible genes even when no selected set annotates them. Provide a canonical catalog or map those IDs in the snapshot. An ORA foreground outside the universe produces an error. Duplicate canonical keys are collapsed in the universe and foreground. The ranker rejects duplicate canonical ranked genes.

Top-N markers, significant genes alone, and genes present in the annotation file can represent different populations. ORA assumes exchangeability within its supplied universe and does not control for length, expression, detection frequency, or selection bias. External software may choose an annotated-only background. To reproduce that policy, explicitly construct and document the background list.
