# Multiple-testing families

The library implements BH, BY, Bonferroni, Holm, Hochberg, and explicit unadjusted output. Input and output are natural log probabilities. BH and BY use reverse cumulative minima. Holm uses forward cumulative maxima and Hochberg uses reverse cumulative minima with familywise factors. Use the procedure appropriate to the dependence structure and statistical objective.

The native ORA default is one family per foreground and background pair over all selected collections. A per-collection mode splits only by collection, before inspecting results. Comparative ORA can instead apply one correction across eligible group/term pairs. Native GSEA adjusts jointly across all projected, size-eligible sets. An unresolved GSEA result occupies its family position using p=1 internally and retains a missing output probability.

The significance cutoff is applied after correction. Simplification and network generation retain adjusted values from the original family. Reported adjusted p-values are labeled as such. Storey q-values and classical pooled NES-based GSEA FDR are unavailable.
