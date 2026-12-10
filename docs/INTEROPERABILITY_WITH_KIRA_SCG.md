# Interoperability with kira-scg

The following upstream contract was inspected in the local `kira-scg` checkout at `3b7c934590958acc74d05f096b292464267be9c5`, package version 0.2.0. The public default branch matched this revision during validation on December 10, 2026. The source references are `src/commands/markers.rs`, `src/markers.rs`, `src/cli.rs`, `src/de/welch.rs`, `src/de/wilcoxon.rs`, and `docs/MARKERS.md`.

## Marker output

The `markers` command writes `markers.tsv`, `summary.json`, and `pipeline_step.json`. The table has these columns, in order.

```text
gene_id  gene_name  group  reference  n_group  n_reference  mean_group  mean_reference  log2_fold_change  pct_group  pct_reference  statistic  u_statistic  z_score  auroc  p_value  p_adjusted  rank  status
```

The actual delimiter is a tab. Each row represents one gene in a group/reference contrast. For one-vs-rest, the reference label is `rest`. Multiple grouping columns are represented as JSON-array labels. Preserve the combination of group and reference when processing multiple contrasts.

`summary.json` records group metadata, tested-gene and selected-marker counts for each contrast, and metadata matching. `pipeline_step.json` records the source, expression scale, normalization, marker configuration, and the testing-family definition. The upstream command writes each file atomically. `rank` is the selected marker's ordinal under the configured ranking policy and does not itself encode a signed gene-level statistic.

Upstream collects defined gene p-values separately for each contrast and corrects that family before applying detection, effect, direction, or top-N filters. The default correction is Benjamini-Hochberg, and Bonferroni and unadjusted p-values are also available. Undefined p-values are excluded from the correction family. `--min-pct`, `--min-log2fc`, `--direction`, and `--top` may reduce the exported marker table. A selected table must not be treated as the testing universe.

## ORA input

Provide a foreground selected from the marker table and an explicit universe of eligible genes in the same identifier namespace. Ensure that both correspond to the intended contrast and assay. The universe must be defined independently of a top-N or thresholded marker export. Retain the original marker directory and metadata for provenance, including the filters used to create it.

Run the marker-directory adapter with the explicit universe.

```bash
kira-enrichment run --markers markers/ --universe gene_universe.txt \
  --db pathways.kenrich --direction up --out enrichment/
```

`--markers` accepts a marker file or a directory, and direction is `both`, `up`, or `down`. The adapter accepts KENRICH databases. The `up` and `down` filters use the sign of a finite fold change, while `both` retains all exported rows together. A synthetic end-to-end test exercises upstream-format marker TSV, array labels in the summary, and one-vs-rest references. A biological upstream run remains unverified.

## Complete signed rankings

GSEA requires a complete eligible signed ranking, with one value per canonical gene. `kira-scg` exports signed Welch statistics and Wilcoxon z-scores in the `statistic` column where defined. The Wilcoxon U statistic is not a signed value. The default `rank` orders selected markers by adjusted p-value, and with `--direction both` the statistic, fold-change, and AUROC ranking options order by magnitude. Reconstruct a signed ranking from the chosen numeric value only after verifying completeness, direction, finite values, unique identifiers, and the intended eligible universe.

An explicit complete RNK file and universe are the intended alternative when marker output is truncated or lacks the desired score.

```bash
kira-enrichment gsea --ranking complete.rnk --universe gene_universe.txt \
  --db pathways.kenrich
```

Do not invent scores for missing genes. Defined test statistics can be absent for zero-variance or otherwise unavailable tests. A complete eligible ranking requires a documented treatment of such genes, not fabricated values. Verify the selected score's orientation and eligibility criteria before analysis.

## Proposed upstream artifacts

For a stronger machine-verifiable contract, upstream could provide `all_tested_genes.tsv`, `ranked_genes.tsv`, `gene_universe.tsv`, and `contrast_metadata.json` with a shared contrast identifier, species and identifier namespace, eligibility and exclusion reasons, signed statistic definition and orientation, completeness, selection parameters, and source provenance. These filenames are proposals and are not assumed to exist. Completeness needs a defined eligible universe and explicit handling of unavailable statistics. The existing summary count alone does not enumerate the universe.

`kira-scg` pseudobulk writes gene-by-sample counts, sample and gene axis files, and provenance as documented in its `docs/PSEUDOBULK.md`. Differential analysis of independent biological samples is a separate step that can produce gene lists or complete rankings for enrichment. Cell-level marker discovery is exploratory and does not by itself provide condition-level replicate inference.
