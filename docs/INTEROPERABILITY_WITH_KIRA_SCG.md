# SCG enrichment bundle

This is the normative contract for `kira.scg.enrichment/1`. The [example manifest](../tests/fixtures/scg/manifest.json) and [example contrast](../tests/fixtures/scg/contrasts/c000001/contrast_metadata.json) are real SCG output. The [joint test](../validation/run_scg_e2e.py) checks the column order below, the actual producer, deterministic example, both methods and native file controls. Rust callers use `bundle::validate` and `bundle::execute`. No cross-repository dependency is required.

## Run both programs

Build the two repositories separately and set `SCG`, `ENRICH` and `WORK` as shown in the [validation guide](../validation/README.md). The live test creates the two original synthetic MEX inputs and a matching catalog. Use new output paths. The small catalog contains one eligible unannotated gene. The large catalog covers all 64 original features.

```bash
"$SCG" markers --input "$WORK/live/mex" --metadata "$WORK/live/mex/metadata.tsv" \
  --group-by group --group A --reference B --method welch --top 20 --threads 1 \
  --export-enrichment --taxonomy-id 9606 --gene-id-namespace fixture --out "$WORK/markers"

"$SCG" analyze --input "$WORK/live/large" --initial-min-genes 1 --min-genes-exclusive 1 \
  --initial-min-cells 1 --hvg-top 32 --pca-components 5 --dims 1:4 --neighbors 8 \
  --no-umap --no-h5ad --threads 1 --export-enrichment --taxonomy-id 9606 \
  --gene-id-namespace fixture --out "$WORK/analysis"

BUNDLE="$WORK/markers/enrichment"
DB="$WORK/live/sets.kenrich"
"$ENRICH" validate-bundle --bundle "$BUNDLE" --db "$DB" --strict-universe
"$ENRICH" validate-bundle --bundle "$WORK/analysis/enrichment" --db "$WORK/live/large.kenrich" --strict-universe
"$ENRICH" run --bundle "$BUNDLE" --db "$DB" --method ora --direction split \
  --max-marker-padj 0.05 --min-abs-log2fc 0.25 --exclude-undefined --strict-universe \
  --adjust bh --fdr 0.05 --threads 4 --out "$WORK/ora"
"$ENRICH" run --bundle "$BUNDLE" --db "$DB" --method gsea --gsea-method simple \
  --min-size 1 --seed 42 --permutations 1000 --strict-universe --threads 4 --out "$WORK/gsea"
"$ENRICH" run --bundle "$BUNDLE" --db "$DB" --method gsea --gsea-method multilevel \
  --min-size 1 --seed 42 --strict-universe --out "$WORK/experimental"
"$ENRICH" run --bundle "$BUNDLE" --db "$DB" --method both --contrast c000001 \
  --max-marker-padj 0.05 --direction split --min-abs-log2fc 0.25 --min-size 1 \
  --strict-universe --seed 42 --threads 4 --out "$WORK/both"
```

The two marker projections share the same complete evidence. In this example g1 and g2 are up, g7 and g8 are down, g3, g5 and g6 have zero scores, and g4 has zero variance. The GSEA minimum is explicitly lowered to one to accommodate tiny artificial sets. The default is 15 for GSEA and one for ORA. Simple inference is the default. [Multilevel uncertainty](GSEA_MULTILEVEL.md) remains experimental.

## Layout and identity

Supply the root directory containing `manifest.json`. Only this schema is accepted. The UTF-8 JSON object records `schema`, `producer_version`, `command` (markers or analyze), positive integer `taxonomy_id`, exact `gene_id_namespace`, `configuration` including marker test config and policy, `input` including dimensions and file digests, and ordered `contrasts`. Each entry has a sequential opaque ID starting at `c000001` and an `artifacts` dictionary keyed by the five basenames below. A descriptor contains `path` equal to `contrasts/<id>/<basename>` and lowercase hex `sha256` over file bytes. The manifest is written last. No symlinks, absolute artifact paths, extra contrast files or label-derived paths are permitted. Digests detect changes, they do not authenticate the author. Consume immutable, trusted snapshots.

TSV records use tab delimiters, standard double-quote escaping, exact ordered headers, round-trip finite decimals, lowercase booleans, and empty numeric fields for missing values. JSON uses null. Every ID must be nonempty and unique in its table, except one exclusion per gene and excluded method. Column names in order are:

- `all_tested_genes.tsv` — `gene_id gene_name status statistic log2_fold_change mean_group mean_reference pct_group pct_reference p_value p_adjusted neg_log10_p neg_log10_p_adjusted ora_eligible gsea_eligible selected_for_display z_score u_statistic auroc pvalue_method`
- `gene_universe.tsv` — `gene_id ora_eligible gsea_eligible`
- `ranked_genes.tsv` — `gene_id score`
- `excluded_genes.tsv` — `gene_id method stage reason`

The fifth artifact, `contrast_metadata.json`, records ID, ordered grouping keys, group and reference objects with member label tuples and sizes, kind (pairwise, pooled or one_vs_rest), n_group, n_reference, assay, layer, scale, method, alternative, score_definition, adjustment, family_policy, display_selection, eligibility_policy, counts, exclusions, availability and complete=true. The group and reference are disjoint. A rest reference explicitly lists its members. The first integrated partition supplies the actual grouping. The orientation is always `group_minus_reference`.

## Scientific invariants

* All-tested evidence precedes detection, effect, direction and display limits. Status is `ok`, `insufficient_observations`, `zero_variance` or `invalid_input`. A display flag can be true on an undefined row. Wilcoxon records U, AUROC, the signed centered z-score and the p-value method when defined. Continuity correction affects the relevant probability calculation. Welch records a signed t statistic. Raw U cannot serve as a score.
* ORA eligibility requires a successful test with defined probability. GSEA also requires a finite signed statistic, including zero. The union carries independent masks. Rankings include exactly the latter subset once in descending order with bytewise gene-ID tie breaks. Inference uses canonical database ID tie breaks. The reader preserves all eligible unannotated genes and fails on unknown, ambiguous or colliding mappings. Alias projections must be injective. No species or namespace inference is performed.
* The exclusion stage is `eligibility`. Reasons are the failed status, `undefined_p_value` or `unavailable_signed_statistic`. Empty, singleton and constant rankings have declared reasons `no_eligible_genes`, `insufficient_eligible_genes` and `constant_ranking`. An unavailable ranking still carries its complete eligible rows.
* Counts separate attempted tests, valid tests, adjustment denominator, ORA and GSEA eligibility, and display selection. BH or Bonferroni may use all genes or only defined tests. A zero with finite negative log10 denotes underflow. A zero with no finite log denotes an exact boundary. Ordinary probability and log must agree to 1e-9 in natural logarithms, allowing one subnormal step at underflow. The baseline checks artifact integrity, identity, masks, signed values, exclusion reasons and counts. Strict mode additionally reconstructs the complete log adjustment family, padding undefined slots with neutral p=1 for the all-genes denominator.
* ORA requires upstream adjusted probabilities and an inclusive `--max-marker-padj` in [0,1]. Evidence is checked in order of missing adjusted probability, missing required effect, probability cutoff, absolute effect cutoff, then direction. `--exclude-undefined` counts missing evidence instead of failing. A wholly absent required column of evidence is an error. Finite normal probabilities preserve exact threshold equality. Direction both pools qualifying rows, including zero. Up and down use strictly positive and negative log2 fold change. Split produces both foregrounds on one background. No mean-difference substitution is made.
* Repeat `--contrast` to restrict execution in manifest order. Every contrast is validated. Pathway correction defaults to one family per method, contrast and direction. `--adjust-scope per-collection` subdivides ORA. `--scope global` pools selected comparisons separately per method and conflicts with per-collection correction. Eligible zero-overlap terms remain in ORA. Unresolved GSEA hypotheses occupy neutral slots while estimates stay absent. A finite log survives probability underflow. The FDR cutoff applies to pathway results only.

## Results

A successful run renames one staged directory into its fresh destination. The root contains summary.json, provenance.json, pipeline_step.json, index.json, pathway_by_group.tsv and significant_pathway_occurrence.json. Follow each index path to `contrasts/<id>/<method>/<direction>/`. The directory holds summary.json, results.json, effective_universe.tsv and report.html. ORA adds foreground.tsv, all_tested_terms.tsv, significant_terms.tsv, themes, narrative, network and dot plot. GSEA adds results.tsv, significant_pathways.json and leading_edge.tsv. Group occurrence is descriptive. It does not test differences between groups.

The index distinguishes `ok`, `empty_foreground`, `no_eligible_terms`, `no_significant_terms`, `unavailable` and `unresolved`. An empty foreground skips testing. Fully empty or explicitly unavailable runs publish a diagnostic result and exit zero. Contract, configuration or execution errors exit nonzero. Single ORA uses one worker, split ORA uses up to two and GSEA uses at most the number of tested set sizes. Split timing covers both concurrent jobs. The null workspace limit excludes the database, ranking and retained results. Global correction retains selected comparison results until all families can be corrected.
