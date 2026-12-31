# Execution limits and streaming

The CLI accepts `--memory-limit MIB`, `--scratch-limit MIB`, `--temp-dir PATH` and `--profile-json PATH`. The default resident limit is 512 MiB and the default scratch quota is 4 GiB. A scratch limit of zero disables spill. Specify an existing parent for private scratch files. The directory is created only if a workload spills. A quota applies to current scratch bytes across the request, including overlapping merge inputs and outputs. The profile also records cumulative scratch reads and writes. Overwriting an existing record counts as I/O without increasing the required storage.

The resident limit is a managed-allocation estimate. It includes reservations for snapshot backing and decoded records, checked workspace estimates, cached projections, bounded sort buffers and scratch I/O. A shared `Execution` instance coordinates cooperating reservations. Any read-only mapped bytes, faulted pages, system file cache, stacks and allocator overhead are outside its resident accounting. Operations that hand a complete vector to their caller require caller-owned memory. A caller retaining successive comparison values from the streaming interface must account for them separately. Bundle validation retains the manifest and per-contrast audit metadata until the returned report is released.

Bundle execution works on one contrast at a time. It admits a conservative allowance per input gene before parsing the artifact tables, checks their digests while parsing the same streams and reuses ORA projections across equal universes. Budget errors name the phase and state the available limit and estimated requirement. ORA chooses its available worker count within the phase budget. GSEA preserves each size group's original random stream and lowers concurrency when the scratch budget cannot accommodate all requested workers. A required input or inference phase that exceeds its minimum budget fails explicitly.

## Exact correction across groups

Local comparison analysis passes one complete group to its output sink. Global analysis spools rows in emission order and stores one compact log probability and ordinal per hypothesis. ORA and GSEA have separate families. An unresolved GSEA hypothesis contributes a neutral log probability of zero and keeps its missing values on replay. A finite log probability with an ordinary value that underflows remains resolved. Global bundle results retain their existing zero representation when exponentiating a finite adjusted log underflows.

A family fitting its sort buffer is adjusted in memory and restored to input order in place. An external family writes 16-byte little-endian records and creates progressively larger sorted runs by merging adjacent batches. The sweep shares the arithmetic and tie order of the in-memory correction. Holm uses increasing probability order and the other ordered methods use decreasing probability order. None and Bonferroni can stay in ordinal order. The external ordered methods write a second sequence of bounded runs to restore original ordinals. Merges require two input descriptors and one output descriptor. Other live streams can remain open alongside a merge. The number of retained run descriptors is bounded by the number of bits in a row ordinal. Temporary bytes and I/O increase with the number of merge levels.

A separate result stream retains up to one thirty-second of the resident limit, capped at 1 MiB, before spilling. Replay uses typed serialization and reads at most one comparison value at a time. It does not rerun a stochastic procedure. Exact floating-point round trips preserve serialized scientific values within the current host. On successful execution, controlled cancellation and propagated errors, owned scratch files are unlinked as their handles are released. Abrupt process termination that bypasses Rust destructors can leave an incomplete scratch directory. Scratch files are private intermediates. Result publication and output directory staging remain the output sink's responsibility. Stdout consumers can observe partial bytes if writing fails.

`--evidence all` includes complete supporting genes and leading edges. `significant` includes them on rows that pass the final correction cutoff. `none` omits this evidence on every result. The omission marker distinguishes an omitted list from a genuinely empty list. The policies leave tested hypotheses, statistics and adjustments unchanged.

## Library streaming

Create one execution budget per independent request. Use the callback to write each comparison to a staging area. The returned validation report confirms that all input contrasts passed. Publish the staging area only after this call and the output writer finish successfully.

```rust
use std::path::Path;
use kira_enrichment::{
    Database, OraOptions,
    bundle::{self, Direction, Options, Selection},
    execution::{EvidencePolicy, Execution, ExecutionOptions},
};

fn analyze(bundle_dir: &Path, snapshot_path: &Path) -> kira_enrichment::Result<()> {
    let execution = Execution::new(&ExecutionOptions {
        memory_limit_bytes: 256 * 1024 * 1024,
        evidence: EvidencePolicy::Significant,
        significant_cutoff: 0.05,
        ..ExecutionOptions::default()
    })?;
    let db = Database::open_budgeted(snapshot_path, "auto", execution.available_bytes())?;
    db.validate()?;
    let options = Options {
        ora: Some((Selection {
            max_marker_padj: 0.05,
            min_abs_log2fc: None,
            direction: Direction::Split,
            exclude_undefined: false,
        }, OraOptions::default())),
        gsea: None,
        ora_threads: 4,
        global: true,
        strict_universe: true,
        contrasts: vec![],
    };
    let audit = bundle::execute_with_execution(bundle_dir, &db, &options, &execution, |group| {
        // Replace this inspection with a write to private output staging.
        let _ = (group.direction, group.family_size);
        Ok(())
    })?;
    let _profile = execution.profile();
    drop(audit);
    Ok(())
}
```

The command below forces small correction runs while keeping the same complete evidence and statistical settings. Compare the scientific output with the same invocation omitting the sort-buffer setting. The profile reports whether the adjustment actually spilled.

```sh
kira-enrichment run --bundle scg/enrichment --db pathways.kenrich \
  --method both --max-marker-padj 0.05 --direction split --scope global \
  --adjustment-buffer-bytes 64 --profile-json spill-profile.json --out spill-result
cargo test --offline --locked --test execution_budget
```
