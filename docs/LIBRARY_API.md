# Public library surfaces

## Database

Build with `DatabaseBuilder::build_budgeted(bytes)` or `build()` and save with `Database::save`. Builder source inputs belong to the caller. `Database::open` chooses owned sections. `Database::open_access(path, mode)` accepts `auto`, `owned` or `mapped`. Use `open_budgeted(path, mode, bytes)` for a preflight check. All use the [same layout](KENRICH_FORMAT.md). `access_mode`, `access_fallback`, `file_sha256`, `resident_bytes` and `mapped_bytes` describe the actual handle. Call `validate()` for exhaustive validation including graph semantics.

`Database::open_selective(path, mode, plan)` returns a query handle. Plans include `summary`, `dictionary`, `terms`, `members` and `ontology`. Consult `verified_sections()` for coverage. A successful inspection gives no assurance about unread sections. A graph error propagates through `ontology()?`. A successful `None` means the snapshot has no graph.

Canonical keys are local to the assigning handle. Resolve identifiers exactly through `resolve` or `resolve_required`. Use `collection_range` and `term_ordinal` for ordered lookup. Forward lists are borrowed via `sets()[ordinal].members.as_ref()`. Inverse lists use `postings(gene)`. A dense `bitmap(ordinal)` is optional. Use the canonical gene name when exporting any evidence.

## Queries and diagnostics

```rust
use kira_enrichment::{Database, GeneUniverse, OraOptions, OraExecution, OraProjection};

fn analyze() -> kira_enrichment::Result<()> {
    let db = Database::open_budgeted("fixture.kenrich", "auto", 512 << 20)?;
    db.validate()?;
    let ids = (0..db.gene_count() as u32).collect();
    let universe = GeneUniverse::new(&db, ids)?;
    let options = OraOptions::default();
    let plan = OraProjection::new(&universe, &options)?;
    for name in ["g1", "g2"] {
        let gene = db.resolve_required("fixture", name)?;
        let (rows, profile) = plan.analyze(&[gene], &options, &OraExecution::default())?;
        println!("{} rows, {} workers", rows.len(), profile.workers);
    }
    Ok(())
}
```

`ora` and `ora_batch` collect rows. The batch API admits all retained groups before scheduling. For long sequences use `OraProjectionCache::get`, `OraWorkspace` and `analyze_reusing`, consuming each result before requesting the next. `ora_profiled` and `ora_batch_profiled` expose work counters. `gsea::gsea_profiled` accepts `Projection::Auto` and `EdgePolicy::All` for ordinary full evidence. Use `gsea::diagnose_multilevel` for controlled route studies. Keep unresolved, underflow and zero states distinct.

Use the [streaming bundle example](EXECUTION.md) for a shared execution budget. `stats::fisher` and `stats::adjust` remain independent entry points. `interpretation::write_network_graphml` and `write_ora_report` accept a writer. The hardware error for an unsupported analysis host is `Error::UnsupportedHardware`.

The separate unsafe `Database::open_mapped_immutable` entry point requires the caller to keep the entire opened file immutable, including through every other descriptor and alias, until the last cloned view has been dropped. The safe CLI never uses that entry point.
