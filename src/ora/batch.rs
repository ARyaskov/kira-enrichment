use std::{
    collections::HashSet,
    sync::{
        Mutex,
        atomic::{AtomicBool, AtomicUsize, Ordering},
    },
};

use super::*;

/// Analyze multiple foreground/universe pairs in input order.
pub fn ora_batch<'a, M: AsRef<[GeneId]> + Send + Sync>(
    jobs: &[(&GeneUniverse<'a, M>, &[GeneId])],
    options: &OraOptions,
    threads: usize,
) -> Result<Vec<Vec<OraResult<'a>>>> {
    let execution = OraExecution {
        threads,
        ..OraExecution::default()
    };
    Ok(ora_batch_profiled(jobs, options, &execution)?.0)
}

type BatchResults<'a> = (Vec<Vec<OraResult<'a>>>, OraBatchProfile);

/// Collects all results in input order. Use single-plan analysis and a
/// streaming sink for large families with evidence.
pub fn ora_batch_profiled<'a, M: AsRef<[GeneId]> + Send + Sync>(
    jobs: &[(&GeneUniverse<'a, M>, &[GeneId])],
    options: &OraOptions,
    execution: &OraExecution,
) -> Result<BatchResults<'a>> {
    execution.validate()?;
    if jobs.is_empty() {
        return Ok((Vec::new(), OraBatchProfile::default()));
    }
    if let [(universe, foreground)] = jobs {
        let (rows, profile) = ora_profiled(universe, foreground, options, execution)?;
        return Ok((
            vec![rows],
            OraBatchProfile {
                workers: profile.workers,
                jobs: vec![profile],
                ..OraBatchProfile::default()
            },
        ));
    }

    let cache_limit = execution.memory_limit_bytes / 8;
    let cache = OraProjectionCache::new(cache_limit);
    let mut retained = 0usize;
    let mut max_work = 0usize;
    let mut database_bytes = 0usize;
    let mut databases = HashSet::new();
    // Make admission conservative for the collecting API. Each job may
    // retain its selected terms and exact evidence until the caller drains it.
    for (universe, foreground) in jobs {
        if databases.insert(std::ptr::from_ref(universe.database)) {
            database_bytes = database_bytes.saturating_add(universe.database.resident_bytes());
        }
        check_budget(
            projection_work(universe),
            execution.memory_limit_bytes,
            "batch projection",
        )?;
        let term_count = universe.database.sets().len();
        let evidence = if execution.evidence == OraEvidence::None {
            0
        } else {
            posting_degree(universe.database, foreground).saturating_mul(4)
        };
        let work = term_count
            .saturating_mul(2 * size_of::<OraResult<'_>>() + 4 * size_of::<usize>() + 8)
            .saturating_add(evidence)
            .saturating_add(foreground.len().saturating_mul(4));
        retained = retained.saturating_add(work);
        max_work = max_work.max(
            projection_work(universe)
                .saturating_sub(universe.database.resident_bytes())
                .saturating_add(work)
                .saturating_add(size_of::<OraProjection<'a, M>>() + size_of::<usize>() * 64),
        );
    }
    let overhead = database_bytes
        .saturating_add(retained)
        .saturating_add(cache_limit);
    let limit = execution.memory_limit_bytes;
    check_budget(
        overhead.saturating_add(max_work),
        limit,
        "batch retention and worker scratch",
    )?;
    let workers = ((limit - overhead) / max_work.max(1))
        .min(execution.threads)
        .min(jobs.len());
    let next = AtomicUsize::new(0);
    let cache = Mutex::new(cache);
    let cache_headroom = ((limit - overhead) / workers).saturating_sub(max_work);
    let run = |index, workspace: &mut OraWorkspace| -> Result<_> {
        let (universe, foreground): (&GeneUniverse<'a, M>, &[GeneId]) = jobs[index];
        let projection = cache
            .lock()
            .map_err(|_| Error::Invalid("ORA projection cache poisoned".into()))?
            .get(universe, options)?;
        let budget = universe
            .database
            .resident_bytes()
            .saturating_add(max_work)
            .saturating_add(cache_headroom);
        projection.analyze_reusing(
            foreground,
            options,
            &OraExecution {
                threads: 1,
                memory_limit_bytes: budget,
                ..*execution
            },
            OraCounting::Auto,
            workspace,
        )
    };

    let mut output = reserve(jobs.len(), "ordered batch results")?;
    let utilized = AtomicUsize::new(0);
    if workers == 1 {
        utilized.store(1, Ordering::Relaxed);
        let mut workspace = OraWorkspace::default();
        for index in 0..jobs.len() {
            output.push(run(index, &mut workspace)?);
        }
    } else {
        let cancelled = AtomicBool::new(false);
        let mut order: Vec<_> = (0..jobs.len()).collect();
        // Put expensive inputs first so smaller jobs can fill the end of
        // the schedule. Dispatch is dynamic rather than static chunks.
        order.sort_unstable_by_key(|&index| {
            let (u, f) = jobs[index];
            std::cmp::Reverse(u.database.sets().len().saturating_mul(f.len()))
        });
        std::thread::scope(|scope| {
            let (send, receive) = std::sync::mpsc::sync_channel(workers);
            let mut handles = Vec::with_capacity(workers);
            for _ in 0..workers {
                let send = send.clone();
                let order = &order;
                let next = &next;
                let cancelled = &cancelled;
                let utilized = &utilized;
                let run = &run;
                handles.push(std::thread::Builder::new().spawn_scoped(scope, move || {
                    let mut workspace = OraWorkspace::default();
                    let mut started = false;
                    while !cancelled.load(Ordering::Relaxed) {
                        let slot = next.fetch_add(1, Ordering::Relaxed);
                        let Some(&index) = order.get(slot) else { break };
                        if !started {
                            utilized.fetch_add(1, Ordering::Relaxed);
                            started = true;
                        }
                        let result = run(index, &mut workspace);
                        if result.is_err() {
                            cancelled.store(true, Ordering::Relaxed);
                        }
                        if send.send((index, result)).is_err() {
                            break;
                        }
                    }
                })?);
            }
            drop(send);
            let mut ordered = reserve(jobs.len(), "batch reorder buffer")?;
            ordered.resize_with(jobs.len(), || None);
            let mut failure = None;
            for (index, result) in receive {
                match result {
                    Ok(value) => ordered[index] = Some(value),
                    Err(error) => failure = Some(error),
                }
            }
            for worker in handles {
                worker
                    .join()
                    .map_err(|_| Error::Invalid("ORA worker panicked".into()))?;
            }
            if let Some(error) = failure {
                return Err(error);
            }
            for result in ordered {
                output.push(result.expect("completed batch job"));
            }
            Ok::<_, Error>(())
        })?;
    }
    let (results, profiles) = output.into_iter().unzip();
    let cache = cache
        .into_inner()
        .map_err(|_| Error::Invalid("ORA projection cache poisoned".into()))?;
    Ok((
        results,
        OraBatchProfile {
            workers: utilized.load(Ordering::Relaxed),
            cache: cache.profile(),
            jobs: profiles,
        },
    ))
}
