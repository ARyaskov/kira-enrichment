#!/usr/bin/env Rscript
# Independent reference calculations for inputs projected by the Python driver.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
request <- jsonlite::read_json(args[[1]], simplifyVector = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

packages <- c("jsonlite", "BiocVersion", "BiocParallel", "fgsea", "clusterProfiler",
              "DOSE", "topGO", "GO.db", "enrichit")
package_versions <- lapply(
    setNames(packages, packages),
    function(package) {
        if (requireNamespace(package, quietly = TRUE)) {
            as.character(utils::packageVersion(package))
        } else {
            NULL
        }
    }
)

package_check <- function(check) {
    tryCatch(check, error = function(e) list(status = "fail", reason = conditionMessage(e)))
}

reference_adjustments <- c(bh = "BH", by = "BY", bonferroni = "bonferroni",
                           holm = "holm", hochberg = "hochberg", none = "none")
sum_log_probabilities <- function(log_p) {
    largest <- max(log_p)
    largest + log(sum(exp(log_p - largest)))
}

ora_reference <- function(sets, universe, foreground, alternative) {
    sets <- lapply(sets, intersect, universe)
    n <- length(universe)
    m <- length(foreground)
    tail_reference <- lapply(sets, function(genes) {
        overlap <- intersect(genes, foreground)
        k <- length(overlap)
        s <- length(genes)
        table <- matrix(c(k, s - k, m - k, n - m - s + k), nrow = 2L)
        fisher <- stats::fisher.test(
            table, alternative = if (alternative == "two-sided") "two.sided" else alternative
        )$p.value
        log_p <- switch(
            alternative,
            greater = phyper(k - 1, s, n - s, m, lower.tail = FALSE, log.p = TRUE),
            less = phyper(k, s, n - s, m, lower.tail = TRUE, log.p = TRUE),
            "two-sided" = {
                mass <- dhyper(seq.int(max(0, m + s - n), min(m, s)), s, n - s, m, log = TRUE)
                observed <- dhyper(k, s, n - s, m, log = TRUE)
                sum_log_probabilities(mass[mass <= observed + log1p(1e-7)])
            }
        )
        list(population = n, foreground = m, effective_size = s, overlap = k,
             members = as.list(genes), genes = as.list(overlap), log_p = min(0, log_p),
             fisher_p = fisher)
    })
    probabilities <- exp(vapply(tail_reference, `[[`, numeric(1), "log_p"))
    corrected <- lapply(reference_adjustments, function(method) p.adjust(probabilities, method))
    logs <- vapply(tail_reference, `[[`, numeric(1), "log_p")
    for (i in seq_along(tail_reference)) {
        tail_reference[[i]]$adjusted <- lapply(corrected, `[[`, i)
        # Keep a small probability representable through p.adjust. Entries clipped at
        # one cannot constrain this far-smaller adjusted value. Ranking and family size
        # are preserved for all entries that could constrain it.
        shift <- if (logs[[i]] < -690) logs[[i]] + log(length(logs)) + 20 else 0
        tail_reference[[i]]$log_adjusted <- lapply(reference_adjustments, function(method) {
            if (shift == 0) {
                log(corrected[[match(method, reference_adjustments)]][[i]])
            } else {
                log(p.adjust(exp(pmin(0, logs - shift)), method)[[i]]) + shift
            }
        })
    }
    tail_reference
}

cluster_profile <- function(sets, universe, foreground, cfg, versions) {
    if (is.null(versions$clusterProfiler) || is.null(versions$DOSE)) {
        return(list(status = "unavailable", reason = "clusterProfiler or DOSE is missing"))
    }
    TERM2GENE <- stack(sets)[c("ind", "values")]
    names(TERM2GENE) <- c("term", "gene")
    supplied <- clusterProfiler::enricher(
        foreground, universe = universe, TERM2GENE = TERM2GENE,
        minGSSize = cfg$min_size, maxGSSize = cfg$max_size,
        pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH"
    )
    if (is.null(supplied)) {
        return(list(status = "non-comparable", reason = "enricher returned no hypotheses"))
    }
    rows <- supplied@result
    # geneSets is the pre-result membership map. Return actual members for the comparison.
    details <- lapply(seq_len(nrow(rows)), function(i) {
        list(id = rows$ID[[i]], bg_ratio = rows$BgRatio[[i]], gene_ratio = rows$GeneRatio[[i]],
             p = rows$pvalue[[i]], adjusted_p = rows$p.adjust[[i]],
             members = as.list(supplied@geneSets[[rows$ID[[i]]]]),
             genes = as.list(strsplit(rows$geneID[[i]], "/", fixed = TRUE)[[1L]]))
    })
    list(status = "executed", results = details, effective_background = length(supplied@universe),
         effective_genes = as.list(supplied@universe))
}

topgo_classic <- function(annotations, universe, foreground, versions) {
    if (is.null(versions$topGO) || is.null(versions$GO.db)) {
        return(list(status = "unavailable", reason = "topGO or GO.db is missing"))
    }
    if (length(annotations) == 0L) {
        return(list(status = "non-comparable", reason = "no GO annotations supplied"))
    }
    suppressPackageStartupMessages(library("GO.db", character.only = TRUE))
    # topGO requests the BP lookup by name. GO.db 3.24 supplies the term ontology
    # through the current GO record table. Materialize that same lookup locally
    # for this disposable R process without changing the topGO test implementation.
    if (!exists("GOBPTerm", mode = "environment")) {
        go <- GO.db::GO.db
        term_ontology <- AnnotationDbi::select(
            go, keys = AnnotationDbi::keys(go, keytype = "GOID"), keytype = "GOID",
            columns = "ONTOLOGY"
        )
        bp <- unique(term_ontology$GOID[which(term_ontology$ONTOLOGY == "BP")])
        term_lookup <- list2env(setNames(rep(list(TRUE), length(bp)), bp), parent = emptyenv())
        assign("GOBPTerm", term_lookup, envir = .GlobalEnv)
        on.exit(rm("GOBPTerm", envir = .GlobalEnv), add = TRUE)
    }
    gene_significant <- factor(as.integer(universe %in% foreground), levels = c(0, 1))
    names(gene_significant) <- universe
    invisible(capture.output({
        go <- methods::new("topGOdata", ontology = "BP", allGenes = gene_significant,
                           annot = topGO::annFUN.gene2GO,
                           gene2GO = lapply(annotations, unlist), nodeSize = 1L)
        result <- topGO::runTest(go, algorithm = "classic", statistic = "fisher")
    }))
    p <- topGO::score(result)
    feasible <- topGO::genes(go)
    tested <- topGO::genesInTerm(go, names(p))
    details <- lapply(names(p), function(id) {
        list(id = id, p = p[[id]], members = as.list(tested[[id]]))
    })
    list(status = "executed", results = details, effective_genes = as.list(feasible))
}

ora <- function(cfg) {
    universe <- unlist(cfg$universe)
    foreground <- unlist(cfg$foreground)
    sets <- lapply(cfg$sets, unlist)
    effective <- lapply(sets, intersect, universe)
    size <- lengths(effective)
    eligible <- effective[size >= cfg$min_size & size <= cfg$max_size]
    refs <- setNames(lapply(c("greater", "less", "two-sided"), function(alternative) {
        ora_reference(eligible, universe, foreground, alternative)
    }), c("greater", "less", "two-sided"))
    cluster <- package_check(cluster_profile(sets, universe, foreground, cfg, package_versions))
    topgo <- package_check(topgo_classic(cfg$go_annotations, universe, foreground, package_versions))
    list(base = refs, clusterProfiler = cluster, topGO = topgo)
}

# Evaluate the full running sum, independently from the sparse native algorithm.
# Use first extrema within the same rounding tolerance and report edges from the enriched end.
full_walk <- function(scores, genes, weight) {
    hits <- names(scores) %in% genes
    if (weight == 0) {
        values <- rep(1, sum(hits))
    } else {
        magnitudes <- abs(scores[hits])
        largest <- max(magnitudes)
        values <- if (largest == 0) rep(1, sum(hits)) else (magnitudes / largest)^weight
    }
    step <- rep(-1 / sum(!hits), length(scores))
    step[hits] <- values / sum(values)
    walk <- c(0, cumsum(step))
    low <- min(walk)
    high <- max(walk)
    tolerance <- 32 * .Machine$double.eps
    balance <- abs(high + low) <= tolerance
    if (balance) {
        return(list(es = 0, leading_edge = list()))
    }
    positive <- high > -low
    first <- if (positive) which(walk >= high - tolerance)[[1L]] else {
        which(walk <= low + tolerance)[[1L]]
    }
    position <- seq_along(scores)
    indices <- if (positive) which(hits & position < first) else {
        rev(which(hits & position >= first))
    }
    list(es = if (positive) high else low, leading_edge = as.list(names(scores)[indices]))
}

fgsea_rows <- function(table) {
    lapply(seq_len(nrow(table)), function(i) {
        list(id = table$pathway[[i]], es = table$ES[[i]], nes = table$NES[[i]],
             p = table$pval[[i]], adjusted_p = table$padj[[i]], size = table$size[[i]],
             leading_edge = as.list(table$leadingEdge[[i]]),
             conditional_extremes = if ("nMoreExtreme" %in% names(table)) table$nMoreExtreme[[i]] else NA_integer_,
             log2err = if ("log2err" %in% names(table)) table$log2err[[i]] else NA_real_)
    })
}

gsea <- function(cfg, seeds) {
    ranked <- cfg$ranking
    scores <- vapply(ranked, `[[`, numeric(1), 2L)
    names(scores) <- vapply(ranked, `[[`, character(1), 1L)
    sets <- lapply(cfg$sets, function(genes) intersect(unlist(genes), names(scores)))
    sizes <- lengths(sets)
    eligible <- sets[sizes >= cfg$min_size & sizes <= cfg$max_size & sizes < length(scores)]
    walk <- lapply(eligible, function(genes) {
        result <- full_walk(scores, genes, cfg$weight)
        result$members <- as.list(genes)
        result
    })
    if (is.null(package_versions$fgsea)) {
        return(list(walk = walk, fgsea = list(status = "unavailable", reason = "fgsea is missing")))
    }
    if (length(eligible) == 0L) {
        return(list(walk = walk, fgsea = list(status = "non-comparable", reason = "no eligible sets")))
    }
    serial <- BiocParallel::SerialParam()
    runs <- lapply(seeds, function(seed) {
        set.seed(seed)
        simple <- fgsea::fgseaSimple(
            eligible, scores, nperm = cfg$permutations,
            minSize = cfg$min_size, maxSize = cfg$max_size,
            gseaParam = cfg$weight, scoreType = "std", BPPARAM = serial
        )
        set.seed(seed + 104729L)
        multilevel <- fgsea::fgseaMultilevel(
            eligible, scores, nPermSimple = cfg$multilevel_permutations, sampleSize = cfg$fgsea_sample_size,
            minSize = cfg$min_size, maxSize = cfg$max_size, eps = 0,
            gseaParam = cfg$weight, scoreType = "std", BPPARAM = serial
        )
        list(seed = seed, multilevel_seed = seed + 104729L,
             simple = fgsea_rows(simple), multilevel = fgsea_rows(multilevel))
    })
    list(walk = walk, fgsea = list(status = "executed", runs = runs))
}

output <- list(versions = package_versions, r_version = as.character(getRversion()),
               rng = as.list(RNGkind()))
if (!is.null(request$ora)) {
    output$ora <- ora(request$ora)
}
if (!is.null(request$gsea)) {
    output$gsea <- gsea(request$gsea, unlist(request$seeds))
}
output$session_info <- as.list(capture.output(sessionInfo()))
jsonlite::write_json(output, args[[2]], auto_unbox = TRUE, digits = NA, pretty = TRUE)
