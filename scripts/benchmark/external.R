#!/usr/bin/env Rscript
# Independent single-process programs for the matched external benchmark.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L)
root <- args[[1]]
reps <- as.integer(args[[2]])
permutations <- as.integer(args[[3]])
minimum <- as.integer(args[[4]])
seed <- as.integer(args[[5]])
clock <- function() proc.time()[["elapsed"]]

started <- clock()
stopifnot(requireNamespace("jsonlite", quietly = TRUE), requireNamespace("fgsea", quietly = TRUE))
serial <- BiocParallel::SerialParam()
package_seconds <- clock() - started

started <- clock()
read_keys <- function(name) scan(file.path(root, name), what = character(), quiet = TRUE)
universe <- read_keys("background.tsv")
foreground <- read_keys("foreground.tsv")
rank_table <- read.delim(file.path(root, "ranking.rnk"), header = FALSE)
ranks <- setNames(rank_table[[2L]], rank_table[[1L]])
lines <- strsplit(readLines(file.path(root, "sets.gmt")), "\t", fixed = TRUE)
sets <- setNames(lapply(lines, function(fields) fields[-c(1L, 2L)]),
                 vapply(lines, "[[", character(1), 1L))
input_seconds <- clock() - started

ora_once <- function() {
    start <- clock()
    candidates <- lapply(sets, intersect, universe)
    sizes <- lengths(candidates)
    eligible <- sizes >= minimum & sizes <= 500L
    projected <- candidates[eligible]
    sizes <- sizes[eligible]
    projection_seconds <- clock() - start

    start <- clock()
    genes <- lapply(projected, function(ids) sort(intersect(ids, foreground), method = "radix"))
    overlaps <- lengths(genes)
    evidence_seconds <- clock() - start

    start <- clock()
    p <- stats::phyper(overlaps - 1L, sizes, length(universe) - sizes, length(foreground),
                       lower.tail = FALSE, log.p = TRUE)
    q <- stats::p.adjust(exp(p), method = "BH")
    statistic_seconds <- clock() - start

    rows <- lapply(seq_along(projected), function(i) {
        list(term = names(projected)[[i]], size = sizes[[i]], overlap = overlaps[[i]],
             genes = as.list(genes[[i]]), log_p = p[[i]], adjusted_p = q[[i]])
    })
    list(rows = rows, timing = list(projection_seconds = projection_seconds,
         evidence_seconds = evidence_seconds, statistic_seconds = statistic_seconds))
}

gsea_once <- function() {
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)
    start <- clock()
    table <- fgsea::fgseaSimple(
        sets, ranks, nperm = permutations, minSize = minimum, maxSize = 500L,
        gseaParam = 1, scoreType = "std", BPPARAM = serial
    )
    statistic_seconds <- clock() - start
    rows <- lapply(seq_len(nrow(table)), function(i) {
        list(term = table$pathway[[i]], size = table$size[[i]], es = table$ES[[i]],
             nes = table$NES[[i]], p = table$pval[[i]], leading_edge = as.list(table$leadingEdge[[i]]),
             extremes = table$nMoreExtreme[[i]])
    })
    list(rows = rows, timing = list(projection_and_statistic_seconds = statistic_seconds))
}

timed <- function(fn) {
    fn()
    samples <- vector("list", reps)
    for (i in seq_len(reps)) {
        start <- clock()
        result <- fn()
        samples[[i]] <- c(result$timing, list(with_rows_seconds = clock() - start))
    }
    list(rows = result$rows, samples = samples)
}

report <- list(
    r_version = as.character(getRversion()),
    fgsea_version = as.character(utils::packageVersion("fgsea")),
    package_seconds = package_seconds, input_seconds = input_seconds,
    ora = timed(ora_once), gsea = timed(gsea_once)
)
cat(jsonlite::toJSON(report, digits = 17, auto_unbox = TRUE, null = "null", na = "null"))
