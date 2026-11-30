# The marker genes of the heatmaps on inputs small enough to pick the markers by hand

# a marker table as select_top_fold_genes_per_metacell returns it, from the genes and folds of each metacell (by rank)
marker_table <- function(...) {
    by_mc <- list(...)
    genes <- unlist(purrr::map(by_mc, "gene"), use.names = FALSE)
    tibble(
        metacell = rep(names(by_mc), purrr::map_int(by_mc, ~ length(.x$gene))),
        gene = genes,
        rank = unlist(purrr::map(by_mc, ~ seq_along(.x$gene)), use.names = FALSE),
        fp = stats::setNames(unlist(purrr::map(by_mc, "fp"), use.names = FALSE), genes)
    )
}

expect_same_marker_table <- function(object, expected) {
    expect_identical(object, expected)
    # identical() does not compare the names of a tibble's column in all versions
    expect_identical(names(object$fp), names(expected$fp))
}

hand_folds <- function() {
    fold <- rbind(
        a = c(3, -5, 0.5),
        b = c(4, 2, 0),
        c = c(-6, 2, 1),
        d = c(2, NA, 2.5)
    )
    colnames(fold) <- c("m1", "m2", "m3")
    fold
}

test_that("select_top_fold_genes_per_metacell picks the top folds above the threshold, ties by row", {
    fold <- hand_folds()
    # threshold 2: m2 has two tied folds (b and c), m3 only one fold above it and is filled with the first row
    expect_same_marker_table(
        select_top_fold_genes_per_metacell(fold, genes_per_metacell = 2, minimal_relative_log_fraction = 2, fold_change_reg = 0),
        marker_table(m1 = list(gene = c("b", "a"), fp = c(4, 3)), m2 = list(gene = c("b", "c"), fp = c(2, 2)), m3 = list(gene = c("d", "a"), fp = c(2.5, NA)))
    )
    expect_same_marker_table(
        select_top_fold_genes_per_metacell(fold, genes_per_metacell = 3, minimal_relative_log_fraction = 2, fold_change_reg = 0),
        marker_table(
            m1 = list(gene = c("b", "a", "d"), fp = c(4, 3, 2)),
            m2 = list(gene = c("b", "c", "a"), fp = c(2, 2, NA)),
            m3 = list(gene = c("d", "a", "b"), fp = c(2.5, NA, NA))
        )
    )
    # by absolute fold: the negative folds count once the threshold is below them; the missing fold is not a
    # marker but fills the last place of m2, with its NA
    expect_same_marker_table(
        select_top_fold_genes_per_metacell(fold, genes_per_metacell = 2, minimal_relative_log_fraction = -Inf, fold_change_reg = 0),
        marker_table(m1 = list(gene = c("c", "b"), fp = c(-6, 4)), m2 = list(gene = c("a", "b"), fp = c(-5, 2)), m3 = list(gene = c("d", "c"), fp = c(2.5, 1)))
    )
    expect_same_marker_table(
        select_top_fold_genes_per_metacell(fold, genes_per_metacell = 4, minimal_relative_log_fraction = -Inf, fold_change_reg = 0),
        marker_table(
            m1 = list(gene = c("c", "b", "a", "d"), fp = c(-6, 4, 3, 2)),
            m2 = list(gene = c("a", "b", "c", "d"), fp = c(-5, 2, 2, NA)),
            m3 = list(gene = c("d", "c", "a", "b"), fp = c(2.5, 1, 0.5, 0))
        )
    )
    # by signed fold, and more genes per metacell than rows: NA genes
    expect_same_marker_table(
        select_top_fold_genes_per_metacell(fold, genes_per_metacell = 5, minimal_relative_log_fraction = -Inf, fold_change_reg = 0, use_abs = FALSE),
        marker_table(
            m1 = list(gene = c("b", "a", "d", "c", NA), fp = c(4, 3, 2, -6, NA)),
            m2 = list(gene = c("b", "c", "a", "d", NA), fp = c(2, 2, -5, NA, NA)),
            m3 = list(gene = c("d", "c", "a", "b", NA), fp = c(2.5, 1, 0.5, 0, NA))
        )
    )
})

test_that("select_top_fold_genes_per_metacell adds fold_change_reg to the folds before the threshold", {
    fold <- hand_folds()
    # with 0.1 added, the folds of 2 pass a threshold of 2.05
    expect_same_marker_table(
        select_top_fold_genes_per_metacell(fold, genes_per_metacell = 3, minimal_relative_log_fraction = 2.05),
        marker_table(
            m1 = list(gene = c("b", "a", "d"), fp = c(4, 3, 2) + 0.1),
            m2 = list(gene = c("b", "c", "a"), fp = c(2 + 0.1, 2 + 0.1, NA)),
            m3 = list(gene = c("d", "a", "b"), fp = c(2.5 + 0.1, NA, NA))
        )
    )
})

test_that("calc_marker_genes takes the folds from the median of each gene, and skips genes never above minimal_max_log_fraction", {
    lf <- function(x) log2(x + 1e-5)
    egc <- rbind(
        # just above and just below the expression threshold: log2(max egc + 1e-5) = -13 +- 1.4e-6
        in_gene = c(2^-13 * (1 + 1e-6) - 1e-5, 1e-4, 1e-4),
        out_gene = c(1e-4, 2^-13 * (1 - 1e-6) - 1e-5, 1e-4),
        g1 = c(0.01, 1e-4, 1e-4),
        g2 = c(1e-4, 0.008, 1e-4),
        g4 = c(0.001, 0.001, 0.004),
        g5 = c(0.002, 5e-4, 5e-4)
    )
    colnames(egc) <- c("m1", "m2", "m3")
    fold <- function(gene, mc) lf(egc[gene, mc]) - stats::median(lf(egc[gene, ])) + 0.1
    expect_gt(fold("g4", "m3"), 2)
    expect_gt(fold("g5", "m1"), 2)
    expect_lt(fold("g5", "m1"), fold("g1", "m1"))

    # m1: g1 and g5; m2: g2, then the first gene below the threshold that is expressed enough (in_gene);
    # m3: g4, then in_gene
    expect_same_marker_table(
        calc_marker_genes(egc, genes_per_metacell = 2),
        marker_table(
            m1 = list(gene = c("g1", "g5"), fp = c(fold("g1", "m1"), fold("g5", "m1"))),
            m2 = list(gene = c("g2", "in_gene"), fp = c(fold("g2", "m2"), NA)),
            m3 = list(gene = c("g4", "in_gene"), fp = c(fold("g4", "m3"), NA))
        )
    )
    # without in_gene, out_gene is skipped too and g1 fills the places
    expect_same_marker_table(
        calc_marker_genes(egc[-1, ], genes_per_metacell = 2),
        marker_table(
            m1 = list(gene = c("g1", "g5"), fp = c(fold("g1", "m1"), fold("g5", "m1"))),
            m2 = list(gene = c("g2", "g1"), fp = c(fold("g2", "m2"), NA)),
            m3 = list(gene = c("g4", "g1"), fp = c(fold("g4", "m3"), NA))
        )
    )
    # a lower expression threshold keeps out_gene
    expect_identical(
        calc_marker_genes(egc[-1, ], genes_per_metacell = 2, minimal_max_log_fraction = -14)$gene,
        c("g1", "g5", "g2", "out_gene", "g4", "out_gene")
    )
})

test_that("get_marker_candidates_egc returns get_mc_egc when it can't skip genes by their counts", {
    prev <- mget("mc_data", envir = globalenv(), ifnotfound = list(NULL))
    withr::defer(purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv())))
    set.seed(31)
    counts <- matrix(rpois(60 * 8, 3), 60, 8, dimnames = list(paste0("g", 1:60), paste0("mc", 1:8)))
    counts[1:20, ] <- 0 # genes that can be skipped
    with_counts <- function(counts) {
        assign("mc_data", list(toy = list2env(list(mc_mat = counts, mc_sum = colSums(counts) * 50))), envir = globalenv())
    }
    metacells <- paste0("mc", c(5, 2, 8))

    with_counts(counts)
    egc <- get_marker_candidates_egc("toy", metacells)
    # the same values, the genes in their order in the dataset, and all the genes calc_marker_genes would use
    all_egc <- get_mc_egc("toy", metacells = metacells)
    expect_identical(egc, all_egc[rownames(all_egc) %in% rownames(egc), , drop = FALSE])
    expect_true(all(rownames(all_egc)[apply(log2(all_egc + 1e-5), 1, max) >= -13] %in% rownames(egc)))

    # no metacell of the dataset, duplicated or no gene names: all the genes
    expect_identical(get_marker_candidates_egc("toy", c("x", "y")), get_mc_egc("toy", metacells = c("x", "y")))
    dup <- counts
    rownames(dup)[2] <- rownames(dup)[30]
    with_counts(dup)
    expect_identical(get_marker_candidates_egc("toy", metacells), get_mc_egc("toy", metacells = metacells))
    unnamed <- unname(counts)
    colnames(unnamed) <- colnames(counts)
    with_counts(unnamed)
    expect_identical(get_marker_candidates_egc("toy", metacells), get_mc_egc("toy", metacells = metacells))

    # a missing count keeps its gene
    na_counts <- counts
    na_counts[3, 2] <- NA
    with_counts(na_counts)
    expect_true("g3" %in% rownames(get_marker_candidates_egc("toy", metacells)))
})

test_that("choose_markers takes the first genes of each metacell, then the highest folds of the others", {
    marker_genes <- tibble(
        metacell = rep(c("m1", "m2", "m3"), each = 3),
        gene = c("g5", "g2", "g9", "g2", "g7", "g1", "g3", "g5", "g8"),
        rank = rep(1:3, 3),
        fp = c(5, 4, 1, 6, 3, 2, 2.5, 2, 0.5)
    )
    # 2 genes per metacell (g5, g2, g7, g3), then the 2 highest folds of the other genes (g1, g9)
    expect_identical(choose_markers(marker_genes, 6), c("g1", "g2", "g3", "g5", "g7", "g9"))
    # 1 gene per metacell
    expect_identical(choose_markers(marker_genes, 3), c("g2", "g3", "g5"))
    # more genes than max_markers: the first ones
    expect_identical(choose_markers(marker_genes, 2), c("g2", "g5"))
    # all the genes
    expect_identical(choose_markers(marker_genes, 100), c("g1", "g2", "g3", "g5", "g7", "g8", "g9"))
    # gene modules, without metacells
    modules <- tibble(gene = c("g4", "g1", "g4", "g2"), fp = c(1, 3, 2, 0.5))
    expect_identical(choose_markers(modules, 2), c("g1", "g4"))
    expect_identical(choose_markers(modules, 5), c("g1", "g2", "g4"))
})
