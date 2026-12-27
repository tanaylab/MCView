test_that("metacell_fractions() divides each metacell by its sum", {
    set.seed(1)
    mc_mat <- matrix(rpois(60, 5) * 1.1, 10, 6, dimnames = list(paste0("g", 1:10), paste0("M", 1:6)))
    mc_sum <- colSums(mc_mat)
    expected <- t(t(mc_mat) / mc_sum)
    expect_identical(metacell_fractions(mc_mat, mc_sum), expected)
    expect_identical(metacell_fractions(mc_mat, mc_sum, c("g3", "g1")), expected[c("g3", "g1"), ])
    expect_identical(metacell_fractions(mc_mat, unname(mc_sum), 1:10 == 4), expected[4, , drop = FALSE])
    expect_identical(mc_mat[1, 1], mc_mat["g1", "M1"]) # not changed in place
    expect_identical(colSums(mc_mat), mc_sum)
})

test_that("col_maxs() and count_positive_by_row() are the same for sparse and dense matrices", {
    mat <- cbind(a = c(0, 2, 5), b = c(-1, -2, -3), c = 0, d = c(-1, 0, NA), e = NA_real_)
    rownames(mat) <- paste0("g", 1:3)
    expected <- suppressWarnings(apply(mat, 2, max, na.rm = TRUE))
    sparse <- methods::as(mat, "CsparseMatrix")
    expect_identical(col_maxs(mat), expected)
    expect_identical(col_maxs(sparse), expected)
    expect_identical(col_maxs(methods::as(sparse, "TsparseMatrix")), expected)

    counts <- matrixStats::rowSums2(mat[, 1:3] > 0, useNames = TRUE)
    expect_identical(count_positive_by_row(mat[, 1:3]), counts)
    expect_identical(count_positive_by_row(sparse[, 1:3]), counts)
})

test_that("calc_zero_folds() gives the same folds by blocks of genes as at once", {
    set.seed(1)
    n <- 7
    g <- 23
    dn <- list(paste0("M", 1:n), paste0("g", 1:g))
    fractions <- matrix(rexp(n * g) * rbinom(n * g, 1, 0.5) / 2000, n, g, dimnames = dn)
    zeros <- matrix(rpois(n * g, 10), n, g, dimnames = dn)
    zeros[, 5] <- 3L # ties
    fractions[, 5] <- 0
    umis <- 1000 + 1:n
    cells <- 20 + 1:n
    genes <- c(1:5, 8:g)

    expected_zeros <- (exp(-fractions * umis) * cells)[, genes]
    fold <- log(zeros[, genes] + 1) - log(expected_zeros + 1)
    idx <- unname(apply(fold, 2, which.max))
    at <- cbind(idx, seq_along(idx))

    # 4 genes in a block, and all the genes in one
    for (block_size in c(4, 1000)) {
        local_mocked_bindings(marker_block_size = function(n_cols) block_size)
        for (x in list(fractions, methods::as(fractions, "CsparseMatrix"))) {
            res <- calc_zero_folds(zeros, x, umis, cells, genes)
            expect_identical(res$genes$gene, colnames(fold))
            expect_identical(res$genes$zero_fold, matrixStats::colMaxs(fold, useNames = FALSE))
            expect_identical(res$genes$obs, zeros[, genes][at])
            expect_identical(res$genes$exp, expected_zeros[at])
            expect_identical(res$genes$metacell, rownames(fold)[idx])
            expect_identical(res$metacells, matrixStats::rowMaxs(fold, useNames = TRUE))
        }
    }
})

test_that("the distances of the default markers are read on each use and not kept", {
    cache_dir <- withr::local_tempdir()
    d <- dist(matrix(1:6, 3))
    serialize_shiny_data(d, "default_markers_dist", "ds", cache_dir)
    serialize_shiny_data(1:3, "mc_sum", "ds", cache_dir)
    env <- new.env(parent = emptyenv())
    lazy_load_files(env, c("default_markers_dist.qs2", "mc_sum.qs2"), "ds", cache_dir)
    expect_true(exists("default_markers_dist", envir = env, inherits = FALSE))
    expect_identical(env[["default_markers_dist"]], d)
    fs::file_delete(fs::path(cache_dir, "ds", "default_markers_dist.qs2"))
    expect_error(env[["default_markers_dist"]])
    expect_identical(env[["mc_sum"]], 1:3)
})

test_that("drop_unused_matrices() deletes only the matrices that the import doesn't use", {
    skip_if_not_installed("reticulate")
    skip_if_not(reticulate::py_module_available("anndata"))
    m <- matrix(as.numeric(1:6), 2, 3, dimnames = list(c("M1", "M2"), c("g1", "g2", "g3")))
    adata <- anndata::AnnData(
        X = m,
        layers = list(zeros = m, inner_fold = m, total_umis = m),
        obsp = list(obs_outgoing_weights = diag(2), umap_distances = diag(2)),
        varp = list(var_similarity = diag(3), other = diag(3))
    )
    drop_unused_matrices(adata)
    expect_setequal(names(adata$layers), c("zeros", "inner_fold"))
    expect_equal(names(adata$obsp), "obs_outgoing_weights")
    expect_equal(names(adata$varp), "var_similarity")
    expect_equal(adata$layers[["zeros"]], m)
    expect_equal(adata$X, m)
})
