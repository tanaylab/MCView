local_toy_data <- function(..., env = parent.frame()) {
    prev <- mget(c("mc_data", "egc_epsilon"), envir = globalenv(), ifnotfound = list(NULL, NULL))
    withr::defer(purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv())), envir = env)
    assign("mc_data", list(toy = list2env(list(...))), envir = globalenv())
    assign("egc_epsilon", 1e-5, envir = globalenv())
}

test_that("cor_log_egc equals stats::cor at the edges of blocks and for every type of counts", {
    set.seed(60427)
    # more than two blocks of 256 genes, and numbers of metacells around the multiples of 4 and 16
    mat <- matrix(rpois(600 * 67, 1) + 0, 600, 67, dimnames = list(paste0("g", 1:600), paste0("mc", 1:67)))
    mat[7, ] <- 0
    lfp <- log2(t(t(mat) / colSums(mat)) + 1e-5)
    genes <- sample(rownames(mat), 520)
    for (type in c("double", "integer", "sparse")) {
        counts <- switch(type,
            double = mat,
            integer = matrix(as.integer(mat), nrow(mat), dimnames = dimnames(mat)),
            sparse = as(mat, "CsparseMatrix")
        )
        local_toy_data(mc_mat = counts, mc_sum = colSums(mat))
        for (n in c(2, 15, 16, 17, 34, 67)) {
            mcs <- sample(colnames(mat), n)
            x <- matrix(rnorm(n * 5), n, 5, dimnames = list(NULL, letters[1:5]))
            expected <- suppressWarnings(cor(t(lfp[genes, mcs, drop = FALSE]), x))
            res <- cor_log_egc("toy", x, genes, mcs)
            constant <- rowSums(mat[genes, mcs]) == 0
            expect_true(all(is.nan(res[constant, ])))
            expect_equal(res[!constant, ], expected[!constant, ])
        }
    }
    # missing values of x, and no genes
    x <- cbind(a = replace(rnorm(67), c(1, 20), NA))
    ok <- !is.na(x[, 1])
    expect_equal(cor_log_egc("toy", x, "g1", colnames(mat))[1, 1], cor(lfp["g1", ok], x[ok, 1]))
    expect_identical(dim(cor_log_egc("toy", x, character(0), colnames(mat))), c(0L, 1L))
    expect_error(cor_log_egc("toy", x, "not_a_gene", colnames(mat)))
})

test_that("the highest and lowest correlations share no gene", {
    set.seed(60427)
    cors <- setNames(c(rnorm(50), NaN, 0.5, 0.5), paste0("g", 1:53))
    res <- select_top_cors(cors, "both")
    expect_identical(anyDuplicated(res$gene2), 0L)
    expect_identical(res$gene2, names(c(sort(cors, decreasing = TRUE)[1:30], sort(cors)[1:22])))
    expect_identical(res$cor, unname(cors[res$gene2]))
    # enough genes for both
    res <- select_top_cors(cors, "both", n = 10)
    expect_identical(res$gene2, names(c(sort(cors, decreasing = TRUE)[1:10], sort(cors)[1:10])))
})
