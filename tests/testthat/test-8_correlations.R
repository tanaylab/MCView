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

test_that("calc_samp_mc_count counts the cells of each sample and metacell", {
    # the implementation before
    old_calc_samp_mc_count <- function(metadata) {
        metadata %>%
            filter(metacell != -1) %>%
            filter(!is.na(samp_id)) %>%
            count(samp_id, metacell) %>%
            tidyr::spread(metacell, n, fill = 0) %>%
            column_to_rownames("samp_id") %>%
            as.matrix()
    }
    set.seed(60427)
    n <- 500
    samples <- list(integer = c(10L, 2L, 5L), double = c(1.5, 10, 2), character = c("b", "A", "a", "B", "s10", "s2"))
    metacells <- list(integer = c(-1L, 0:30), character = c("-1", "M10.1", "M9.2", "m1", "M100000.5"))
    for (samp in samples) {
        for (mc in metacells) {
            metadata <- tibble(cell_id = seq_len(n), samp_id = sample(c(samp, NA), n, replace = TRUE), metacell = sample(c(mc, NA), n, replace = TRUE))
            metadata <- metadata[!(metadata$samp_id %in% samp[1] & metadata$metacell %in% mc[2]), ] # an empty pair
            local_toy_data(cell_metadata = metadata)
            expect_identical(calc_samp_mc_count("toy"), old_calc_samp_mc_count(metadata))
        }
    }
})
