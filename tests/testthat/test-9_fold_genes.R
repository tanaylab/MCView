test_that("genes of the inner folds are chosen by the number of metacells with a high fold", {
    mat <- rbind(
        low = c(-5, -5, 4, 0), # its folds sum to a negative number
        often = c(3, 3.5, 3, 0),
        weak = c(1, 1, 1, 1), # positive in all the metacells, and never high
        high = c(0, 0, 5, 0),
        zero = c(0, 0, 0, 0)
    )
    colnames(mat) <- paste0("M", 1:4)
    res <- top_fold_genes(mat)
    expect_equal(res$gene, c("often", "high", "low", "weak"))
    expect_equal(res$fp, c(3, 1, 1, 0))
    expect_equal(top_fold_genes(Matrix::Matrix(mat, sparse = TRUE)), res)
    expect_equal(genes_with_folds(mat, c("low", "zero", "other")), "low")
})
