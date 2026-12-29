# The expression of genes, gene modules, cell types and samples, on a dataset small enough to compute by hand

# 4 genes in 3 metacells. mc_sum counts the UMIs of all the genes, more than those of these 4.
local_expression_dataset <- function(..., env = parent.frame()) {
    prev <- mget(c("mc_data", "egc_epsilon"), envir = globalenv(), ifnotfound = list(NULL, NULL))
    withr::defer(purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv())), envir = env)
    mat <- rbind(a = c(1, 0, 3), b = c(2, 4, 0), c = c(1, 4, 1), d = c(0, 0, 4))
    colnames(mat) <- c("M1", "M2", "M3")
    data <- list(mc_mat = mat, mc_sum = c(8, 16, 10), ...)
    assign("mc_data", list(toy = list2env(data)), envir = globalenv())
    assign("egc_epsilon", 1e-5, envir = globalenv())
    invisible(data)
}

# the fractions of the UMIs of each metacell (mc_sum: 8, 16, 10)
hand_egc <- rbind(
    a = c(1 / 8, 0 / 16, 3 / 10),
    b = c(2 / 8, 4 / 16, 0 / 10),
    c = c(1 / 8, 4 / 16, 1 / 10),
    d = c(0 / 8, 0 / 16, 4 / 10)
)
colnames(hand_egc) <- c("M1", "M2", "M3")

test_that("get_mc_egc divides the UMIs of the genes by those of their metacells", {
    local_expression_dataset()
    expect_identical(get_mc_egc("toy"), hand_egc)
    # the genes and metacells asked for, in their order, without those the dataset doesn't have
    expect_identical(get_mc_egc("toy", genes = c("d", "x", "a")), hand_egc[c("d", "a"), ])
    expect_identical(get_mc_egc("toy", metacells = c("M3", "M9", "M1")), hand_egc[, c("M3", "M1")])
    expect_identical(get_mc_egc("toy", genes = "b", metacells = "M2"), hand_egc["b", "M2", drop = FALSE])
    expect_identical(dim(get_mc_egc("toy", genes = "x")), c(0L, 3L))
})

test_that("get_mc_egc reads the atlas of a query dataset", {
    atlas_mat <- rbind(a = c(5, 1), b = c(0, 7))
    colnames(atlas_mat) <- c("A1", "A2")
    local_expression_dataset(atlas = list2env(list(mc_mat = atlas_mat, mc_sum = c(10, 20))))
    expect_identical(get_mc_egc("toy", atlas = TRUE), rbind(a = c(A1 = 5 / 10, A2 = 1 / 20), b = c(A1 = 0 / 10, A2 = 7 / 20)))
    expect_identical(get_mc_egc("toy", genes = "b", metacells = "A2", atlas = TRUE), matrix(7 / 20, dimnames = list("b", "A2")))
    expect_identical(get_mc_egc("toy"), hand_egc)
})

test_that("get_mc_fp divides the expression of each gene (plus 1e-5) by its median", {
    local_expression_dataset()
    egc <- hand_egc + 1e-5
    expect_identical(get_mc_fp("toy"), egc / c(egc["a", "M1"], egc["b", "M2"], egc["c", "M1"], egc["d", "M1"]))
    # the median of the metacells asked for
    egc3 <- get_mc_egc("toy", metacells = c("M3", "M2", "M1")) + 1e-5
    expect_identical(get_mc_fp("toy", genes = c("d", "b"), metacells = c("M3", "M2", "M1")), egc3[c("d", "b"), ] / c(egc3["d", "M1"], egc3["b", "M1"]))
    expect_equal(get_mc_fp("toy", genes = "a", metacells = c("M1", "M3")), (hand_egc["a", c("M1", "M3"), drop = FALSE] + 1e-5) / mean(hand_egc["a", c("M1", "M3")] + 1e-5))
})

test_that("missing values are left out of the medians", {
    local_expression_dataset()
    mat <- mc_data$toy$mc_mat
    mat["b", "M3"] <- NA
    assign("mc_mat", mat, envir = mc_data$toy)
    fp <- get_mc_fp("toy")
    expect_true(is.na(fp["b", "M3"]))
    expect_equal(fp["b", c("M1", "M2")], (hand_egc["b", c("M1", "M2")] + 1e-5) / (0.25 + 1e-5))
})

test_that("the expression of a gene module is that of the sum of its genes", {
    gene_modules <- tibble(gene = c("a", "c", "d", "b"), module = factor(c("m2", "m1", "m2", "m1"), levels = c("m2", "m1", "m3")))
    local_expression_dataset(gene_modules = gene_modules)
    # m2: a + d = (1, 0, 7); m1: b + c = (3, 8, 1); in the order of the levels
    expected <- rbind(m2 = c(M1 = 1 / 8, M2 = 0 / 16, M3 = 7 / 10), m1 = c(M1 = 3 / 8, M2 = 8 / 16, M3 = 1 / 10))
    expect_identical(get_mc_gene_modules_egc("toy"), expected)
    expect_identical(get_mc_gene_modules_egc("toy", gene_modules = gene_modules), expected)
    expect_identical(get_mc_gene_modules_egc("toy", modules = c("m1", "m3")), expected["m1", , drop = FALSE])
    expect_identical(get_gene_module_egc("m2", "toy"), expected["m2", ])
    expect_identical(get_gene_module_egc("m1", "toy", gene_modules = gene_modules), expected["m1", ])

    # modules other than the dataset's
    other <- tibble(gene = c("b", "d"), module = factor(c("x", "x")))
    expect_identical(get_mc_gene_modules_egc("toy", gene_modules = other), rbind(x = c(M1 = 2 / 8, M2 = 4 / 16, M3 = 4 / 10)))

    egc <- expected + 1e-5
    expect_identical(get_mc_gene_modules_fp("toy"), egc / c(egc["m2", "M1"], egc["m1", "M1"]))
    expect_identical(get_mc_gene_modules_fp("toy", modules = "m1"), egc["m1", , drop = FALSE] / egc["m1", "M1"])
})

test_that("filter_mat_by_cell_types keeps the columns of the metacells of the cell types, in their order", {
    metacell_types <- tibble(metacell = c("M3", "M1", "M2", "M4"), cell_type = c("X", "Y", "X", "Z"))
    expect_identical(filter_mat_by_cell_types(hand_egc, "X", metacell_types), hand_egc[, c("M2", "M3")])
    expect_identical(filter_mat_by_cell_types(hand_egc, c("Z", "Y"), metacell_types), hand_egc[, "M1", drop = FALSE])
    expect_identical(filter_mat_by_cell_types(hand_egc, "W", metacell_types), hand_egc[, 0])
})

test_that("the expression of a gene and of metacells, observed, corrected or projected", {
    projected <- rbind(a = c(2, 2, 2), b = c(0, 6, 1), c = c(1, 1, 1), d = c(1, 0, 0))
    colnames(projected) <- c("M1", "M2", "M3")
    corrected <- rbind(a = c(1, 1, 3), b = c(2, 3, 0), c = c(1, 4, 1), d = c(0, 0, 4))
    colnames(corrected) <- c("M1", "M2", "M3")
    local_expression_dataset(projected_mat = projected, projected_mat_sum = c(4, 9, 4), mc_mat_corrected = corrected)

    # with corrected UMIs, mc_sum has the UMIs of the genes that the atlas also has, and the observed expression is the
    # fraction of all the UMIs
    observed_egc <- t(t(mc_data$toy$mc_mat) / colSums(mc_data$toy$mc_mat))
    expect_equal(get_gene_egc("b", "toy"), observed_egc["b", ])
    expect_identical(get_gene_egc("b", "toy", projected = TRUE), c(M1 = 0 / 4, M2 = 6 / 9, M3 = 1 / 4))
    expect_identical(get_gene_egc("b", "toy", corrected = TRUE), c(M1 = 2 / 8, M2 = 3 / 16, M3 = 0 / 10))
    expect_equal(get_gene_fp("a", "toy"), (observed_egc["a", ] + 1e-5) / (median(observed_egc["a", ]) + 1e-5))

    expect_equal(get_metacells_egc(c("M3", "M1"), "toy"), observed_egc[, c("M3", "M1")])
    expect_identical(get_metacells_egc(c("M2", "M3"), "toy", projected = TRUE), t(t(projected[, c("M2", "M3")]) / c(9, 4)))
    expect_identical(as.vector(get_metacells_egc("M2", "toy", corrected = TRUE)), c(1 / 16, 3 / 16, 4 / 16, 0 / 16))

    # projects imported before the corrected UMIs were kept: the observed ones
    rm("mc_mat_corrected", envir = mc_data$toy)
    expect_identical(get_gene_egc("b", "toy", corrected = TRUE), hand_egc["b", ])
    expect_identical(get_metacells_egc(c("M3", "M1"), "toy", corrected = TRUE), hand_egc[, c("M3", "M1")])
    metacell_types <- tibble(metacell = c("M1", "M2", "M3"), cell_type = c("X", "Y", "X"))
    expect_identical(get_cell_types_mat(c("X", "Y"), metacell_types, "toy", corrected = TRUE), get_cell_types_mat(c("X", "Y"), metacell_types, "toy"))
})

test_that("the expression of cell types sums the UMIs of their metacells", {
    projected <- Matrix::Matrix(rbind(a = c(2, 0, 2), b = c(0, 6, 1), c = c(1, 0, 0), d = c(0, 0, 3)), sparse = TRUE)
    colnames(projected) <- c("M1", "M2", "M3")
    local_expression_dataset(projected_mat = projected, mc_mat_corrected = hand_egc * 0 + 1)
    metacell_types <- tibble(metacell = c("M1", "M2", "M3"), cell_type = c("X", "Y", "X"))
    # X: M1 + M3, Y: M2
    ct_mat <- rbind(a = c(X = 4, Y = 0), b = c(X = 2, Y = 4), c = c(X = 2, Y = 4), d = c(X = 4, Y = 0))
    expect_identical(get_cell_types_mat(c("X", "Y"), metacell_types, "toy"), ct_mat)
    expect_identical(get_cell_types_mat("Y", metacell_types, "toy"), ct_mat[, "Y", drop = FALSE])
    expect_equal(get_cell_types_mat(c("Y", "X"), metacell_types, "toy", projected = TRUE), rbind(a = c(X = 4, Y = 0), b = c(X = 1, Y = 6), c = c(X = 1, Y = 0), d = c(X = 3, Y = 0)))
    expect_identical(get_cell_types_mat(c("X", "Y"), metacell_types, "toy", corrected = TRUE), ct_mat * 0 + rep(c(2, 1), each = 4))

    # normalized by the UMIs of the cell type in these genes
    expect_identical(get_cell_types_egc(c("X", "Y"), metacell_types, "toy"), t(t(ct_mat) / c(12, 8)))
    expect_identical(get_cell_types_egc(c("X", "Y"), metacell_types, "toy", mat = ct_mat[c("a", "b"), ]), t(t(ct_mat[c("a", "b"), ]) / c(6, 4)))
})

test_that("sum_columns_by_group sums a single row, and a single group", {
    mat <- matrix(c(1, 2, 3, 4), 1, 4, dimnames = list("g", c("m1", "m2", "m3", "m4")))
    expect_identical(sum_columns_by_group(mat, c("m4", "m1", "m2"), c("b", "a", "b")), matrix(c(1, 6), 1, 2, dimnames = list("g", c("a", "b"))))
    mat2 <- rbind(mat, h = c(10, 20, 30, 40))
    expect_identical(sum_columns_by_group(mat2, c("m2", "m3"), c("x", "x")), matrix(c(5, 50), 2, 1, dimnames = list(c("g", "h"), "x")))
})

test_that("the expression of the samples weights each metacell by the sample's cells in it", {
    # S1: 2 cells in M1, 1 in M2 and 1 in M3; S2: 3 in M2 and 1 in M3; an outlier cell and a cell without sample
    cell_metadata <- tibble(
        cell_id = paste0("c", 1:10),
        metacell = c("M1", "M1", "M2", "M3", "M2", "M2", "M2", "M3", "-1", "M1"),
        samp_id = c("S1", "S1", "S1", "S1", "S2", "S2", "S2", "S2", "S1", NA)
    )
    local_expression_dataset(cell_metadata = cell_metadata)
    metacell_types <- tibble(metacell = c("M1", "M2", "M3"), cell_type = c("X", "Y", "X"))

    # the cells of S1 of type X: 2 in M1 and 1 in M3; of S2: 1 in M3
    weights <- rbind(M1 = c(S1 = 2 / 3, S2 = 0), M2 = c(S1 = 0, S2 = 0), M3 = c(S1 = 1 / 3, S2 = 1))
    expect_equal(get_samples_mc_weights("X", metacell_types, "toy"), weights)
    expect_equal(get_samples_mc_weights("X", metacell_types, "toy", samples = "S2"), weights[, "S2", drop = FALSE])
    expect_equal(get_samples_mc_weights("Y", metacell_types, "toy"), rbind(M1 = c(S1 = 0, S2 = 0), M2 = c(S1 = 1, S2 = 1), M3 = c(S1 = 0, S2 = 0)))

    mat <- mc_data$toy$mc_mat
    expect_equal(get_samples_mat("X", metacell_types, "toy"), cbind(S1 = mat[, "M1"] * 2 / 3 + mat[, "M3"] / 3, S2 = mat[, "M3"]))
    expect_equal(get_samples_egc("X", metacell_types, "toy"), cbind(S1 = hand_egc[, "M1"] * 2 / 3 + hand_egc[, "M3"] / 3, S2 = hand_egc[, "M3"]))
    expect_equal(get_samples_egc(c("X", "Y"), metacell_types, "toy", samples = "S1"), matrix(hand_egc %*% c(2, 1, 1) / 4, dimnames = list(rownames(hand_egc), "S1")))

    # a gene: S1 has half its cells in M1 and a quarter in M2 and M3; S2 three quarters in M2
    expect_equal(get_samples_gene_egc("a", "toy"), c(S1 = 0.5 * 1 / 8 + 0.25 * 0 + 0.25 * 3 / 10, S2 = 0.75 * 0 + 0.25 * 3 / 10))
    # in some metacells, by the sample's cells in them; none in M1 for S2
    expect_equal(get_samples_gene_egc("a", "toy", metacells = c("M1", "M2")), c(S1 = 2 / 3 * 1 / 8, S2 = 0))
    expect_equal(get_samples_gene_egc("a", "toy", metacells = "M1"), c(S1 = 1 / 8, S2 = 0))
})
