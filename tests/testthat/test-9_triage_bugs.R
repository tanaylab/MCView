# mc_data is a global variable of the app: until the calling test ends
local_mc_data <- function(data, envir = parent.frame()) {
    prev <- mget("mc_data", envir = globalenv(), ifnotfound = list(NULL))
    withr::defer(assign("mc_data", prev$mc_data, envir = globalenv()), envir = envir)
    assign("mc_data", data, envir = globalenv())
}

test_that("the expression of a dataset projected on an atlas is the fraction of all its UMIs, and the corrected one of the UMIs of the atlas genes", {
    mat <- matrix(c(80, 20, 100, 60, 20, 20), nrow = 3, dimnames = list(c("g1", "g2", "query_only"), c("M1", "M2")))
    corrected <- mat
    corrected["query_only", ] <- 0
    env <- new.env()
    env$mc_mat <- mat
    env$mc_mat_corrected <- corrected
    env$mc_sum <- c(100, 80)
    env$mc_dimnames <- list(genes = rownames(mat), metacells = colnames(mat))
    local_mc_data(list(query = env))

    expect_equal(get_gene_egc("g1", "query"), c(M1 = 0.4, M2 = 0.6))
    expect_equal(unname(colSums(get_mc_egc("query"))), c(1, 1))
    expect_equal(get_gene_egc("g1", "query", corrected = TRUE), c(M1 = 0.8, M2 = 0.75))
    expect_equal(get_metacells_egc(c("M1", "M2"), "query", corrected = TRUE)["g2", ], c(M1 = 0.2, M2 = 0.25))

    # without an atlas: the sums of the import
    rm("mc_mat_corrected", "mc_mat_sum", envir = env)
    expect_equal(unname(get_mc_sum("query")), c(100, 80))
})

test_that("a cell type with two colors doesn't duplicate its metacells", {
    colors <- tibble::tibble(cell_type = c("B", "T", "B"), color = c("red", "blue", "green"), order = 1:3)
    types <- tibble::tibble(metacell = c("M1", "M2", "M3"), cell_type = c("B", "T", "B"))
    local_mc_data(list(d = list(metacell_types = types, cell_type_colors = colors)))
    res <- get_metacell_types_data("d")
    expect_equal(res$metacell, c("M1", "M2", "M3"))
    expect_equal(res$mc_col, c("red", "blue", "red"))

    expect_warning(parsed <- parse_cell_type_colors(colors), "more than one color")
    expect_equal(parsed$color, c("red", "blue"))
    expect_no_warning(parse_cell_type_colors(colors[c(1, 2, 1), ]))
})

test_that("long names of metadata fields are broken into lines", {
    expect_equal(wrap_legend_title("age"), "age")
    title <- wrap_legend_title("fraction_of_cells_from_treated_animals of day 10")
    expect_true(all(nchar(strsplit(title, "\n")[[1]]) <= 18))
    expect_equal(gsub("\\s", "", title), "fraction_of_cells_from_treated_animalsofday10")
    expect_equal(gsub("\n", "", wrap_legend_title(strrep("a", 50))), strrep("a", 50))
})
