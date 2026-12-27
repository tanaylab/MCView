# 60 metacells of 3 cell types, one of them with a single metacell, in the globals that the app sets
local_plots_dataset <- function(env = parent.frame()) {
    set.seed(60427)
    mcs <- paste0("m", 1:60)
    mat <- matrix(rpois(5 * 60, 40), 5, 60, dimnames = list(paste0("g", 1:5), mcs))
    mat["g1", ] <- c(rep(1, 28), 3000, 5000, seq(10, 400, length.out = 30))
    types <- c(rep("B", 30), rep("NK", 29), "T")
    data <- list(
        mc_mat = mat, mc_sum = colSums(mat),
        metacell_types = tibble(metacell = mcs, cell_type = types, top1_gene = "g1", top2_gene = "g2", top1_lfp = 1, top2_lfp = 0.5),
        cell_type_colors = tibble(cell_type = c("NK", "T", "B"), color = c("green", "blue", "red"), order = 1:3),
        metadata = tibble(metacell = mcs, n = 1:60, batch = rep(c("a", "b", "c", "d"), 15))
    )
    vals <- list(
        mc_data = list(toy = list2env(data)), config = list(), egc_epsilon = 1e-5,
        expr_breaks = c(1e-5, 2e-5, 4e-5, 1e-4, 2e-4, 4e-4, 1e-3, 2e-3, 4e-3, 1e-2, 2e-2, 4e-2, 1e-1, 2e-1, 4e-1, 1)
    )
    existing <- names(vals)[purrr::map_lgl(names(vals), exists, envir = globalenv(), inherits = FALSE)]
    prev <- mget(existing, envir = globalenv())
    withr::defer(
        {
            rm(list = setdiff(names(vals), existing), envir = globalenv())
            purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv()))
        },
        envir = env
    )
    purrr::iwalk(vals, ~ assign(.y, .x, envir = globalenv()))
}

traces_of <- function(fig, type) purrr::keep(fig$x$data, ~ identical(.x$type, type))

test_that("the points of the Cell types plot are drawn once and have the metacell in their hover text", {
    local_plots_dataset()
    fig <- cell_type_plotly(cell_type_gene_boxplot("g1", "toy", plot_type = "sina"))
    boxes <- traces_of(fig, "box")
    points <- traces_of(fig, "scatter")
    expect_length(boxes, 2) # not of the group with a single metacell
    # the outliers of the boxes are hidden, but still are outliers: the whiskers don't reach them
    expect_true(all(purrr::map_dbl(boxes, ~ .x$marker$opacity) == 0))
    expect_true(all(purrr::map_chr(boxes, "boxpoints") == "outliers"))
    expect_equal(sum(purrr::map_int(points, ~ length(.x$x))), 60)
    ids <- unlist(purrr::map(points, ~ .x$customdata[, 1]))
    expect_setequal(ids, paste0("m", 1:60))
    # the box plots have the quartiles of the same values as before
    y <- unlist(purrr::map(boxes, "y"))
    expect_equal(sort(y), sort(unname(log2(get_gene_egc("g1", "toy")[paste0("m", 1:59)] + 1e-5))))
    # not in the units of the log axis
    expect_true(all(purrr::map_chr(boxes, "hoverinfo") == "skip"))
    b <- purrr::detect(points, ~ "m1" %in% .x$customdata[, 1])
    expect_match(b$hovertemplate, "Cell type: B<br />g1: ")
    expect_match(b$hovertemplate, "Metacells in the group: 30<br />Median of the group: [0-9.]+e-")
})

test_that("a violin of the Cell types plot has a hover text, and a single metacell is a point", {
    local_plots_dataset()
    fig <- cell_type_plotly(cell_type_gene_boxplot("g1", "toy", plot_type = "violin"))
    expect_equal(fig$x$layout$xaxis$ticktext, c("NK", "T", "B"))
    violins <- purrr::keep(fig$x$data, ~ identical(.x$fill, "toself"))
    expect_length(violins, 2)
    expect_true(all(purrr::map_lgl(violins, ~ is.null(.x$text) && .x$hoverinfo == "skip")))
    markers <- purrr::keep(fig$x$data, ~ identical(.x$mode, "markers"))
    shown <- purrr::keep(markers, ~ .x$marker$opacity > 0)
    expect_equal(purrr::map_dbl(shown, ~ as.numeric(.x$x)), 2)
    hover <- unlist(purrr::map(purrr::discard(markers, ~ .x$marker$opacity > 0), ~ unique(.x$text)))
    expect_match(hover, "^B<br />30 metacells<br />median: ", all = FALSE)
    expect_length(hover, 2)
    expect_equal(unname(shown[[1]]$customdata[, 1]), "m60")
    # a metadata field with the name of a column of the calculation
    expect_no_error(fig <- cell_type_plotly(cell_type_metadata_boxplot("n", "toy", plot_type = "sina")))
    b <- purrr::detect(fig$x$data, ~ "m7" %in% .x$customdata[, 1])
    expect_equal(unname(b$customdata[b$customdata[, 1] == "m7", 2]), "7")
})

test_that("the panels of the Cell types plot fit their names and values", {
    local_plots_dataset()
    figure <- function(...) cell_type_plotly(cell_type_gene_boxplot("g1", "toy", ...))
    # every panel has its own place, also when the last row is not full
    for (facet_var in c("batch", "cell_type")) {
        for (coord_flip in c(FALSE, TRUE)) {
            fig <- figure(plot_type = "sina", facet_var = facet_var, coord_flip = coord_flip)
            axes <- unique(purrr::map(fig$x$data, ~ c(.x$xaxis, .x$yaxis)))
            place <- function(axis) paste(round(fig$x$layout[[sub("^([xy])", "\\1axis", axis)]]$domain, 3), collapse = "-")
            expect_length(axes, if (facet_var == "batch") 4 else 3)
            expect_equal(anyDuplicated(purrr::map_chr(axes, ~ paste(place(.x[1]), place(.x[2])))), 0)
        }
    }
    # many cell types: panels one under the other, and room for each name
    df <- tibble(`X axis` = rep(paste("cell type", 1:60), 4), `Facet variable` = rep(c("a", "b", "c", "d"), each = 60))
    panels <- cell_type_plot_panels(df)
    expect_equal(c(panels$n_rows, panels$n_cols), c(4, 1))
    expect_gte(cell_type_plot_min_height(y_names = df$`X axis`), 60 * 14)
    expect_lt(figure()$x$minHeight, 300)
    expect_gt(figure(facet_var = "batch", coord_flip = TRUE)$x$minHeight, figure()$x$minHeight)
    # the plot is as high as its box, unless it needs more
    expect_null(figure()$x$layout$height)
})

test_that("the plot of categorical metadata by cell types has no empty (Missing) category", {
    local_plots_dataset()
    p <- cell_type_metadata_confusion("batch", "toy")
    expect_setequal(p$data$`Cell type`, c("B", "NK", "T"))
    expect_setequal(p$data$batch, c("a", "b", "c", "d"))
    types <- get_mc_data("toy", "metacell_types") %>% mutate(cell_type = ifelse(metacell == "m1", NA, cell_type))
    expect_true("(Missing)" %in% cell_type_metadata_confusion("batch", "toy", metacell_types = types)$data$`Cell type`)
})

test_that("the plots of the projection QC tab name the genes and the cell types", {
    local_plots_dataset()
    qc <- tibble(gene = c("g1", "g2", "g3"), max_expr = c(0.01, 0.001, 0.1), correction_factor = c(2, 0.5, 4), type = "other")
    # g1 is fitted in both cell types
    qc <- mutate(qc, fitted_gene_of_B = c(TRUE, TRUE, FALSE), fitted_gene_of_NK = c(TRUE, FALSE, FALSE))
    colors <- tibble(cell_type = c("NK", "B"), color = c("green", "red"))
    local_mocked_bindings(get_gene_qc = function(...) qc, has_atlas = function(...) TRUE, get_mc_data = function(...) colors)
    globals <- reactiveValues(plotly_format = "svg", plotly_width = NULL, plotly_height = NULL, plotly_scale = 1)
    shiny::testServer(function(input, output, session) {
        output$p <- gene_correction_factor_scatter_plot(reactive("toy"), input, globals)
        output$fitted <- fitted_genes_per_cell_type_plot(reactive("toy"), input, globals)
    }, {
        fig <- jsonlite::fromJSON(output$p, simplifyVector = FALSE)$x
        points <- purrr::keep(fig$data, ~ !is.null(.x$customdata))[[1]]
        expect_match(points$hovertemplate, "Correction factor (log2)", fixed = TRUE)
        expect_setequal(unlist(points$customdata), qc$gene)
        expect_false(fig$layout$showlegend)

        # horizontal bars, the first cell type of the atlas on top, and a height that has room for the names
        fig <- jsonlite::fromJSON(output$fitted, simplifyVector = FALSE)$x
        expect_true(all(purrr::map_chr(fig$data, "orientation") == "h"))
        expect_equal(unlist(fig$layout$yaxis$ticktext), c("B", "NK"))
        expect_equal(fig$minHeight, 2 * cell_type_plot_category_px + 100)
        expect_true("B<br />Non-common fitted genes: 1" %in% unlist(purrr::map(fig$data, "text")))
    })
})

test_that("the color bar of a scatter colored by expression has a unit", {
    expect_equal(scatter_colorbar_title("g1", "Gene"), "g1\nExpression\n(log2)")
    expect_equal(scatter_colorbar_title("age", "Metadata"), "age")
})

test_that("groups of few metacells in the Cell types plot are points, and the other groups keep their outliers", {
    local_plots_dataset()
    mc_data$toy$metacell_types$cell_type <<- c(rep("B", 38), rep("NK", 11), rep("T", 11))
    for (plot_type in c("boxplot", "violin", "sina")) {
        fig <- cell_type_plotly(cell_type_gene_boxplot("g1", "toy", plot_type = plot_type))
        expect_equal(fig$x$layout$xaxis$ticktext, c("NK", "T", "B"))
        expect_length(c(traces_of(fig, "box"), purrr::keep(fig$x$data, ~ identical(.x$fill, "toself"))), 1)
        points <- unlist(purrr::map(fig$x$data, ~ .x$customdata[, 1]))
        expect_setequal(points, paste0("m", if (plot_type == "sina") 1:60 else 39:60))
        expect_true(all(purrr::map_dbl(traces_of(fig, "box"), ~ .x$marker$opacity) == (plot_type == "boxplot")))
        # only small groups
        expect_no_error(cell_type_plotly(cell_type_gene_boxplot("g1", "toy", cell_types = c("NK", "T"), plot_type = plot_type)))
        expect_no_error(cell_type_plotly(cell_type_metadata_boxplot("n", "toy", facet_var = "batch", plot_type = plot_type)))
    }
})

test_that("the categories of a metadata field in the Cell types plot have the colors of the field", {
    local_plots_dataset()
    mc_data$toy$metadata_colors <<- list(batch = c(a = "#112233", b = "#445566", c = "#778899"))
    mc_data$toy$metadata$batch[1:4] <<- NA
    for (p in list(cell_type_gene_boxplot("g1", "toy", x_axis_var = "batch"), cell_type_metadata_boxplot("n", "toy", x_axis_var = "batch"))) {
        scale <- p$scales$get_scales("fill")
        expect_equal(unname(scale$palette(5)[c("a", "b", "c", "d", "(Missing)")]), c("#112233", "#445566", "#778899", "gray", "gray"))
    }
})
