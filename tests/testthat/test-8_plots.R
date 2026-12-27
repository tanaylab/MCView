# A dataset of 12 metacells, 4 of each of 3 cell types, in the globals that the app sets
local_toy_dataset <- function(..., env = parent.frame()) {
    set.seed(60427)
    mcs <- paste0("m", 1:12)
    genes <- paste0("g", 1:30)
    mat <- matrix(rpois(30 * 12, 40), 30, 12, dimnames = list(genes, mcs))
    mat["g1", ] <- seq(1, 400, length.out = 12)
    coords <- setNames(as.numeric(1:12), mcs)
    data <- list(
        mc_mat = mat,
        mc_sum = colSums(mat),
        metacell_types = tibble(
            metacell = mcs, cell_type = rep(c("B", "NK", "T"), each = 4),
            top1_gene = "g1", top2_gene = "g2", top1_lfp = 1, top2_lfp = 0.5
        ),
        cell_type_colors = tibble(cell_type = c("B", "NK", "T"), color = c("red", "green", "blue"), order = 1:3),
        mc2d = list(mc_x = coords, mc_y = rev(coords) %>% setNames(mcs), graph = tibble(mc1 = "m1", mc2 = "m12"))
    )
    data <- utils::modifyList(data, list(...))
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

toy_types <- function() get_mc_data("toy", "metacell_types")

# the traces with points of a plotly figure (without the ones that only hold a color bar or a legend entry)
marker_traces <- function(fig, min_points = 2) {
    purrr::keep(plotly::plotly_build(fig)$x$data, ~ identical(.x$mode, "markers") && length(.x$x) >= min_points)
}

metacell_colors_shown <- function(trace) {
    setNames(unlist(trace$marker$color), unlist(trace$customdata[, 1]))
}

test_that("the 2D projection's color bar shows the values and has the requested limits", {
    local_toy_dataset()
    enrich <- log2(get_gene_fp("g1", "toy"))
    tr <- marker_traces(mc2d_plot_gene_ggp("toy", "g1", stat = "enrichment", min_lfp = -1, max_lfp = 2))[[1]]
    expect_equal(c(tr$marker$cmin, tr$marker$cmax), c(-1, 2))
    shown <- metacell_colors_shown(tr)
    expect_equal(as.numeric(shown), unname(pmin(pmax(enrich, -1), 2)[names(shown)]))

    tr <- marker_traces(mc2d_plot_gene_ggp("toy", "g1", min_expr = -18, max_expr = -5))[[1]]
    expect_equal(c(tr$marker$cmin, tr$marker$cmax), c(-18, -5))

    # a single value
    tr <- marker_traces(mc2d_plot_gene_ggp("toy", "g1", min_expr = -5, max_expr = -5))[[1]]
    expect_length(tr$x, 12)
})

test_that("points that all have the same value are colored by the limits", {
    # the color of the points, and the colors of the color bar
    colors_of <- function(fig) {
        traces <- purrr::keep(fig$x$data, ~ identical(.x$mode, "markers"))
        bar <- purrr::detect(traces, ~ !is.null(.x$marker$colorscale))
        points <- purrr::detect(traces, ~ length(.x$x) == 12)
        list(points = unique(unlist(points$marker$color)), bar = unname(bar$marker$colorscale[, 2]))
    }
    for (score in c(0, 1)) {
        md <- tibble(metacell = paste0("m", 1:12), score = score)
        local_toy_dataset(metadata = md, metadata_colors = list(score = list(colors = c("blue", "white", "red"), breaks = c(0, 0.5, 1))))
        shown <- colors_of(mc2d_plot_metadata_ggp("toy", "score"))
        expect_equal(col2rgb(shown$bar[c(1, 101)]), col2rgb(c("blue", "red")))
        expect_equal(shown$points, shown$bar[1 + 100 * score])
    }
    shown <- colors_of(mc2d_plot_gene_ggp("toy", "g1", stat = "enrichment", min_lfp = -9, max_lfp = -8))
    expect_equal(shown$points, shown$bar[101])
})

test_that("metadata is colored in the 2D projection and in scatter plots by its color breaks", {
    md <- tibble(metacell = paste0("m", 1:12), score = seq(-0.2, 0.6, length.out = 12))
    local_toy_dataset(metadata = md, metadata_colors = list(score = list(colors = c("blue", "white", "red"), breaks = c(0, 0.5, 1))))
    fig <- mc2d_plot_metadata_ggp("toy", "score")
    tr <- marker_traces(fig)[[1]]
    expect_equal(c(tr$marker$cmin, tr$marker$cmax), c(0, 1))
    shown <- metacell_colors_shown(tr)
    expect_equal(unname(shown[md$metacell]), pmax(md$score, 0))

    p <- plot_mc_scatter("toy", "g1", "g2", "score", x_type = "Gene", y_type = "Gene", color_type = "Metadata", plot_text = FALSE)
    bar <- purrr::keep(p$x$data, ~ !is.null(.x$marker$colorbar))[[1]]$marker$colorbar
    # (numbers with a unicode minus)
    expect_equal(range(as.numeric(gsub("\u2212", "-", unlist(bar$ticktext)))), c(0, 1))
})

test_that("the weights of a query metacell are colored in the atlas by the threshold", {
    local_toy_dataset()
    metadata <- tibble(metacell = paste0("m", 1:12), Weight = c(0.21, 0.1, rep(0, 10)))
    for (threshold in c(0, 0.5, 1)) {
        breaks <- c(0, seq(threshold, 1, length.out = 6))
        tr <- marker_traces(mc2d_plot_metadata_ggp("toy", "Weight", metadata = metadata, colors = c("white", viridis::viridis_pal()(6)), color_breaks = breaks))[[1]]
        expect_equal(c(tr$marker$cmin, tr$marker$cmax), c(0, 1))
    }
})

test_that("the 2D projection is colored by fields with the name of another column", {
    md <- tibble(metacell = paste0("m", 1:12), x = 12:1 / 10, y = rep(c("a", "b"), 6), cell_type = rep(c("p", "q", "r"), 4), mc_age = 1:12, Age = 1:12)
    local_toy_dataset(metadata = md)
    for (field in c("x", "mc_age", "Age")) {
        tr <- marker_traces(mc2d_plot_metadata_ggp("toy", field))[[1]]
        ids <- unlist(tr$customdata[, 1])
        expect_equal(as.numeric(tr$x), as.numeric(sub("m", "", ids)))
        expect_equal(as.numeric(tr$marker$color), md[[field]][match(ids, md$metacell)])
    }
    for (field in c("y", "cell_type")) {
        # (each category has also a trace with one point, below the edges)
        traces <- purrr::keep(marker_traces(mc2d_plot_metadata_ggp("toy", field)), ~ isTRUE(.x$showlegend))
        shown <- purrr::map_dfr(traces, ~ tibble(metacell = unlist(.x$customdata[, 1]), value = .x$name, x = as.numeric(.x$x)))
        expect_setequal(shown$metacell, md$metacell)
        expect_equal(shown$value, md[[field]][match(shown$metacell, md$metacell)])
        expect_equal(shown$x, as.numeric(sub("m", "", shown$metacell)))
    }
    # the cell types themselves
    types <- toy_types() %>% rename(`Cell type` = cell_type)
    traces <- marker_traces(mc2d_plot_metadata_ggp("toy", "Cell type", metadata = types, colors = c(B = "red", NK = "green", T = "blue"))) %>% purrr::keep(~ isTRUE(.x$showlegend))
    expect_equal(purrr::map_chr(traces, "name"), c("B", "NK", "T"))
})

test_that("the points stay in place when coloring by a gene module named x", {
    local_toy_dataset()
    tr <- marker_traces(mc2d_plot_gene_ggp("toy", c("g1", "g2"), gene_name = "x"))[[1]]
    expect_equal(as.numeric(tr$x), 1:12)
})

test_that("a gene module without genes shows a message in the 2D projection", {
    local_toy_dataset()
    expect_error(mc2d_plot_gene_ggp("toy", character(0), gene_name = "empty"), "no genes", class = "validation")
})

test_that("the clipboard has a color for the metacells that are not selected", {
    local_toy_dataset()
    metadata <- tibble(metacell = paste0("m", 1:12), Clipboard = rep(c("selected", "not selected"), 6))
    expect_setequal(names(get_metadata_colors("toy", "Clipboard")), metadata$Clipboard)
    traces <- marker_traces(mc2d_plot_metadata_ggp("toy", "Clipboard", metadata = metadata))
    expect_false(anyNA(purrr::map_chr(traces, ~ unlist(.x$marker$color)[1])))
})

test_that("a scatter of a gene and a metadata field with the same name shows both", {
    md <- tibble(metacell = paste0("m", 1:12), g1 = 12:1)
    local_toy_dataset(metadata = md)
    p <- plot_mc_scatter("toy", "g1", "g1", "g1", x_type = "Gene", y_type = "Metadata", color_type = "Metadata", plot_text = FALSE)
    expect_match(p$x$layout$title$text, "Correlation: -")
    tr <- purrr::keep(p$x$data, ~ identical(.x$mode, "markers") && length(.x$x) == 12)[[1]]
    ids <- unlist(tr$customdata[, 1])
    expect_equal(as.numeric(tr$y), md$g1[match(ids, md$metacell)])
    expect_equal(as.numeric(tr$x), unname(log2(get_gene_egc("g1", "toy") + 1e-5)[ids]))
})

test_that("the cell types tab filters the cell types also with metadata on the x axis", {
    md <- tibble(metacell = paste0("m", 1:12), batch = rep(c("a", "b"), 6), score = 1:12)
    local_toy_dataset(metadata = md)
    p <- cell_type_gene_boxplot("g1", "toy", cell_types = "B", x_axis_var = "batch")
    expect_setequal(p$data$metacell, paste0("m", 1:4))
    p <- cell_type_metadata_boxplot("score", "toy", cell_types = "B", x_axis_var = "batch")
    expect_setequal(p$data$metacell, paste0("m", 1:4))
    # without a filter, and with the cell types on the x axis
    expect_equal(nrow(cell_type_gene_boxplot("g1", "toy", x_axis_var = "batch")$data), 12)
    expect_equal(nrow(cell_type_gene_boxplot("g1", "toy", cell_types = c("B", "T"))$data), 8)
})

test_that("custom limits of the y axis keep the values of the box plots", {
    md <- tibble(metacell = paste0("m", 1:12), score = c(0, 1:11))
    local_toy_dataset(metadata = md)
    middle <- function(...) ggplot_build(cell_type_metadata_boxplot("score", "toy", ...))$data[[1]]$middle
    expect_equal(middle(custom_ylim = c(0, 5)), middle())
    expect_equal(middle(custom_ylim = c(0, 5), coord_flip = TRUE), middle())
    y_range <- function(p) ggplot_build(p)$layout$panel_params[[1]]$y.range
    expect_equal(y_range(cell_type_metadata_boxplot("score", "toy", custom_ylim = c(2, 5)) + scale_y_continuous(expand = c(0, 0))), c(2, 5))

    middle <- function(...) ggplot_build(cell_type_gene_boxplot("g1", "toy", log_scale = TRUE, ...))$data[[1]]$middle
    expect_equal(middle(custom_ylim = c(0, 0.1)), middle())
    expect_no_error(plotly::ggplotly(cell_type_gene_boxplot("g1", "toy", log_scale = TRUE, custom_ylim = c(0, 0.1))))
    # no positive value in the limits
    expect_no_error(plotly::ggplotly(cell_type_gene_boxplot("g1", "toy", log_scale = TRUE, custom_ylim = c(-2, -1))))
})

test_that("cell types are compared with any categorical field, with both normalizations", {
    md <- tibble(metacell = paste0("m", 1:12), batch = rep(c("a", "b"), 6), rare = rep(c(TRUE, FALSE), c(3, 9)), with_na = c(NA, rep("a", 11)), one = "z", cell_type = rep(c("p", "q"), 6))
    local_toy_dataset(metadata = md)
    for (field in setdiff(names(md), "metacell")) {
        for (color_by in c("X axis", "Y Axis")) {
            p <- cell_type_metadata_confusion(field, "toy", color_by = color_by)
            expect_no_error(plotly::ggplotly(p))
            expect_equal(sum(p$data$`# of metacells`), 12)
            counts <- p$data %>% group_by(cell_type = as.character(`Cell type`)) %>% summarise(n = sum(`# of metacells`)) %>% filter(n > 0)
            expect_equal(counts, tibble(cell_type = c("B", "NK", "T"), n = 4L))
        }
    }
})

test_that("the cell types tab uses the session's cell types with categorical metadata", {
    md <- tibble(metacell = paste0("m", 1:12), batch = rep(c("a", "b"), 6))
    local_toy_dataset(metadata = md)
    types <- toy_types() %>% mutate(cell_type = ifelse(cell_type == "B", "B renamed", cell_type))
    colors <- tibble(cell_type = c("B renamed", "NK", "T"), color = c("red", "green", "blue"), order = 1:3)
    args <- NULL
    local_mocked_bindings(cell_type_metadata_confusion = function(...) {
        args <<- list(...)
        NULL
    })
    shiny::testServer(
        mod_cell_type_server,
        args = list(dataset = reactive("toy"), metacell_types = reactive(types), cell_type_colors = reactive(colors), gene_modules = reactive(tibble(gene = character(0), module = factor())), globals = reactiveValues()),
        {
            session$setInputs(
                boxplot_axis_type = "Metadata", boxplot_axis_var = "batch", x_axis_type = "cell_types", boxplot_cell_types = colors$cell_type,
                cell_type_filter = "NK", plot_type = "boxplot", facet_by = "none", confusion_color_by = "X axis"
            )
            try(output$cell_type_boxplot, silent = TRUE)
            expect_equal(args$cell_type_colors, colors)
            expect_equal(args$cell_types, colors$cell_type)
            session$setInputs(x_axis_type = "metadata", x_axis_metadata_var = "batch", x_axis_categories = c("a", "b"))
            try(output$cell_type_boxplot, silent = TRUE)
            expect_equal(args$cell_types, "NK")
        }
    )
})

toy_cells <- function() {
    # s1 has no NK cells
    tibble(
        cell_id = paste0("c", 1:20), samp_id = rep(c("s1", "s2"), each = 10),
        metacell = c(paste0("m", c(1:4, 9:12, 1, 9)), paste0("m", c(5:8, 1:4, 9, 9))),
        age = rep(c(10, 20), each = 10), sex = rep(c("F", "M"), each = 10), batch = rep(c("a", "b"), 10), umis = 1:20
    )
}

test_that("the samples scatter shows the fraction of a cell type in all the samples", {
    local_toy_dataset(cell_metadata = toy_cells())
    samples_plot <- function(...) plot_sample_scatter("toy", ..., plot_text = FALSE)
    fractions <- c(s1 = 0, s2 = 0.4)

    p <- samples_plot("NK", "age", x_type = "Cell type", y_type = "Metadata")
    expect_equal(setNames(layer_data(p)$x, p$data$samp_id), fractions)
    p <- samples_plot("age", "NK", x_type = "Metadata", y_type = "Cell type")
    expect_equal(setNames(layer_data(p)$y, p$data$samp_id), fractions)
    # the same cell type on an axis and as the color
    p <- samples_plot("NK", "age", "NK", x_type = "Cell type", y_type = "Metadata", color_type = "Cell type")
    expect_equal(setNames(layer_data(p)$x, p$data$samp_id), fractions)
    expect_equal(setNames(p$data$color_values, p$data$samp_id), fractions)
    expect_match(p$data$Sample[p$data$samp_id == "s2"], "NK: 40%.*NK: 40%")
    expect_no_error(plotly::ggplotly(p, tooltip = "tooltip_text"))
})

test_that("the samples can be colored by numeric fields and by fields with a value per sample", {
    local_toy_dataset(cell_metadata = toy_cells())
    fields <- sample_color_fields("toy")
    expect_setequal(fields, c("age", "sex", "umis"))
    for (field in fields) {
        p <- plot_sample_scatter("toy", "age", "umis", field, color_type = "Metadata", plot_text = FALSE)
        expect_no_error(plotly::ggplotly(p, tooltip = "tooltip_text"))
    }
    expect_equal(plot_sample_scatter("toy", "age", "umis", plot_text = FALSE) %>% layer_data() %>% dplyr::pull(y), c(5.5, 15.5))
})

test_that("gene trajectories are drawn at the times of the flow", {
    probs <- matrix(0, 12, 5)
    probs[, 3:5] <- 1 / 12
    local_toy_dataset(mct_probs_trans = list(m1 = list(probs = probs)), time_annot = tibble(time_bin = 1:5, time_desc = c(6.5, 7, 7.5, 8, 8.5)))
    for (genes in list(c("g1", "g2"), "g1")) {
        p <- plot_gene_trajectory("toy", genes, "m1")
        expect_equal(p$data$time[p$data$gene == "g1"], c(7.5, 8, 8.5))
    }
    expect_equal(rownames(calc_mc_egc_t("toy", "m1")), paste0("g", 1:30))
})

test_that("the vein plot of a gene doesn't use the hidden cell type focus", {
    local_toy_dataset()
    foc_type <- "unset"
    local_mocked_bindings(plot_vein = function(..., foc_type) foc_type <<- foc_type)
    shiny::testServer(
        mod_flow_server,
        args = list(dataset = reactive("toy"), metacell_types = reactive(toy_types()), cell_type_colors = reactive(get_mc_data("toy", "cell_type_colors")), gene_modules = reactive(NULL), globals = reactiveValues()),
        {
            session$setInputs(color_gene_vein = "Cell type", vein_gene_foc_type = "NK", gene = "g1")
            try(output$gene_vein_plot, silent = TRUE)
            expect_equal(foc_type, "NK")
            session$setInputs(color_gene_vein = "Gene")
            try(output$gene_vein_plot, silent = TRUE)
            expect_null(foc_type)
        }
    )
})

test_that("a legend click of the 2D projection is forwarded only when it shows the cell types", {
    calls <- 0
    local_mocked_bindings(plotlyProxyInvoke = function(...) calls <<- calls + 1, .package = "plotly")
    shiny::testServer(function(input, output, session) connect_gene_plots(input, output, session, session$ns, source = "src"), {
        session$setInputs(color_proj = "Metadata", color_by_var = "Cell type")
        session$setInputs(`plotly_restyle-src` = '[{"visible":["legendonly"]},[0,4]]')
        expect_equal(calls, 0)
        session$setInputs(color_proj = "Cell type")
        session$setInputs(`plotly_restyle-src` = '[{"visible":["legendonly"]},[0,5]]')
        expect_equal(calls, 1)
    })
})

test_that("clicks in the atlas projection don't reach the Query tab", {
    sources <- c()
    local_mocked_bindings(
        render_2d_plotly = function(..., source) {
            sources <<- c(sources, source)
            plotly::renderPlotly(NULL)
        },
        projection_selectors = function(...) NULL
    )
    atlas <- list2env(list(metadata = tibble(metacell = "a1", score = 1)))
    local_toy_dataset(atlas = atlas)
    shiny::testServer(
        mod_atlas_server,
        args = list(dataset = reactive("toy"), metacell_types = reactive(toy_types()), cell_type_colors = reactive(NULL), gene_modules = reactive(NULL), globals = reactiveValues()),
        expect_false("proj_mc_plot_proj_tab" %in% sources)
    )
    expect_length(sources, 1)
})

test_that("the atlas projection can't be colored by the clipboard, which has metacells of the query", {
    md <- tibble(metacell = paste0("m", 1:12), score = 1:12)
    local_toy_dataset(metadata = md, atlas = list2env(list(metadata = md)))
    choices <- NULL
    local_mocked_bindings(update_gene_select = function(...) NULL)
    local_mocked_bindings(updateVirtualSelect = function(..., inputId, choices) if (inputId == "color_proj_metadata") choices <<- choices, .package = "shinyWidgets")
    assign("default_gene1", "g1", envir = globalenv())
    withr::defer(rm("default_gene1", envir = globalenv()))
    for (atlas in c(TRUE, FALSE)) {
        shiny::testServer(function(input, output, session) projection_selectors(session$ns, reactive("toy"), output, input, reactive(tibble(gene = character(0), module = factor())), reactiveValues(), session, atlas = atlas), {
            session$flushReact()
        })
        expect_equal(unname(unlist(choices)), c(if (!atlas) "Clipboard", "score"))
    }
})

test_that("the zero-fold values are labelled as natural logs", {
    df <- tibble(gene = c("g1", "g2"), avg = c(-5, -6), zero_fold = log(c(40, 20)), obs = c(39, 19), exp = 0, type = "other", metacell = "m1")
    local_toy_dataset(gene_zero_fold = df)
    shiny::testServer(function(input, output, session) {
        output$plot <- zero_fold_gene_plot(reactive("toy"), input, reactiveValues(plotly_format = "svg", plotly_width = 1, plotly_height = 1, plotly_scale = 1))
        output$table <- zero_fold_table(reactive("toy"), input)
    }, {
        session$setInputs(show_zero_fold_table = TRUE)
        expect_match(output$plot, "ln(# of zero cells / expected)", fixed = TRUE)
        expect_no_match(output$plot, "log2(# of zero cells", fixed = TRUE)
        expect_match(output$table, "ln(FC)", fixed = TRUE)
    })
})
