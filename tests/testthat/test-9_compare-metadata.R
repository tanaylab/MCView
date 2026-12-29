local_query_app <- function(env = parent.frame()) {
    app <- local_toy_app(env)
    mats <- list(NK = rep(c(0, 0.25, 1), each = 10), T = rep(c(0, 0.75, 0), each = 10), B = rep(c(1, 0, 0), each = 10))
    mc_data$toy$query_atlas_cell_type_fracs <- purrr::imap_dfr(mats, ~ tibble(metacell = paste0("mc", 1:30), type = .y, fraction = .x))
    mc_data$toy$atlas <- list2env(list(cell_type_colors = mc_data$toy$cell_type_colors))
    app
}

test_that("the columns of the type predictions are the metacells, and those that are not selected are faded", {
    local_query_app()
    mat <- type_predictions_mat("toy")
    expect_equal(unname(rowSums(mat)), rep(1, 30))
    colors <- c(B = "blue", NK = "green", T = "red")
    p <- plot_type_predictions(mat, colors, get_metacell_types_data("toy"), colors, selected = c("mc11", "mc12"))
    bars <- p$build$data[[1]]
    # the bars of a metacell, from the bottom, are of the types that it has, and their heights are the fractions
    i <- match("mc11", rownames(mat))
    expect_equal(sum(bars$ymax[bars$x == i] - bars$ymin[bars$x == i]), 1)
    expect_setequal(bars$fill[bars$x == i], c("green", "red"))
    expect_equal(with(bars[bars$x == i & bars$fill == "red", ], ymax - ymin), 0.75)
    faded <- p$build$data[[2]]
    columns <- unlist(purrr::map2(faded$xmin, faded$xmax, ~ seq(.x + 0.5, .y - 0.5)))
    expect_setequal(rownames(mat)[columns], setdiff(rownames(mat), c("mc11", "mc12")))

    expect_equal(type_fractions_text(c(NK = 0.25, B = 0, T = 0.746, Mono = 0.004)), c("T: 75%", "NK: 25%", "Mono: <1%"))
    expect_equal(type_fractions_text(rlang::set_names(rep(0.25, 4), letters[1:4]), n = 2), c("a: 25%", "b: 25%", "2 others: 50%"))
})

test_that("metacells are selected in the type predictions by dragging and by cell type, and zoomed, copied and compared", {
    app <- local_query_app()
    updated <- list()
    local_mocked_bindings(
        updateRadioGroupButtons = function(session, id, selected) updated[[id]] <<- selected,
        updatePickerInput = function(...) NULL,
        .package = "shinyWidgets"
    )
    local_mocked_bindings(runjs = function(...) NULL, .package = "shinyjs")
    group <- reactiveVal("mc30")
    columns <- rownames(type_predictions_mat("toy"))
    testServer(function(input, output, session) {
        type_predictions_outputs(input, output, session, app$dataset, app$metacell_types, app$cell_type_colors, app$metacell_types, group, app$globals)
    }, {
        session$setInputs(types_brush_action = "Select", types_brush = list(xmin = 2.6, xmax = 5.2), mode = "Type")
        expect_match(output$types_selected$html, "3 metacells selected")
        session$setInputs(types_copy = 1, types_compare = 1)
        expect_equal(app$globals$clipboard, columns[3:5])
        expect_equal(group(), columns[3:5])
        expect_equal(updated$mode, "Group")

        # by the current cell types
        app$metacell_types(app$metacell_types() %>% mutate(cell_type = ifelse(metacell == "mc1", "NK", cell_type)))
        session$setInputs(types_selected_types = "NK", types_copy = 2)
        expect_setequal(app$globals$clipboard, paste0("mc", c(1, 11:20)))
        session$setInputs(types_zoom_selected = 1)
        expect_match(output$types_zoom$html, "11 of 30 metacells")

        # dragging replaces them, also after the list of cell types is emptied, and is over the columns of the zoom
        session$setInputs(types_brush = list(xmin = -1, xmax = 2))
        session$setInputs(types_selected_types = NULL)
        session$setInputs(types_copy = 3)
        expect_equal(app$globals$clipboard, intersect(columns, paste0("mc", c(1, 11:20)))[1:2])

        session$setInputs(types_reset_zoom = 1, types_clear = 1)
        expect_error(output$types_zoom$html)
        expect_match(output$types_selected$html, "Select metacells")
        session$setInputs(types_brush_action = "Zoom", types_brush = list(xmin = 1, xmax = 4))
        expect_match(output$types_zoom$html, "4 of 30 metacells")

        session$setInputs(types_hover = list(x = 2, coords_css = list(x = 10, y = 10)))
        expect_match(output$types_hover_info$html, paste0("Metacell: ", columns[2], "<br/>"), fixed = TRUE)
        session$setInputs(mode = "Group", types_dblclick = list(x = 2))
        expect_equal(group(), columns[c(3:5, 2)])
    })
})
