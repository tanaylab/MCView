# condition: treated in mc1-mc12, control in mc13-mc24, washed in mc25 and mc26, no value in mc27-mc29, and mc30 is not in
# the metadata
local_metadata_app <- function(env = parent.frame()) {
    app <- local_toy_app(env)
    mc_data$toy$metadata <- tibble(
        metacell = paste0("mc", 29:1),
        condition = rev(c(rep(c("treated", "control"), each = 12), rep("washed", 2), NA, "", "(Missing)")),
        old = metacell %in% c("mc1", "mc13"),
        `condition: treated` = 0.5
    )
    app
}

test_comparison <- function(app, expr) {
    expr <- rlang::enquo(expr)
    server <- function(input, output, session) {
        groups <- metadata_comparison(input, output, session, app$dataset, app$metacell_types, app$cell_type_colors, app$globals)
        df <- mc_mc_gene_scatter_df_reactive(app$dataset, input, output, session, app$metacell_types, app$cell_type_colors, app$globals, metadata_groups = groups)
    }
    rlang::inject(testServer(server, !!expr))
}

test_that("metacells are compared by the categories of a metadata field, within the chosen cell types", {
    app <- local_metadata_app()
    test_comparison(app, {
        session$setInputs(mode = "Metadata", metadata_field = "condition", metacell1 = "treated", metacell2 = "control")
        expect_setequal(groups()$a, paste0("mc", 1:12))
        expect_setequal(groups()$b, paste0("mc", 13:24))
        expect_equal(groups()$n_missing, 4)
        expect_match(output$metadata_note$html, "Without a value of condition, so in neither: 4 metacells.", fixed = TRUE)

        # the numbers, from the matrix
        a <- rowSums(mc_data$toy$mc_mat[, 1:12])
        b <- rowSums(mc_data$toy$mc_mat[, 13:24])
        fold <- log2(a / sum(a) + 1e-5) - log2(b / sum(b) + 1e-5)
        expect_equal(df()$diff, unname(fold[df()$gene]))
        expect_equal(diff_expr_compared(input), c("condition: treated", "condition: control"))

        # all the others: the metacells of the other categories
        session$setInputs(metacell2 = all_other_categories)
        expect_setequal(groups()$b, paste0("mc", 13:26))
        expect_equal(diff_expr_compared(input)[2], "all the others")
        session$setInputs(metacell1 = all_other_categories, metacell2 = "treated")
        expect_setequal(groups()$a, paste0("mc", 13:26))

        # within a cell type, by the current annotation
        session$setInputs(metacell1 = "treated", metacell2 = "control", metadata_cell_types = "NK")
        expect_setequal(groups()$a, c("mc11", "mc12"))
        expect_match(output$metadata_note$html, "so few metacells")
        app$metacell_types(app$metacell_types() %>% mutate(cell_type = ifelse(metacell == "mc1", "NK", cell_type)))
        session$flushReact()
        expect_setequal(groups()$a, c("mc1", "mc11", "mc12"))
        expect_equal(diff_expr_compared(input), c("condition: treated (NK)", "condition: control (NK)"))
        session$setInputs(metadata_cell_types = c("NK", "T"))
        expect_equal(diff_expr_compared(input)[1], "condition: treated (2 cell types)")

        # the clipboard
        app$globals$clipboard <- c("mc12", "mc14", "mc27")
        session$setInputs(filter_by_clipboard = TRUE)
        expect_equal(groups()[c("a", "b")], list(a = "mc12", b = "mc14"))
    })
})

test_that("a comparison by metadata that can't be made says why", {
    app <- local_metadata_app()
    test_comparison(app, {
        session$setInputs(mode = "Metadata", metadata_field = "condition", metacell1 = "washed", metacell2 = "control", metadata_cell_types = "NK")
        expect_error(df(), "No metacells of condition: washed (NK).", fixed = TRUE, class = "validation")
        session$setInputs(metacell2 = "washed")
        expect_error(df(), "two different categories")
        # the choice of another mode, or of another field
        session$setInputs(metacell2 = "B")
        expect_error(df(), "^$", class = "shiny.silent.error")
        # a logical field has categories, and a fraction doesn't
        session$setInputs(metadata_field = "old", metacell1 = "TRUE", metacell2 = "FALSE", metadata_cell_types = NULL)
        expect_equal(groups()$a, c("mc1", "mc13"))
        expect_no_match(output$metadata_select$html, "condition: treated", fixed = TRUE)
        mc_data$toy$metadata <- mc_data$toy$metadata %>% select(metacell, `condition: treated`)
        app$cell_type_colors(app$cell_type_colors() %>% mutate(order = 3:1))
        session$flushReact()
        expect_match(output$metadata_select$html, "Numeric fields")
    })
})

test_that("Diff. Expression offers the metadata only in projects that have it", {
    local_metadata_app()
    for (new_look in c(TRUE, FALSE)) {
        withr::local_options(mcview_new_look = new_look)
        ui <- function() paste(as.character(mod_mc_mc_ui("x")), as.character(tagList(mod_mc_mc_sidebar_ui("x"))))
        mc_data$toy$metadata <- tibble(metacell = "mc1", condition = "treated")
        expect_match(ui(), "value=\"Metadata\"")
        rm("metadata", envir = mc_data$toy)
        expect_no_match(ui(), "value=\"Metadata\"")
    }
})

test_that("a link can have several values of an input", {
    told <- c()
    local_mocked_bindings(showNotification = function(ui, ...) told <<- c(told, as.character(ui)))
    session <- MockShinySession$new()
    session <- list(ns = NS("mc_mc"), clientData = list(url_search = "?tab=mc_mc&types=NK&types=gone&types=T&mode=x"), userData = new.env())
    expect_equal(link_value(session, "types", c("B", "NK", "T"), NULL), c("NK", "T"))
    expect_equal(told, "\"gone\", which is in the link, is not in this app")
    expect_equal(link_value(session, "mode", c("x", "y"), "y"), "x")
    expect_equal(link_value(session, "other", "a", "a"), "a")
})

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
