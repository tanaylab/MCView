annotation <- function(cell_type, names = unique(cell_type), color = grDevices::rainbow(length(names))) {
    list(
        metacell_types = tibble(metacell = paste0("M", seq_along(cell_type)), cell_type = cell_type),
        cell_type_colors = tibble(cell_type = names, color = color)
    )
}

test_that("annotation_changes() tells the metacells, cell types and colors that changed", {
    project <- annotation(c("a", "a", "b", "c"), color = c("red", "blue", "green"))
    expect_equal(annotation_changes(project, project), list(metacells = character(0), text = character(0)))
    # the same colors, written differently
    expect_length(annotation_changes(project, annotation(c("a", "a", "b", "c"), color = c("#ff0000", "#0000FF", "green")))$text, 0)

    changed <- annotation_changes(project, annotation(c("a", "d", "b", "a"), names = c("d", "b", "a"), color = c("pink", "blue", "white")))
    expect_equal(changed$metacells, c("M2", "M4"))
    expect_equal(changed$text, c("2 metacells with another cell type", "added d", "removed c", "another color for a", "another order of the cell types"))
    expect_equal(annotation_changes(project, annotation(c("a", "a", "b", "b"), names = c("a", "b", "c"), color = c("red", "blue", "green")))$text, "1 metacell with another cell type")
    expect_equal(annotation_changes(project, annotation(c("a", "a", "b", "c"), names = c("a", "b", "c", 1:4), color = c("red", "blue", "green", rep("black", 4))))$text, "added 4 cell types")
})

test_that("the hover text of a heatmap stays inside the plot", {
    expect_match(hover_text_style(100, 100, 800, 600), "left: 112px; top: 112px; transform: translate(0, 0);", fixed = TRUE)
    expect_match(hover_text_style(700, 550, 800, 600), "left: 688px; top: 538px; transform: translate(-100%, -100%);", fixed = TRUE)
})

test_that("a heatmap without metacells tells why", {
    expect_equal(
        as.character(no_metacells_message(tibble(cell_type = c("a", "b")), tibble(cell_type = c("a", "b")), c("cell types", "zoom"))),
        "No metacells to show with the chosen cell types and zoom."
    )
    unknown <- no_metacells_message(tibble(cell_type = c("T", "B", "B")), tibble(cell_type = as.character(1:20)), "cell types")
    expect_match(unknown, "(T, B...)", fixed = TRUE)
    expect_match(unknown, "(1, 2, 3...)", fixed = TRUE)
    expect_match(unknown, "don't match", fixed = TRUE)
})

test_that("60 cell types have full names in the legend of a heatmap in a window of 1366x768", {
    layout <- heatmap_legend_layout(rep(c(0.12, 0.16), 30), rep(0.06, 5), width = 150 / 96, height = 614 / 96)
    expect_true(layout$fits)
    expect_equal(max(layout$cell_types$col), 1)
    expect_gte(layout$fontsize, 6)
})

# The Markers heatmap of the toy dataset, and the messages it shows
test_toy_heatmap <- function(app, expr, env = parent.frame()) {
    assign("config", list(light_version = FALSE), envir = globalenv()) # local_toy_app() restores it
    withr::local_options(cli.default_handler = function(...) NULL, .local_envir = env)
    markers <- shiny::reactiveVal(rownames(get_mc_data("toy", "mc_mat"))[1:4])
    server <- function(id) {
        heatmap_reactives(id, app$dataset, app$metacell_types, app$gene_modules, app$cell_type_colors, app$globals, markers, shiny::reactiveVal(c(-3, 3)), "Markers")
    }
    expr <- rlang::enquo(expr)
    rlang::inject(testServer(server, !!expr, args = list(id = "h")))
}
local_messages <- function(env = parent.frame()) {
    messages <- new.env()
    messages$shown <- character(0)
    local_mocked_bindings(showNotification = function(ui, ...) messages$shown <- c(messages$shown, as.character(ui)), .env = env)
    messages
}

test_that("dragging or double-clicking a heatmap that is being clustered tells to wait", {
    app <- local_toy_app()
    messages <- local_messages()
    local_mocked_bindings(get_marker_matrix = function(...) rlang::abort("running", class = c("clustering_running", "shiny.silent.error"), n_metacells = 30))
    test_toy_heatmap(app, {
        session$setInputs(heatmap_brush = list(xmin = 2, xmax = 5))
        expect_match(messages$shown, "still being computed", all = FALSE)
        expect_null(metacell_filter())
        messages$shown <- character(0)
        session$setInputs(heatmap_dblclick = list(x = 2, y = 2))
        expect_match(messages$shown, "still being computed", all = FALSE)
    })
})

test_that("a zoom can be reset, and brushed metacells copied, from the title of the heatmap", {
    app <- local_toy_app()
    messages <- local_messages()
    test_toy_heatmap(app, {
        session$setInputs(heatmap_brush = list(xmin = 2, xmax = 5))
        expect_equal(metacell_filter(), colnames(mat())[2:5])
        expect_match(output$shown_metacells$html, "Reset zoom")
        session$setInputs(reset_zoom_title = 1)
        expect_null(metacell_filter())

        session$setInputs(brush_action = "Select", heatmap_brush = list(xmin = 3, xmax = 5))
        expect_match(output$brushed_metacells$html, "3 metacells selected")
        session$setInputs(copy_metacells_title = 1)
        expect_equal(globals$clipboard, colnames(mat())[3:5])

        session$setInputs(gene_select = "X axis", metacell_select = "Metacell A", heatmap_dblclick = list(x = 2, y = 1))
        expect_match(messages$shown, paste0(rownames(mat())[1], " (X axis), ", colnames(mat())[2], " (Metacell A)"), fixed = TRUE, all = FALSE)
    })
})

test_that("a heatmap of cell types that are not in the table of colors shows a message", {
    app <- local_toy_app()
    isolate(app$cell_type_colors(tibble(cell_type = as.character(1:3), color = c("red", "blue", "green"), order = 1:3)))
    test_toy_heatmap(app, {
        session$setInputs(lfp_range = c(-3, 3), midpoint = 0, low_color = "blue", high_color = "red", mid_color = "white", highlight_color = "orange")
        expect_error(output$heatmap, "cell_type_colors.tsv", class = "validation")
    })
})

test_that("the metacells that differ from the project can be selected", {
    app <- local_toy_app()
    test_annotate(app, {
        session$flushReact()
        expect_length(changes()$text, 0)
        types <- metacell_types()
        types$cell_type[c(3, 7)] <- "T"
        metacell_types(types)
        session$flushReact()
        expect_equal(changes()$text, "2 metacells with another cell type")
        session$setInputs(select_changed = 1)
        expect_equal(selected_metacell_types()$metacell, c("mc3", "mc7"))
        session$setInputs(undo_annotation = 1)
        expect_length(changes()$text, 0)
    })
})
