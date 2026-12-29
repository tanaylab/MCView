test_that("\"Where to start\" sets both axes of the gene/gene plot, and opens its tab without chosen genes", {
    withr::local_options(mcview_new_look = TRUE)
    app <- local_toy_app()
    config$tabs <<- c("Genes", "Markers")
    config$selected_gene1 <<- "g1"
    config$selected_gene2 <<- "g2"
    tab_defs <<- list("Genes" = list(title = "Genes", module_name = "gene_mc"), "Markers" = list(title = "Markers", module_name = "markers"))
    shown <- c()
    opened <- c()
    told <- c()
    chosen <- list()
    local_mocked_bindings(
        select_axis_gene = function(session, input, axis, gene, ...) shown <<- c(shown, paste(axis, gene)),
        update_gene_select = function(session, id, dataset, selected = NULL, ...) chosen[[id]] <<- selected,
        showNotification = function(ui, ...) told <<- c(told, ui)
    )
    local_mocked_bindings(updateTabItems = function(session, id, selected) opened <<- c(opened, selected), .package = "shinydashboard")
    local_mocked_bindings(runjs = function(...) NULL, .package = "shinyjs")
    withr::defer(rm("default_gene1", "default_gene2", envir = globalenv()))
    assign("default_gene1", "g1", envir = globalenv())
    assign("default_gene2", "g2", envir = globalenv())

    testServer(function(input, output, session) {
        globals <- reactiveValues(active_tabs = config$tabs)
        tab_links_reactives(input, session, reactive("toy"), globals, function() "gene_mc")
        about_start_reactives(input, output, session, reactive("toy"), app$metacell_types, app$cell_type_colors, globals)
    }, {
        session$flushReact()
        session$flushReact() # (the pickers are filled after the outputs of the page)
        expect_equal(chosen[c("gene_x", "gene_y")], list(gene_x = "g1", gene_y = "g2"))
        session$setInputs(gene_x = "", gene_y = "", gene_gene = 1)
        expect_equal(opened, "gene_mc")
        expect_null(shown)
        session$setInputs(gene_x = "g3", gene_gene = 2)
        expect_match(told, "two genes")
        expect_null(shown)
        session$setInputs(gene_y = "g4", gene_gene = 3)
        expect_equal(shown, c("gene_mc-x_axis g3", "gene_mc-y_axis g4"))
        expect_equal(tail(opened, 1), "gene_mc")
    })

    html <- as.character(tagList(about_start_ui(NS("a"))))
    expect_match(html, "a-gene_gene.*a-open_markers")
    config$tabs <<- "Markers"
    html <- as.character(tagList(about_start_ui(NS("a"))))
    expect_no_match(html, "a-gene_x")
    expect_match(html, "a-open_markers")
})

test_that("the axes are swapped, also when one shows a gene and the other metadata", {
    app <- local_toy_app()
    updated <- list()
    local_mocked_bindings(
        updateVirtualSelect = function(inputId, selected = NULL, ...) updated[[inputId]] <<- selected,
        updatePrettyRadioButtons = function(session, inputId, selected) updated[[inputId]] <<- selected,
        .package = "shinyWidgets"
    )
    testServer(function(input, output, session) {
        scatter_box_outputs(input, output, session, app$dataset, app$metacell_types, app$cell_type_colors, app$gene_modules, app$globals, session$ns, plotly_source = "x")
    }, {
        session$setInputs(x_axis_type = "Gene", y_axis_type = "Gene", x_axis_var = "g1", y_axis_var = "g2")
        session$setInputs(swap_axes = 1)
        expect_equal(updated[c("x_axis_var", "y_axis_var")], list(x_axis_var = "g2", y_axis_var = "g1"))
        updated <<- list()
        session$setInputs(y_axis_type = "Metadata", y_axis_var = "score")
        session$setInputs(swap_axes = 2)
        expect_equal(updated[c("x_axis_type", "y_axis_type")], list(x_axis_type = "Metadata", y_axis_type = "Gene"))
        # the choices of the axis are those of its new type
        session$setInputs(x_axis_type = "Metadata")
        expect_equal(updated$x_axis_var, "score")
    })
})

test_that("a gene is found in the heatmap, or added to it", {
    withr::local_options(mcview_new_look = TRUE)
    app <- local_toy_app()
    told <- c()
    local_mocked_bindings(showNotification = function(ui, ...) told <<- c(told, ui), removeNotification = function(...) NULL, update_gene_select = function(...) NULL)
    markers <- reactiveVal(c("g1", "g3"))
    highlighted <- reactiveVal()
    testServer(function(input, output, session) find_gene_reactives(input, session, reactive("toy"), markers, highlighted, can_add = TRUE), {
        session$setInputs(find_gene = "")
        session$setInputs(find_gene = "g3")
        expect_equal(highlighted(), "g3")
        session$setInputs(find_gene = "g2")
        expect_null(highlighted())
        expect_match(told, "g2 is not in the heatmap")
        session$setInputs(add_found_gene = 1)
        expect_equal(markers(), c("g1", "g2", "g3"))
        expect_equal(highlighted(), "g2")
        session$setInputs(find_gene = "")
        expect_null(highlighted())
    })
    expect_match(as.character(heatmap_box("h")), "h-find_gene")
    expect_no_match(as.character(heatmap_box("h", find_gene = FALSE)), "h-find_gene")
    withr::local_options(mcview_new_look = FALSE)
    expect_no_match(as.character(heatmap_box("h")), "h-find_gene")
})

test_that("the filter of the cell types says when it is on, and when it is not applied yet", {
    withr::local_options(mcview_new_look = TRUE)
    app <- local_toy_app()
    applied <- reactiveVal(c("B", "NK", "T"))
    testServer(function(input, output, session) shown_cell_types_note(input, output, session, app$metacell_types, app$cell_type_colors, applied), {
        session$setInputs(selected_cell_types = c("B", "NK", "T"))
        expect_error(output$shown_cell_types_note$html)
        session$setInputs(selected_cell_types = "B")
        expect_match(output$shown_cell_types_note$html, "not applied yet")
        applied("B")
        session$flushReact()
        expect_match(output$shown_cell_types_note$html, "Shown: 1 of 3")
        expect_no_match(output$shown_cell_types_note$html, "not applied yet")
        session$setInputs(show_all_cell_types = 1)
        expect_true(all(c("B", "NK", "T") %in% applied()))
    })
})
