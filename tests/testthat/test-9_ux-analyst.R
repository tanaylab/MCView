# the notifications are sent to the session, which these functions don't have here
without_notifications <- function(expr) {
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL))
    force(expr)
}

test_that("the choices of a heatmap that were not applied are found", {
    types <- c("B", "NK", "T")
    params <- list(selected_cell_types = types, selected_md = NULL, force_cell_type = TRUE, metadata_order_cell_type_var = "Hierarchical-Clustering", metadata_order_var = "Hierarchical-Clustering", enable_categorical_filter = FALSE)
    pending <- function(...) heatmap_changes_pending(utils::modifyList(params, list(...)), params, types)

    expect_false(pending())
    expect_false(pending(selected_cell_types = rev(types)))
    expect_false(pending(selected_cell_types = c(types, "a type without metacells")))
    expect_true(pending(selected_cell_types = "B"))
    expect_true(pending(selected_cell_types = character(0)))
    expect_true(pending(selected_md = "score"))
    expect_true(pending(force_cell_type = FALSE))
    expect_true(pending(metadata_order_cell_type_var = "score"))
    expect_true(pending(metadata_order_var = "score"))
    # the field and values of the filter matter only when it is on
    expect_false(pending(categorical_filter_field = "batch"))
    expect_true(pending(enable_categorical_filter = TRUE))
    # a selector that is not shown (yet)
    expect_false(heatmap_changes_pending(list(), params, types))
})

test_that("typed gene names are matched in any case", {
    available <- c("CD8A", "Il7r", "abc", "ABC")
    expect_equal(match_gene_names(c("cd8a", "IL7R", "ABC", "Abc", "foo"), available), c("CD8A", "Il7r", "ABC", NA, NA))
    expect_equal(match_gene_names(character(0), available), character(0))
})

test_that("a cell type needs a new name", {
    without_notifications({
        expect_true(new_cell_type_name_ok("T", c("B", "NK")))
        expect_false(new_cell_type_name_ok("B", c("B", "NK")))
        expect_false(new_cell_type_name_ok(" ", c("B", "NK")))
        expect_false(new_cell_type_name_ok(NULL, "B"))
        expect_false(new_cell_type_name_ok("(Missing)", "B"))
    })
})

test_that("the key that keeps the zoom depends on what the axes show", {
    fig <- plotly::plot_ly(x = 1, y = 1, type = "scatter", mode = "markers")
    key <- function(...) keep_zoom(fig, ...)$x$zoomKey
    expect_identical(key("d1", "g1"), key("d1", "g1"))
    expect_false(identical(key("d1", "g1"), key("d1", "g2")))
})

test_that("the table of a comparison leaves out the hidden genes and says what is compared", {
    withr::local_options(list(shiny.testmode = NULL))
    df <- tibble(gene = c("g1", "g2", "g3"), diff = c(2, -3, 0), col = c("darkred", "darkblue", "gray"))
    dataset <- function() "toy"
    testthat::local_mocked_bindings(get_mc_data = function(dataset, var, ...) if (var == "noisy_genes") "g1")
    expect_equal(diff_expr_table_df(df, list(), dataset)$gene, c("g2", "g1"))
    expect_equal(diff_expr_table_df(df, list(hide_noisy = TRUE), dataset)$gene, "g2")

    expect_equal(diff_expr_compared(list(mode = "Types", metacell1 = "B", metacell2 = "T")), c("B", "T"))
    expect_equal(diff_expr_compared(list(samp1 = "s1", samp2 = "s2")), c("s1", "s2"))
    expect_equal(diff_expr_compared(list(mode = "MC", metacell1 = "mc1")), c("Observed", "Projected"))
})

# an app with a single dataset, in which g1 and g2 are in the module m1
ux_toy_app <- function() {
    list(
        metacell_types = reactiveVal(tibble(metacell = c("mc1", "mc2"), cell_type = c("B", "T"))),
        cell_type_colors = reactiveVal(tibble(cell_type = c("B", "T"), color = c("red", "blue"))),
        gene_modules = reactiveVal(tibble(gene = c("g1", "g2"), module = factor("m1"))),
        dataset = reactiveVal("d1"),
        globals = reactiveValues()
    )
}

test_that("the browser is told about changes that were not downloaded", {
    app <- ux_toy_app()
    messages <- list()
    session <- list(sendCustomMessage = function(type, message) messages[[length(messages) + 1]] <<- message)
    unsaved <- function() messages[[length(messages)]]
    withReactiveDomain(MockShinySession$new(), {
        unsaved_changes_reactives(app$dataset, session, app$metacell_types, app$cell_type_colors, app$gene_modules, app$globals)
        shiny:::flushReact()
        expect_false(unsaved())
        app$metacell_types(tibble(metacell = c("mc1", "mc2"), cell_type = c("B", "B")))
        shiny:::flushReact()
        expect_true(unsaved())
        # the download of another part doesn't count
        isolate(app$globals$downloaded)("gene_modules")
        expect_true(unsaved())
        isolate(app$globals$downloaded)("annotation")
        expect_false(unsaved())
        # back to the same genes in another order
        app$gene_modules(tibble(gene = c("g2", "g1"), module = factor("m1")))
        shiny:::flushReact()
        expect_false(unsaved())
    })
})

test_that("Undo of Annotate goes back one change at a time", {
    app <- local_toy_app()
    test_annotate(app, {
        session$flushReact()
        types <- list(as.character(metacell_types()$cell_type))
        colors <- list(cell_type_colors())

        # merge NK and B (the rows of the table are T, NK, B), and then delete T
        session$setInputs(cell_type_table_rows_selected = 2:3, new_merged_cell_type_name = "lymph", new_merged_cell_type_color = "#123456", merge_cell_types = 1)
        types[[2]] <- as.character(metacell_types()$cell_type)
        colors[[2]] <- cell_type_colors()
        expect_setequal(types[[2]], c("T", "lymph"))
        session$setInputs(cell_type_table_rows_selected = which(cell_type_colors()$cell_type == "T"), delete_cell_type_colors = 1)
        expect_false("T" %in% metacell_types()$cell_type)

        for (i in 2:1) {
            session$setInputs(undo_annotation = 3 - i)
            expect_equal(as.character(metacell_types()$cell_type), types[[i]])
            expect_equal(cell_type_colors(), colors[[i]])
        }
        # nothing is left to undo
        session$setInputs(undo_annotation = 3)
        expect_equal(as.character(metacell_types()$cell_type), types[[1]])
    })
})

test_that("the genes of a module that were not saved can be saved after choosing another module", {
    app <- local_toy_app()
    genes <- reactiveVal()
    gene_modules <- app$gene_modules
    server <- function(id) {
        moduleServer(id, function(input, output, session) {
            mod_gene_module_controllers(session$ns, app$dataset, input, output, session, gene_modules, genes, reactiveVal(), reactiveVal(), app$globals)
        })
    }
    testServer(server, {
        session$setInputs(selected_gene_module = "m1")
        genes(c("g1", "g2", "g5"))
        session$setInputs(selected_gene_module = "m2")
        expect_setequal(genes(), c("g3", "g4"))
        session$setInputs(save_unsaved_module = 1)
        expect_setequal(gene_modules()$gene[gene_modules()$module == "m1"], c("g1", "g2", "g5"))
        expect_setequal(gene_modules()$gene[gene_modules()$module == "m2"], c("g3", "g4"))
        expect_equal(levels(gene_modules()$module), c("m1", "m2"))
    })
})
