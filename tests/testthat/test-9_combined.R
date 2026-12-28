test_that("the genes of a module that were not saved are reported when the dataset is switched", {
    app <- local_toy_app()
    genes <- reactiveVal()
    gene_modules <- app$gene_modules
    first <- isolate(gene_modules())
    dataset <- reactiveVal("toy")
    msgs <- character(0)
    local_mocked_bindings(showNotification = function(ui, ...) msgs <<- c(msgs, as.character(ui)))
    server <- function(id) {
        moduleServer(id, function(input, output, session) {
            mod_gene_module_controllers(session$ns, dataset, input, output, session, gene_modules, genes, reactiveVal(), reactiveVal(), app$globals)
        })
    }
    testServer(server, {
        session$setInputs(selected_gene_module = "m1")
        # nothing to report without changes
        dataset("other")
        gene_modules(tibble(gene = "g7", module = factor("z")))
        session$setInputs(selected_gene_module = "z")
        dataset("toy")
        gene_modules(first)
        session$setInputs(selected_gene_module = "m1")
        expect_length(msgs, 0)

        genes(c("g1", "g2", "g5"))
        dataset("other")
        gene_modules(tibble(gene = "g7", module = factor("z")))
        session$setInputs(selected_gene_module = "z")
        expect_length(msgs, 1)
        expect_match(msgs, "m1 in toy were not saved")
        # not in the other dataset
        session$setInputs(save_unsaved_module = 1)
        expect_equal(gene_modules()$gene, "g7")

        dataset("toy")
        gene_modules(first)
        session$setInputs(selected_gene_module = "m1")
        session$setInputs(save_unsaved_module = 2)
        expect_setequal(gene_modules()$gene[gene_modules()$module == "m1"], c("g1", "g2", "g5"))
    })
})

test_that("Cell types: changing the order of the cell types keeps the chosen ones", {
    app <- local_toy_app()
    testServer(mod_cell_type_server, args = c(list(id = "cell_type"), app), {
        checked <- function() stringr::str_match_all(as.character(output$cell_type_selector_ui$html), 'value="([^"]+)"[^>]* selected=')[[1]][, 2]
        types <- unique(as.character(app$metacell_types()$cell_type))
        session$setInputs(x_axis_type = "cell_types", boxplot_cell_types = NULL)
        expect_setequal(checked(), types)
        session$setInputs(boxplot_cell_types = types)
        session$setInputs(boxplot_cell_types = "B")
        colors <- app$cell_type_colors()
        app$cell_type_colors(colors[rev(seq_len(nrow(colors))), ] %>% mutate(order = seq_len(n())))
        session$flushReact()
        expect_equal(checked(), "B")
        expect_equal(chosen_cell_types(), "B")
    })
})
