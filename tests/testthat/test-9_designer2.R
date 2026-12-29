test_that("the chosen cell types are shown when the menu of the picker is closed", {
    withr::local_options(mcview_new_look = TRUE)
    app <- local_toy_app()
    applied <- reactiveVal(c("B", "NK", "T"))
    testServer(function(input, output, session) shown_cell_types(input, output, session, app$metacell_types, app$cell_type_colors, applied), {
        session$setInputs(selected_cell_types = c("B", "NK", "T"), selected_cell_types_open = FALSE)
        expect_error(output$shown_cell_types_note$html)

        session$setInputs(selected_cell_types_open = TRUE)
        session$setInputs(selected_cell_types = "B")
        expect_setequal(applied(), c("B", "NK", "T"))
        session$setInputs(selected_cell_types_open = FALSE)
        expect_equal(applied(), "B")
        expect_match(output$shown_cell_types_note$html, "Shown: 1 of 3")

        # none: the plots stay as they are
        session$setInputs(selected_cell_types = NULL, selected_cell_types_open = TRUE)
        session$setInputs(selected_cell_types_open = FALSE)
        expect_equal(applied(), "B")

        session$setInputs(show_all_cell_types = 1)
        expect_true(all(c("B", "NK", "T") %in% applied()))
    })
})

test_that("the atlas cell types of the query cell types are the mean fractions of their metacells", {
    fracs <- tidyr::expand_grid(metacell = c("m1", "m2", "m3"), type = c("x", "y", "z")) %>%
        mutate(fraction = c(0.9, 0.1, 0, 0.5, 0.46, 0.04, 0, 0, 1))
    types <- tibble(metacell = c("m1", "m2", "m3"), cell_type = c("A", "A", NA))
    res <- type_projections_summary(fracs, types)
    expect_equal(res$query_type, c("(Missing)", "A"))
    expect_equal(res$n, c(1, 2))
    expect_equal(as.character(res$atlas_types), c("z (100%)", "x (70%), y (28%)"))
    # also when no atlas type reaches the threshold
    expect_equal(as.character(type_projections_summary(fracs, types, min_fraction = 2)$atlas_types), c("z (100%)", "x (70%)"))
})

test_that("genes of other modules are offered to be moved, and genes of the module can be added again", {
    withr::local_options(mcview_new_look = TRUE)
    modules <- reactiveVal(tibble(gene = c("g1", "g2"), module = factor(c("m1", "m2"))))
    genes <- reactiveVal(character(0)) # g1 was removed from the list of m1
    notes <- NULL
    local_mocked_bindings(gene_names = function(...) paste0("g", 1:5), showNotification = function(ui, action = NULL, ...) notes <<- c(notes, as.character(ui), as.character(action)))
    testServer(function(input, output, session) {}, {
        add_genes_to_gene_module(c("g1", "g2", "g3"), modules, genes, "d", session, "m1")
        expect_setequal(genes(), c("g1", "g3"))
        expect_match(notes[1], "g2 (m2)", fixed = TRUE)
        expect_no_match(notes[1], "g1")
        expect_match(notes[2], "Move them to m1")
        expect_equal(session$userData$existing_module_genes, list(module = "m1", genes = "g2"))
    })
})

test_that("the legend of a heatmap is laid out for the size it is drawn in", {
    sizes <- NULL
    local_mocked_bindings(heatmap_legend_grob = function(cell_types, cell_type_colors, gene_colors, width, height) {
        sizes <<- rbind(sizes, c(width, height))
        grid::nullGrob()
    })
    pdf(NULL, width = 3, height = 4)
    withr::defer(dev.off())
    grid::grid.draw(heatmap_legend("B", "red", NULL))
    grid::pushViewport(grid::viewport(width = 0.5, height = 0.5))
    grid::grid.draw(heatmap_legend("B", "red", NULL))
    expect_equal(sizes, rbind(c(3, 4), c(1.5, 2)))
})
