test_that("every user is told that the metacell or cell type of a link is not in the Query tab", {
    local_toy_app()
    withr::local_options(lifecycle_verbosity = "quiet")
    mc_data$toy$metadata$similar <- "similar"
    cache <- cachem::cache_mem()
    told <- c()
    local_mocked_bindings(
        showNotification = function(ui, ...) told <<- c(told, as.character(ui)),
        select_metacell_plotly_event_projection = function(...) NULL,
        link_param = function(...) "gone"
    )
    types <- reactiveVal(get_metacell_types_data("toy"))
    colors <- reactiveVal(get_cell_type_data("toy"))
    server <- function(input, output, session) {
        metacell_selectors_mod_query(input, output, session, reactive("toy"), session$ns, reactive(types()$metacell), reactive(rep("red", nrow(types()))), types, colors, reactiveVal())
    }
    for (user in 1:2) {
        told <- c()
        testServer(server, {
            shinyOptions(cache = cache) # shared by the users
            session$setInputs(mode = "Type")
            expect_match(output$diff_select$html, "Cell type")
            types(types() %>% mutate(cell_type = ifelse(metacell == "mc1", "new", cell_type)))
            session$setInputs(mode = "MC")
            expect_match(output$diff_select$html, "mc1")
            expect_equal(told, "\"gone\", which is in the link, is not in this app")
        })
        types(get_metacell_types_data("toy"))
    }
    expect_length(cache$keys(), 2)
})

test_that("a gene is shown in another tab, before and after the tab was started", {
    local_toy_app()
    config$tabs <<- c("Genes", "Cell types", "Diff. Expression")
    tab_defs <<- list("Genes" = list(module_name = "gene_mc"), "Cell types" = list(module_name = "cell_type"), "Diff. Expression" = list(module_name = "mc_mc"))
    shown <- c()
    opened <- c()
    started <- c()
    local_mocked_bindings(select_axis_gene = function(session, input, axis, gene) shown <<- c(shown, paste(axis, gene)))
    local_mocked_bindings(updateTabItems = function(session, id, selected) opened <<- c(opened, selected), .package = "shinydashboard")
    local_mocked_bindings(runjs = function(...) NULL, .package = "shinyjs")
    testServer(function(input, output, session) {
        globals <- reactiveValues(active_tabs = config$tabs)
        tab_links_reactives(input, session, reactive("toy"), globals, function() started)
    }, {
        session$setInputs(tab_link = list(tab = "Cell types", gene = "g3"))
        expect_equal(session$userData$axis_genes[["cell_type-boxplot_axis"]], "g3")
        expect_null(shown)
        started <<- "gene_mc"
        session$setInputs(tab_link = list(tab = "Genes", gene = "g4"))
        expect_equal(shown, "gene_mc-x_axis g4")
        # not a gene of the dataset
        session$setInputs(tab_link = list(tab = "Genes", gene = "no_such_gene"))
        expect_equal(opened, c("cell_type", "gene_mc"))
        session$setInputs(tab_link = list(tab = "Diff. Expression", type = "NK"))
        expect_equal(globals$comparison, list(type = "NK", other = NULL))
        expect_equal(tail(opened, 1), "mc_mc")
    })
    # the gene is data, also when its name has quotes
    html <- as.character(tab_link("Genes", "Genes", gene = "a\"b'c"))
    expect_match(html, "data-link=\"{&quot;tab&quot;:&quot;Genes&quot;,&quot;gene&quot;:&quot;a\\&quot;b&#39;c&quot;}\"", fixed = TRUE)
    expect_null(tab_link("Markers", "Markers", gene = "g1"))
})

test_that("Diff. Expression shows the comparison that was chosen in another tab", {
    app <- local_toy_app()
    updated <- list()
    local_mocked_bindings(
        updateRadioGroupButtons = function(session, id, selected) updated[[id]] <<- selected,
        updatePrettySwitch = function(session, id, value) updated[[id]] <<- value,
        .package = "shinyWidgets"
    )
    local_mocked_bindings(updateSelectInput = function(session, id, selected) updated[[id]] <<- selected)
    groupA <- reactiveVal()
    groupB <- reactiveVal()
    testServer(function(input, output, session) comparison_observer(input, output, session, app$metacell_types, app$globals, groupA, groupB), {
        # a cell type and all the others, also those without a cell type
        app$metacell_types(app$metacell_types() %>% mutate(cell_type = ifelse(metacell == "mc1", NA, cell_type)))
        app$globals$comparison <- list(type = "NK", other = NULL)
        session$setInputs(mode = "Types")
        expect_equal(groupA(), paste0("mc", 11:20))
        expect_equal(groupB(), paste0("mc", c(1:10, 21:30)))
        expect_equal(updated, list(mode = "Groups", show_diff_expr_table = TRUE))
        session$setInputs(mode = "Groups")
        expect_match(as.character(output$groups_note$html), "NK (10 metacells)", fixed = TRUE)
        groupB("mc1")
        session$flushReact()
        expect_error(output$groups_note$html)

        # two cell types: the pickers are not shown yet, and then they are
        app$globals$comparison <- list(type = "NK", other = "T")
        session$flushReact()
        expect_equal(updated$mode, "Types")
        expect_equal(chosen_type(session, "metacell1"), "NK")
        expect_null(chosen_type(session, "metacell1"))
        expect_equal(chosen_type(session, "metacell2"), "T")
        session$setInputs(mode = "Types", metacell1 = "NK", metacell2 = "T")
        app$globals$comparison <- list(type = "B", other = "NK")
        session$flushReact()
        expect_equal(updated[c("metacell1", "metacell2")], list(metacell1 = "B", metacell2 = "NK"))
        expect_null(chosen_type(session, "metacell1"))
    })
})
