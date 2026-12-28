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
