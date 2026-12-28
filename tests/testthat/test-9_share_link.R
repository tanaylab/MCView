test_that("a link opens a tab that the dataset has data for", {
    local_toy_app()
    tab_defs <<- list("Genes" = list(module_name = "gene_mc"), "Annotate" = list(module_name = "annotate"), "Atlas" = list(module_name = "atlas"))
    expect_equal(link_tab("?tab=gene_mc&x_axis_var=g1", "toy"), "Genes")
    expect_equal(link_tab("?dataset=toy&tab=annotate", "toy"), "Annotate")
    # no atlas in this dataset
    expect_null(link_tab("?tab=atlas", "toy"))
    expect_null(link_tab("?tab=no_such_tab", "toy"))
    expect_null(link_tab("", "toy"))
    expect_null(link_tab(NULL, "toy"))
})

test_that("inputs that the server renders have the values of the link", {
    testthat::local_mocked_bindings(showNotification = function(ui, ...) shown <<- c(shown, as.character(ui)))
    shown <- c()
    session <- list(clientData = list(url_search = "?tab=mc_mc&metacell1=NK%20%26%20T&metacell2=gone"), ns = NS("mc_mc"), userData = new.env())
    choices <- c("B", "NK & T")
    expect_equal(link_value(session, "metacell1", choices, "B"), "NK & T")
    expect_equal(link_value(session, "metacell2", choices, "B"), "B")
    expect_equal(link_value(session, "metacell2", choices, "B"), "B")
    expect_equal(shown, "\"gone\", which is in the link, is not in this app")
    expect_equal(link_param(session, "metacell2"), "gone")
    # an input of another tab
    session$ns <- NS("annotate")
    expect_null(link_param(session, "metacell1"))
    expect_equal(link_value(session, "metacell1", choices, "B"), "B")
})
