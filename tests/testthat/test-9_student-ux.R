test_that("metacells without a value of a metadata field are gray, not colored as the highest or the lowest values", {
    withr::local_options(mcview_new_look = TRUE)
    local_toy_app()
    assign("expr_breaks", 10^(-5:0), envir = globalenv())
    withr::defer(rm("expr_breaks", envir = globalenv()))
    score <- mc_data$toy$metadata$score
    score[1:5] <- NA
    mc_data$toy$metadata$score <- score
    types <- get_metacell_types_data("toy")
    fig <- plot_mc_scatter("toy", "g1", "g2", "score",
        x_type = "Gene", y_type = "Gene", color_type = "Metadata",
        metacell_types = types, cell_type_colors = get_cell_type_data("toy"), gene_modules = mc_data$toy$gene_modules, plot_text = FALSE
    )
    # (one color for each point, or one for all the points of a trace. The color bar is a trace of one point)
    fills <- unlist(purrr::map(plotly::plotly_build(fig)$x$data, ~ if (length(.x$x) > 1 && !is.null(.x$marker)) rep_len(.x$marker$color, length(.x$x))))
    expect_length(fills, 30)
    expect_equal(sum(fills == plotly::toRGB(no_value_color)), 5)
    expect_false(anyNA(fills))
})

test_that("the picker of cell types tells how many are chosen and when the choice is applied, in the new look", {
    picker <- function(new_look) {
        withr::local_options(mcview_new_look = new_look)
        as.character(cell_type_picker("p", "Cell types", c("B", "T"), c("red", "blue"), header = "Close this menu to apply"))
    }
    expect_match(picker(TRUE), "of {1} chosen", fixed = TRUE)
    expect_match(picker(TRUE), "Close this menu to apply", fixed = TRUE)
    expect_no_match(picker(FALSE), "chosen|Close this menu")
})

test_that("a metacell that is chosen in the Manifold tab becomes metacell A of the comparison", {
    withr::local_options(mcview_new_look = TRUE)
    app <- local_toy_app()
    updated <- list()
    local_mocked_bindings(
        updateRadioGroupButtons = function(session, id, selected) updated[[id]] <<- selected,
        updatePrettySwitch = function(session, id, value) updated[[id]] <<- value,
        updatePrettyRadioButtons = function(session, id, selected) updated[[id]] <<- selected,
        .package = "shinyWidgets"
    )
    local_mocked_bindings(updateSelectInput = function(session, id, selected) updated[[id]] <<- selected, showNotification = function(...) NULL)
    testServer(function(input, output, session) comparison_observer(input, output, session, app$metacell_types, app$globals, reactiveVal(), reactiveVal()), {
        # the picker of metacells is not shown yet, and then it is
        session$setInputs(mode = "Types")
        app$globals$comparison <- list(metacell = "mc12")
        session$flushReact()
        expect_equal(updated$mode, "MCs")
        expect_equal(chosen_type(session, "metacell1"), "mc12")
        expect_true(session$userData$select_metacell_b)

        updated <<- list()
        session$setInputs(mode = "MCs")
        app$globals$comparison <- list(metacell = "mc13")
        session$flushReact()
        expect_equal(updated[c("metacell1", "proj_select_main")], list(metacell1 = "mc13", proj_select_main = "Metacell B"))
    })
})

test_that("the compared metacells are marked at their places in the 2D projection", {
    mc2d <- list(mc_id = c("mc1", "mc2", "mc3"), mc_x = c(mc1 = 1, mc2 = 2, mc3 = 3), mc_y = c(mc1 = 4, mc2 = 5, mc3 = 6))
    marks <- compared_metacell_marks(mc2d, "mc3", "mc1")
    expect_equal(purrr::map(marks, ~ .x[c("x", "y", "text")]), list(list(x = 3, y = 6, text = "<b>A</b>"), list(x = 1, y = 4, text = "<b>B</b>")))
    expect_length(compared_metacell_marks(mc2d, "gone", "mc1"), 1)
    expect_length(compared_metacell_marks(mc2d, NULL, NULL), 0)
})

test_that("a click on a metacell doesn't clear the cell types that are compared in the Annotate tab", {
    app <- local_toy_app()
    updated <- c()
    clicked <- reactiveVal()
    local_mocked_bindings(event_data = function(...) clicked(), .package = "plotly")
    local_mocked_bindings(updatePickerInput = function(session, id, selected, ...) updated <<- c(updated, selected), .package = "shinyWidgets")
    local_mocked_bindings(showNotification = function(...) NULL)
    testServer(function(input, output, session) {
        observe_mc_click_event("plot", input, session, reactiveVal(get_cell_type_data("toy")), app$metacell_types, reactiveVal(tibble(metacell = character(0), cell_type = character(0))))
    }, {
        session$setInputs(mode = "Types")
        clicked(list(customdata = list(list("mc12", "x"))))
        session$flushReact()
        expect_null(updated)
        session$setInputs(mode = "MCs")
        clicked(list(customdata = list(list("mc13", "x"))))
        session$flushReact()
        expect_equal(updated, "mc13")
    })
})
