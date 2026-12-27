test_that("points_to_WebGL() converts only the points, and only when there are many", {
    fig <- list(x = list(data = list(
        list(type = "box", x = 1:3, y = 1:3),
        list(type = "scatter", mode = "lines", x = 1:6000, y = 1:6000),
        list(type = "scatter", mode = "markers", x = 1:2000, y = 1:2000, hoveron = "points"),
        list(type = "scatter", mode = "markers", x = 1:3000, y = 1:3000, hoveron = "points")
    )))
    types <- function(fig) purrr::map_chr(fig$x$data, "type")

    res <- points_to_WebGL(fig)
    expect_equal(types(res), c("box", "scatter", "scattergl", "scattergl"))
    expect_null(res$x$data[[3]]$hoveron)
    expect_equal(res$x$data[[3]]$x, fig$x$data[[3]]$x)

    expect_identical(points_to_WebGL(fig, min_points = 5001), fig)
    expect_identical(points_to_WebGL(list(x = list(data = list()))), list(x = list(data = list())))
})

test_that("large plots are sent compressed, without a loss", {
    x <- list(x = list(data = list(list(x = seq(0, 1, length.out = 20000), name = "\u03b2 \"cells\""))), evals = character(0))
    plain <- plotly_to_json(x) # not in a shiny session
    expect_gt(nchar(plain), 100000)
    expect_null(jsonlite::fromJSON(plain)$gzip)

    session <- shiny::MockShinySession$new()
    shiny::withReactiveDomain(session, {
        compressed <- plotly_to_json(x)
        gzip <- jsonlite::fromJSON(compressed)$gzip
        json <- rawToChar(memDecompress(jsonlite::base64_dec(gzip), "gzip"))
        Encoding(json) <- "UTF-8"
        expect_equal(json, as.character(plain))
        expect_lt(nchar(compressed), nchar(plain) / 2)
        expect_false(grepl("\n", gzip, fixed = TRUE))

        # small plots
        small <- list(x = list(data = 1:3))
        expect_equal(jsonlite::fromJSON(plotly_to_json(small)), small)

        # a browser that can't decompress
        shiny::shinyOptions(mcview_compress_plots = FALSE)
        expect_equal(plotly_to_json(x), plain)
    })
})

test_that("the ids of a selection are read from the format that plot_data.js sends", {
    read <- function(json) plotly_event_ids(jsonlite::parse_json(json, simplifyVector = TRUE))
    expect_equal(read('{"customdata":["M1","M2"]}'), c("M1", "M2"))
    expect_equal(read('{"customdata":["M1"]}'), "M1")
    expect_length(read("[]"), 0)
})

test_that("tables of many metacells are paged", {
    expect_false(metacell_table_options(500, "none")$paging)
    expect_false(metacell_table_options(NROW(NULL), "none")$paging)
    many <- metacell_table_options(501, "none", columnDefs = list(1))
    expect_true(many$paging)
    expect_match(many$dom, "p")
    expect_equal(many$columnDefs, list(1))
})
