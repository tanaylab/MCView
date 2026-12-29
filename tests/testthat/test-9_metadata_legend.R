test_that("the colors of the metadata bars are of all the metacells, and the legend has them in the order of the categories", {
    metadata <- tibble::tibble(metacell = c("a", "b", "c", "d"), day = c("10", "2", NA, "1"), age = 1:4)
    metadata$day <- paste0("d", metadata$day)
    metadata$day[3] <- NA
    prev <- mget("mc_data", envir = globalenv(), ifnotfound = list(NULL))
    withr::defer(assign("mc_data", prev$mc_data, envir = globalenv()))
    assign("mc_data", list(toy = list2env(list(metadata = metadata))), envir = globalenv())

    legend <- metadata_legend_colors("toy", c("day", "age"))
    expect_named(legend, "day")
    expect_named(legend$day, c("d1", "d2", "d10", "no value"))

    bars <- list()
    local_mocked_bindings(add_axis_annotation_bar = function(heatmap, colors, ..., label) {
        bars[[label]] <<- unname(colors)
        heatmap
    })
    add_markers_colorbars(NULL, tibble::tibble(metacell = c("d", "b"), color = "red"), "toy", FALSE, metadata[c("metacell", "day")])
    expect_equal(bars$day, unname(legend$day[c("d1", "d2")]))

    # fields that don't fit are left out
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    expect_length(metadata_legend_layout(c(legend, list(other = legend$day)), 1.5, 5)$fields, 2)
    expect_length(metadata_legend_layout(legend, 1.5, 0.2)$fields, 0)
    expect_equal(metadata_legend_layout(NULL, 1.5, 2)$height, 0)
})
