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
