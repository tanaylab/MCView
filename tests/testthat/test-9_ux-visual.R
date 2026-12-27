test_that("a horizontal legend has its title above it, and keeps the title's text", {
    fig <- plotly::plot_ly(x = 1:2, y = 1:2, color = c("a", "b"), type = "scatter", mode = "markers") %>%
        plotly::layout(legend = list(title = list(text = "Cell type")))

    h <- plotly::plotly_build(set_legend_orientation(fig, "Horizontal"))$x$layout$legend
    expect_equal(h$orientation, "h")
    expect_equal(h$title$side, "top")
    expect_equal(h$title$text, "Cell type")

    v <- plotly::plotly_build(set_legend_orientation(fig, "Vertical"))$x$layout$legend
    expect_equal(v$orientation, "v")
    expect_null(v$title$side)
})

test_that("the legend orientation can be set in all the tabs with a 2D projection", {
    html <- purrr::map_chr(list(mod_atlas_ui("x"), mod_mc_mc_ui("x"), mod_manifold_ui("x")), as.character)
    expect_true(all(grepl('id="x-legend_orientation"', html, fixed = TRUE)))
})
