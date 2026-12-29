test_that("the spatial tabs are only for datasets with spatial data", {
    local_toy_app()
    init_tab_defs()
    expect_false(any(spatial_tabs %in% available_tabs("toy")))
    mc_data[["toy"]]$spatial_flow_data <<- list(ed = data.frame())
    expect_true(all(spatial_tabs %in% available_tabs("toy")))
})

test_that("points are inside a polygon or not", {
    # a concave polygon: a square without its upper right quarter
    poly <- data.frame(x = c(0, 2, 2, 1, 1, 0), y = c(0, 0, 1, 1, 2, 2))
    points <- data.frame(x = c(0.5, 1.5, 0.5, 1.5, 3, -1), y = c(0.5, 0.5, 1.5, 1.5, 0.5, 0.5))
    expect_equal(in_polygon(points, poly), c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
    pts <- runif_polygon(100, poly)
    expect_equal(nrow(pts), 100)
    expect_true(all(in_polygon(pts, poly)))
    expect_equal(nrow(runif_polygon(0, poly)), 0)
})

test_that("there are spatial bins for each age", {
    for (age in seq(6.6, 8.1, by = 0.1)) {
        expect_setequal(names(get_spat_dict()), unique(get_sbins(age)$sbin))
    }
    expect_error(get_sbins(9), "no model")
})

test_that("the flow summaries are fractions of the flow to and from each metacell", {
    ed <- data.frame(
        time_bin = "7", smc1 = c("a", "a", "b", "b"), smc2 = c("a", "b", "b", "b"),
        sbin1 = c("M1", "M5", "M1", "X1_1"), sbin2 = c("M1", "M1", "L1", "L1"), flow = c(1, 2, 3, 4)
    )
    to <- summarise_flow_to(ed)
    expect_equal(to$f_norm[to$smc1 == "a" & to$smc2 == "b"], 2 / 9)
    from <- summarise_flow_from(ed)
    expect_equal(from$f_norm[from$smc1 == "a" & from$smc2 == "b"], 2 / 3)
    # without the flow from the extraembryonic bins
    to_spat <- summarise_flow_to_spatial(ed)
    expect_false("X" %in% to_spat$spat1)
    expect_equal(to_spat$f_norm[to_spat$smc1 == "a" & to_spat$smc2 == "b"], 2 / 5)
})
