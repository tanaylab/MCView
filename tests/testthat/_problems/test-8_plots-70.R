# Extracted from test-8_plots.R:70

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "MCView", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
local_toy_dataset <- function(..., env = parent.frame()) {
    set.seed(60427)
    mcs <- paste0("m", 1:12)
    genes <- paste0("g", 1:30)
    mat <- matrix(rpois(30 * 12, 40), 30, 12, dimnames = list(genes, mcs))
    mat["g1", ] <- seq(1, 400, length.out = 12)
    coords <- setNames(as.numeric(1:12), mcs)
    data <- list(
        mc_mat = mat,
        mc_sum = colSums(mat),
        metacell_types = tibble(
            metacell = mcs, cell_type = rep(c("B", "NK", "T"), each = 4),
            top1_gene = "g1", top2_gene = "g2", top1_lfp = 1, top2_lfp = 0.5
        ),
        cell_type_colors = tibble(cell_type = c("B", "NK", "T"), color = c("red", "green", "blue"), order = 1:3),
        mc2d = list(mc_x = coords, mc_y = rev(coords) %>% setNames(mcs), graph = tibble(mc1 = "m1", mc2 = "m12"))
    )
    data <- utils::modifyList(data, list(...))
    vals <- list(
        mc_data = list(toy = list2env(data)), config = list(), egc_epsilon = 1e-5,
        expr_breaks = c(1e-5, 2e-5, 4e-5, 1e-4, 2e-4, 4e-4, 1e-3, 2e-3, 4e-3, 1e-2, 2e-2, 4e-2, 1e-1, 2e-1, 4e-1, 1)
    )
    existing <- names(vals)[purrr::map_lgl(names(vals), exists, envir = globalenv(), inherits = FALSE)]
    prev <- mget(existing, envir = globalenv())
    withr::defer(
        {
            rm(list = setdiff(names(vals), existing), envir = globalenv())
            purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv()))
        },
        envir = env
    )
    purrr::iwalk(vals, ~ assign(.y, .x, envir = globalenv()))
}
toy_types <- function() get_mc_data("toy", "metacell_types")
marker_traces <- function(fig, min_points = 2) {
    purrr::keep(plotly::plotly_build(fig)$x$data, ~ identical(.x$mode, "markers") && length(.x$x) >= min_points)
}
metacell_colors_shown <- function(trace) {
    setNames(unlist(trace$marker$color), unlist(trace$customdata[, 1]))
}

# test -------------------------------------------------------------------------
md <- tibble(metacell = paste0("m", 1:12), score = 1)
local_toy_dataset(metadata = md, metadata_colors = list(score = list(colors = c("blue", "white", "red"), breaks = c(0, 0.5, 1))))
n_colors <- function(fig) length(unique(marker_traces(fig)[[1]]$marker$colorscale[, 2]))
expect_gt(n_colors(mc2d_plot_metadata_ggp("toy", "score")), 10)
expect_gt(n_colors(mc2d_plot_gene_ggp("toy", "g1", stat = "enrichment", min_lfp = -9, max_lfp = -8)), 10)
tr <- marker_traces(mc2d_plot_metadata_ggp("toy", "score"))[[1]]
expect_match(tail(tr$marker$colorscale[, 2], 1), "FF0000|255,0,0", ignore.case = TRUE)
