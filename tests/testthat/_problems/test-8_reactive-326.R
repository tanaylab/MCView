# Extracted from test-8_reactive.R:326

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "MCView", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
local_toy_app <- function(env = parent.frame()) {
    set.seed(60427)
    mat <- matrix(rpois(60 * 30, 20), 60, 30, dimnames = list(paste0("g", 1:60), paste0("mc", 1:30)))
    toy <- list2env(list(
        mc_mat = mat, mc_sum = colSums(mat),
        metacell_types = tibble(
            metacell = colnames(mat), cell_type = rep(c("B", "NK", "T"), each = 10),
            top1_gene = "g1", top2_gene = "g2", top1_lfp = 1, top2_lfp = 1
        ),
        cell_type_colors = tibble(cell_type = c("T", "NK", "B"), color = c("#FF0000", "#00FF00", "#0000FF"), order = 1:3),
        gene_modules = tibble(gene = paste0("g", 1:4), module = c("m1", "m1", "m2", "m2")),
        gg_mc_top_cor = tibble(gene1 = "g1", gene2 = "g2", cor = 1, type = "pos"),
        metadata = tibble(metacell = colnames(mat), score = unname(mat["g5", ]))
    ))
    new <- list(mc_data = list(toy = toy), egc_epsilon = 1e-5, project = tempdir(), config = list(tabs = c("Genes", "Annotate")), tab_defs = list())
    prev <- mget(names(new), envir = globalenv(), ifnotfound = list(NULL))
    existed <- names(new)[purrr::map_lgl(names(new), exists, envir = globalenv(), inherits = FALSE)]
    withr::defer(
        {
            purrr::iwalk(prev[existed], ~ assign(.y, .x, envir = globalenv()))
            rm(list = setdiff(names(new), existed), envir = globalenv())
        },
        envir = env
    )
    purrr::iwalk(new, ~ assign(.y, .x, envir = globalenv()))
    withr::local_options(list(shiny.testmode = NULL), .local_envir = env)

    list(
        dataset = reactiveVal("toy"),
        metacell_types = reactiveVal(get_metacell_types_data("toy")),
        cell_type_colors = reactiveVal(get_cell_type_data("toy")),
        gene_modules = reactiveVal(toy$gene_modules %>% mutate(module = factor(module))),
        globals = reactiveValues(clipboard = character(0), plotly_scale = 1, plotly_format = "svg")
    )
}
test_annotate <- function(app, expr) {
    expr <- rlang::enquo(expr)
    rlang::inject(testServer(mod_annotate_server, !!expr, args = c(list(id = "annotate"), app)))
}
no_type_without_color <- function(metacell_types, cell_type_colors) {
    expect_length(setdiff(metacell_types$cell_type, c(cell_type_colors$cell_type, "(Missing)")), 0)
    expect_identical(anyDuplicated(cell_type_colors$cell_type), 0L)
    expect_equal(cell_type_colors$order, seq_len(nrow(cell_type_colors)))
}
annotation_edits <- list(
    rename = list(cell_type_table_rows_selected = 3, new_cell_type_name = "B cells", rename_cell_type_colors = 1),
    merge = list(cell_type_table_rows_selected = 2:3, new_merged_cell_type_name = "lymph", new_merged_cell_type_color = "#123456", merge_cell_types = 1),
    delete = list(cell_type_table_rows_selected = 2, delete_cell_type_colors = 1)
)
plotly_click <- function(session, source, id) {
    root <- session$rootScope()
    value <- as.character(jsonlite::toJSON(data.frame(customdata = id)))
    .subset2(root$input, "impl")$set(paste0("plotly_click-", source), value, force = TRUE)
    root$flushReact()
}

# test -------------------------------------------------------------------------
app <- local_toy_app()
mc_data$toy$cell_type_colors <- mc_data$toy$cell_type_colors %>% mutate(order = 3:1)
app$cell_type_colors(get_cell_type_data("toy"))
expect_identical(app$cell_type_colors()$cell_type, c("B", "NK", "T"))
