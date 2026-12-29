# A toy dataset, as the app keeps it in memory: 60 genes, 30 metacells of the cell types B, NK and T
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
    new <- list(mc_data = list(toy = toy), egc_epsilon = 1e-5, default_gene1 = "g1", default_gene2 = "g2", project = tempdir(), config = list(tabs = c("Genes", "Annotate")), tab_defs = list())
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
        globals = reactiveValues(clipboard = character(0), plotly_scale = 1, plotly_format = "svg", downloaded = function(parts) NULL)
    )
}

test_annotate <- function(app, expr) {
    expr <- rlang::enquo(expr)
    rlang::inject(testServer(mod_annotate_server, !!expr, args = c(list(id = "annotate"), app)))
}
