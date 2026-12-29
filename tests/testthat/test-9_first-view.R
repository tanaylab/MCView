# A dataset of 3 cell types, with genes that are good and bad choices for the first gene plot
local_genes_dataset <- function(env = parent.frame()) {
    types <- rep(c("B", "NK", "T"), c(40, 30, 30))
    set.seed(60427)
    mat <- matrix(rpois(30 * 100, 100), 30, 100, dimnames = list(paste0("g", 1:30), paste0("m", 1:100)))
    mat["g1", ] <- ifelse(types == "B", 3000, 1) # separates B from the others
    mat["g2", ] <- ifelse(types == "B", 2900, 1) # as g1
    mat["g3", ] <- ifelse(types == "NK", 1000, 1) # NK
    mat["g4", ] <- rep(c(5000, 0), 50) # differs inside the cell types
    mat["g5", ] <- c(1e6, rep(0, 99)) # one metacell
    markers <- tibble(metacell = rep(colnames(mat), each = 5), gene = rep(paste0("g", 1:5), 100), rank = rep(1:5, 100), fp = 1)
    data <- list2env(list(
        mc_mat = mat, mc_sum = colSums(mat), marker_genes = markers,
        metacell_types = tibble(metacell = colnames(mat), cell_type = types, top1_gene = rep(c("g1", "g2"), 50), top2_gene = rep(c("g3", "g4"), 50)),
        cell_type_colors = tibble(cell_type = c("B", "NK", "T"), color = c("red", "green", "blue"), order = 1:3)
    ))
    # (the size of the metacell with g5 is as the others')
    data$mc_sum[] <- 1e5
    local_first_view_globals(project = tempdir(), config = list(), mc_data = list(ds = data), env = env)
    data
}

# Set global variables until the end of the test
local_first_view_globals <- function(..., env = parent.frame()) {
    new <- list(...)
    existed <- purrr::keep(names(new), exists, envir = globalenv(), inherits = FALSE)
    prev <- mget(existed, envir = globalenv())
    withr::defer(
        {
            rm(list = names(new), envir = globalenv())
            purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv()))
        },
        envir = env
    )
    purrr::iwalk(new, ~ assign(.y, .x, envir = globalenv()))
}

test_that("the default genes separate the cell types and differ from each other", {
    data <- local_genes_dataset()
    expect_identical(choose_default_genes("ds"), c("g1", "g3"))
    # the same choice when the metacells have another order
    data$mc_mat <- data$mc_mat[, 100:1]
    expect_identical(choose_default_genes("ds"), c("g1", "g3"))
    # not lateral or noisy
    data$lateral_genes <- "g1"
    data$noisy_genes <- "g5"
    expect_identical(choose_default_genes("ds"), c("g2", "g3"))
    # genes of the atlas
    data$atlas <- list2env(list(mc_mat = data$mc_mat[c("g3", "g4", "g6"), ]))
    expect_identical(choose_default_genes("ds"), c("g3", "g4"))
})

test_that("default genes are chosen without marker genes, cell types or metacells with UMIs", {
    data <- local_genes_dataset()
    data$mc_mat[, 100] <- 0
    data$mc_sum[100] <- 0
    rm("marker_genes", envir = data)
    expect_identical(choose_default_genes("ds"), c("g1", "g3"))
    data$metacell_types$cell_type <- "T"
    expect_identical(choose_default_genes("ds")[1], "g4")
    data$metacell_types <- data$metacell_types[, c("metacell", "cell_type")]
    genes <- choose_default_genes("ds")
    expect_length(unique(genes), 2)
    expect_true(all(genes %in% rownames(data$mc_mat)))
})

test_that("a default gene isn't the gene that the config sets for the other one", {
    local_genes_dataset()
    withr::defer(rm(list = c("default_gene1", "default_gene2"), envir = globalenv()))
    local_mocked_bindings(dataset_ls = function(...) "ds", stored_default_genes = function(...) c("g1", "g3"))
    chosen <- function(...) {
        assign("config", list(...), envir = globalenv())
        init_selected_genes(list())
        c(get("default_gene1", envir = globalenv()), get("default_gene2", envir = globalenv()))
    }
    expect_identical(chosen(), c("g1", "g3"))
    expect_identical(chosen(selected_gene1 = "g3"), c("g3", "g1"))
    expect_identical(chosen(selected_gene2 = "g1"), c("g3", "g1"))
    expect_identical(chosen(selected_gene1 = "g9"), c("g9", "g3"))
    expect_identical(chosen(selected_gene2 = "g9"), c("g1", "g9"))
})

test_that("default genes that were stored before the marker genes and the cell types were used are chosen again", {
    project <- withr::local_tempdir()
    dir <- fs::path(project, "cache", "ds")
    fs::dir_create(dir)
    files <- c("mc_mat.qs2", "mc_sum.qs2", "marker_genes.qs2", "metacell_types.tsv")
    fs::file_create(fs::path(dir, files))
    local_first_view_globals(project = project)
    all_files <- default_genes_files("ds")
    expect_setequal(all_files$files, files)
    store <- function(files) write_app_file(list(genes = c("a", "b"), files = files), dir, ".default_genes.qs2")

    store(purrr::map(all_files, ~ .x[all_files$files %in% c("mc_mat.qs2", "mc_sum.qs2")]))
    expect_null(stored_default_genes("ds"))
    store(all_files)
    expect_identical(stored_default_genes("ds"), c("a", "b"))
    writeLines("changed", fs::path(dir, "metacell_types.tsv"))
    expect_null(stored_default_genes("ds"))
})

# The tabs of the menu, with TRUE for the one that is opened
menu_selection <- function(menu) {
    items <- as.character(menu$html)
    items <- regmatches(items, gregexpr("<a[^>]*data-value[^>]*>", items))[[1]]
    rlang::set_names(grepl("data-start-selected", items), sub('.*data-value="([^"]*)".*', "\\1", items))
}

test_that("the app opens on the About tab, and stays in the current tab when the menu changes", {
    local_genes_dataset()
    local_first_view_globals(tab_defs = NULL, config = list(tabs = c("QC", "Genes", "About", "Annotate"), selected_gene1 = "g1", selected_gene2 = "g3"), default_gene1 = "g1", default_gene2 = "g3")
    init_tab_defs()
    local_mocked_bindings(dataset_ls = function(...) "ds")
    testServer(app_server, {
        expect_identical(menu_selection(output$menu), c(qc = FALSE, gene_mc = FALSE, about = TRUE, annotate = FALSE))
        suppressWarnings(session$setInputs(tab_sidebar = "gene_mc")) # (plotly events before the plots)
        session$setInputs(selected_tabs = c("Genes", "About"), update_tabs = 1)
        expect_identical(menu_selection(output$menu), c(gene_mc = TRUE, about = FALSE))
    })
    # without About shinydashboard opens the first tab
    config$tabs <<- c("QC", "Genes")
    testServer(app_server, expect_identical(menu_selection(output$menu), c(qc = FALSE, gene_mc = FALSE)))
    # a session that gets uncompressed plots has its own cache, which doesn't keep a heatmap that waits for its clustering
    testServer(app_server, {
        session$setInputs(no_plot_compression = TRUE)
        cache <- shiny::getShinyOption("cache")
        cache$set("waits", list(value = structure(class = c("clustering_running", "error", "condition"), list(message = ""))))
        cache$set("done", list(value = 1))
        expect_true(cache$exists("done"))
        expect_false(cache$exists("waits"))
    })
    # and also in a project that starts with another tab than the default
    config$tabs <<- c("Genes", "QC", "About")
    testServer(app_server, expect_identical(menu_selection(output$menu), c(gene_mc = FALSE, qc = FALSE, about = FALSE)))
})

test_that("the plot of the genes in About is drawn after the 2D projection", {
    data <- local_genes_dataset()
    data$mc2d <- list(mc_x = rlang::set_names(1:100, colnames(data$mc_mat)), mc_y = rlang::set_names(1:100, colnames(data$mc_mat)))
    withr::local_options(lifecycle_verbosity = "quiet")
    drawn <- character(0)
    local_first_view_globals(default_gene1 = "g1", default_gene2 = "g3")
    local_mocked_bindings(
        mc2d_to_graph_df = function(...) {
            drawn <<- c(drawn, "projection")
            tibble(x_mc1 = 1, y_mc1 = 1, x_mc2 = 2, y_mc2 = 2)
        },
        plot_gg_over_mc = function(...) {
            drawn <<- c(drawn, "genes")
            ggplot2::ggplot()
        }
    )
    types <- get_mc_data("ds", "metacell_types")
    colors <- get_mc_data("ds", "cell_type_colors")
    first <- NULL
    server <- function(input, output, session) {
        session$onFlushed(function() first <<- drawn)
        mod_about_server("about", reactive("ds"), reactive(types), reactive(colors), NULL, NULL)
    }
    testServer(server, {
        session$flushReact()
        expect_identical(first, "projection")
        session$flushReact()
        expect_identical(drawn, c("projection", "genes"))
    })
})

test_that("the legend orientation is automatic by default, and an explicit choice is not changed by the browser", {
    fig <- plotly::plot_ly(x = 1:2, y = 1:2, color = c("a", "b"), type = "scatter", mode = "markers")
    built <- function(orientation) plotly::plotly_build(set_legend_orientation(fig, orientation))$x
    expect_true(built("Automatic")$autoLegend)
    expect_equal(built("Automatic")$layout$legend$orientation, "v")
    for (orientation in c("Vertical", "Horizontal")) {
        expect_null(built(orientation)$autoLegend)
        expect_equal(built(orientation)$layout$legend$orientation, tolower(substr(orientation, 1, 1)))
    }
    for (ui in list(mod_atlas_ui("x"), mod_mc_mc_ui("x"), mod_manifold_ui("x"))) {
        html <- gsub("\\s+", " ", as.character(ui))
        choices <- regmatches(html, gregexpr('<input type="radio" name="x-legend_orientation"[^>]*>', html))[[1]]
        expect_equal(sub('.*value="([^"]*)".*', "\\1", choices), c("Automatic", "Vertical", "Horizontal"))
        expect_equal(grepl("checked", choices), c(TRUE, FALSE, FALSE))
    }
})
