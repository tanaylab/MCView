# set variables of the global environment until the calling test ends
local_globals <- function(..., env = parent.frame()) {
    vals <- list(...)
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

# a dataset of 12 metacells of 3 cell types, whose x coordinates are 1:12
local_small_dataset <- function(..., env = parent.frame()) {
    set.seed(60427)
    mcs <- paste0("m", 1:12)
    mat <- matrix(rpois(30 * 12, 40), 30, 12, dimnames = list(paste0("g", 1:30), mcs))
    data <- list(
        mc_mat = mat, mc_sum = colSums(mat),
        metacell_types = tibble(metacell = mcs, cell_type = rep(c("B", "NK", "T"), each = 4), top1_gene = "g1", top2_gene = "g2", top1_lfp = 1, top2_lfp = 0.5),
        cell_type_colors = tibble(cell_type = c("B", "NK", "T"), color = c("red", "green", "blue"), order = 1:3),
        mc2d = list(mc_x = setNames(as.numeric(1:12), mcs), mc_y = setNames(as.numeric(12:1), mcs), graph = tibble(mc1 = "m1", mc2 = "m12"))
    )
    local_globals(mc_data = list(toy = list2env(utils::modifyList(data, list(...)))), config = list(), egc_epsilon = 1e-5, env = env)
}

test_that("every metacell is drawn once, with its value, in a projection colored by category", {
    values <- list(
        chr = rep(c("a", "b", "c"), 4), with_na = c(NA, "a", "b", NA, rep("a", 8)), one = rep("a", 12),
        lgl = rep(c(TRUE, FALSE), 6), fct = factor(rep(c("b", "a"), 6), levels = c("b", "a", "unused"))
    )
    local_small_dataset(metadata = tibble(metacell = paste0("m", 1:12), !!!values))
    for (field in names(values)) {
        fig <- mc2d_plot_metadata_ggp("toy", field)
        traces <- purrr::keep(fig$x$data, ~ isTRUE(.x$showlegend))
        shown <- purrr::map_dfr(traces, ~ tibble(metacell = unlist(.x$customdata[, 1]), name = as.character(.x$name), x = as.numeric(.x$x), y = as.numeric(.x$y)))
        expect_setequal(shown$metacell, paste0("m", 1:12))
        expect_equal(nrow(shown), 12)
        i <- as.numeric(sub("m", "", shown$metacell))
        expect_equal(shown$x, i)
        expect_equal(shown$y, 13 - i)
        known <- !is.na(values[[field]][i])
        expect_equal(shown$name[known], as.character(values[[field]][i][known]))
    }
})

test_that("a projection without metacells is drawn without points", {
    local_small_dataset(metadata = tibble(metacell = paste0("m", 1:12), chr = "a"))
    fig <- mc2d_plot_metadata_ggp("toy", "chr", selected_cell_types = function() "none of them")
    points <- purrr::keep(fig$x$data, ~ identical(.x$mode, "markers"))
    expect_equal(sum(!is.na(unlist(purrr::map(points, "x")))), 0)
})

test_that("the plots aren't built again by their widget", {
    fig <- sanitize_plotly_download(plotly::plot_ly(x = 1:3, y = 1:3, type = "scatter", mode = "markers"), list())
    expect_null(fig$preRenderHook)
})

test_that("the sums over a few metacells are those over the whole matrix", {
    set.seed(60427)
    mat <- matrix(rpois(50 * 40, 5), 50, 40, dimnames = list(paste0("g", 1:50), paste0("m", 1:40)))
    local_small_dataset(mc_mat = mat, mc_sum = colSums(mat))
    weights <- matrix(0, 40, 2, dimnames = list(colnames(mat), c("S1", "S2")))
    expect_equal(weighted_sums_of_metacells("toy", weights), mat %*% weights) # no metacells
    weights[7, 1] <- 1
    weights[c(7, 9, 30), 2] <- c(0.2, 0.3, 0.5)
    expect_equal(weighted_sums_of_metacells("toy", weights), mat %*% weights)
    weights[] <- 1 / 40
    expect_equal(weighted_sums_of_metacells("toy", weights), mat %*% weights)
})

test_that("the cell metadata is read without the names of the cells, with ids as characters", {
    cache_dir <- withr::local_tempdir()
    fs::dir_create(fs::path(cache_dir, "ds"))
    cells <- tibble(cell_id = c("c1", "c2"), metacell = c("01", "02"), samp_id = c("1", "2"), umis = c(5, 6))
    file <- fs::path(cache_dir, "ds", "cell_metadata.tsv")
    readr::write_tsv(cells, file)
    expect_equal(as_tibble(load_shiny_data("cell_metadata", "ds", cache_dir)), cells[, -1])
    readr::write_tsv(cells[, -1], file)
    expect_silent(md <- load_shiny_data("cell_metadata", "ds", cache_dir))
    expect_equal(as_tibble(md), cells[, -1])
})

test_that("the app keeps the last clusterings in the directory of the dataset", {
    dir <- withr::local_tempdir()
    withr::local_envvar(MCVIEW_CLUSTERING_CACHE_DIR = NA)
    prev_cache <- shiny::getShinyOption("cache")
    shiny::shinyOptions(cache = NULL)
    withr::defer(shiny::shinyOptions(cache = prev_cache))
    set.seed(60427)
    feat <- matrix(rnorm(200), 10, 20, dimnames = list(NULL, paste0("m", 1:20)))
    hc <- cluster_metacells(feat, "k1", clusterings_dir = dir)
    expect_identical(list.files(dir, all.files = TRUE, no.. = TRUE), ".clustering-k1.qs2")
    not_again <- function() stop("clustered again")
    expect_identical(cluster_metacells(feat, "k1", cached_dist = not_again, clusterings_dir = dir), hc)
    # another key, another number of metacells, or a file that can't be read: cluster
    expect_error(cluster_metacells(feat, "k2", cached_dist = not_again, clusterings_dir = dir), "clustered again")
    expect_error(cluster_metacells(feat[, 1:10], "k1", cached_dist = not_again, clusterings_dir = dir), "clustered again")
    writeLines("not a qs2 file", fs::path(dir, ".clustering-k1.qs2"))
    expect_identical(cluster_metacells(feat, "k1", clusterings_dir = dir)$merge, hc$merge)
    expect_identical(stored_clustering(dir, "k1", 20), hc)
    # a directory that can't be written
    expect_identical(cluster_metacells(feat, "k3", clusterings_dir = fs::path(dir, "no_such_dir"))$merge, hc$merge)

    # only the last files are kept
    Sys.setFileTime(fs::path(dir, ".clustering-k1.qs2"), Sys.time() - 100)
    for (key in c("k4", "k5")) store_clustering(hc, dir, key, max_files = 2)
    expect_setequal(list.files(dir, all.files = TRUE, no.. = TRUE), c(".clustering-k4.qs2", ".clustering-k5.qs2"))
})

test_that("the default genes are kept for the next start, until the dataset changes", {
    project <- withr::local_tempdir()
    dir <- fs::path(project, "cache", "ds")
    fs::dir_create(dir)
    set.seed(60427)
    mat <- matrix(rpois(30 * 12, 40), 30, 12, dimnames = list(paste0("g", 1:30), paste0("m", 1:12)))
    mat["g5", 1:3] <- 4000
    mat["g9", 4] <- 2000
    qs2::qs_save(mat, fs::path(dir, "mc_mat.qs2"))
    qs2::qs_save(colSums(mat), fs::path(dir, "mc_sum.qs2"))
    local_globals(project = project, cache_dir = fs::path(project, "cache"), config = list(), mc_data = list())
    # not saved: they can be promises to choose the genes of a project that no longer exists
    withr::defer(rm(list = c("default_gene1", "default_gene2"), envir = globalenv()))
    start <- function() {
        load_all_data(fs::path(project, "cache"), datasets = "ds")
        init_selected_genes()
        c(get("default_gene1", envir = globalenv()), get("default_gene2", envir = globalenv()))
    }

    expect_null(stored_default_genes("ds"))
    expect_identical(start(), c("g5", "g9"))
    expect_identical(stored_default_genes("ds"), c("g5", "g9"))
    # it isn't one of the dataset's objects
    expect_false(any(grepl("default_genes", ls(get("mc_data", envir = globalenv())$ds, all.names = TRUE))))
    # the next start doesn't read the matrix
    local({
        local_mocked_bindings(choose_default_genes = function(...) stop("chose them again"))
        expect_identical(start(), c("g5", "g9"))
        assign("config", list(selected_gene1 = "g1"), envir = globalenv())
        expect_identical(start(), c("g1", "g9"))
        assign("config", list(), envir = globalenv())
    })
    # a change of the dataset's lateral genes or matrix, or a file that can't be read
    qs2::qs_save("g5", fs::path(dir, "lateral_genes.qs2"))
    expect_null(stored_default_genes("ds"))
    expect_false("g5" %in% start())
    mat["g9", 2] <- 9000
    qs2::qs_save(mat, fs::path(dir, "mc_mat.qs2"))
    Sys.setFileTime(fs::path(dir, "mc_mat.qs2"), Sys.time() + 100)
    expect_identical(start()[1], "g9")
    writeLines("not a qs2 file", fs::path(dir, ".default_genes.qs2"))
    expect_identical(start()[1], "g9")
    expect_identical(stored_default_genes("ds")[1], "g9")
})

test_that("nothing is kept in a dataset linked from outside the project", {
    skip_on_os("windows")
    project <- withr::local_tempdir()
    elsewhere <- withr::local_tempdir()
    fs::dir_create(fs::path(project, "cache", "ds"))
    fs::link_create(elsewhere, fs::path(project, "cache", "linked"))
    local_globals(project = project)
    expect_equal(app_files_dir("ds"), fs::path(project, "cache", "ds"))
    expect_null(app_files_dir("linked"))
    expect_null(app_files_dir("no_such_dataset"))
})

test_that("the Cell types tab doesn't use the previous choice of cell types after they change", {
    local_small_dataset()
    types <- reactiveVal(get_mc_data("toy", "metacell_types"))
    colors <- reactiveVal(get_mc_data("toy", "cell_type_colors"))
    shiny::testServer(
        mod_cell_type_server,
        args = list(dataset = reactive("toy"), metacell_types = types, cell_type_colors = colors, gene_modules = reactive(tibble(gene = character(0), module = factor())), globals = reactiveValues()),
        {
            session$setInputs(x_axis_type = "cell_types")
            expect_null(chosen_cell_types()) # until the browser shows the selector
            session$setInputs(boxplot_cell_types = c("B", "NK", "T"))
            expect_identical(chosen_cell_types(), c("B", "NK", "T"))
            session$setInputs(boxplot_cell_types = c("B", "NK"))
            expect_identical(chosen_cell_types(), c("B", "NK"))
            # an edit that keeps the cell types keeps the choice
            types(types() %>% mutate(cell_type = ifelse(metacell == "m1", "T", cell_type)))
            session$flushReact()
            expect_identical(chosen_cell_types(), c("B", "NK"))
            # a renamed cell type: all of them, as the new selector
            types(types() %>% mutate(cell_type = ifelse(cell_type == "B", "B cells", cell_type)))
            colors(colors() %>% mutate(cell_type = ifelse(cell_type == "B", "B cells", cell_type)))
            session$flushReact()
            expect_identical(cell_type_choices(), c("B cells", "NK", "T"))
            expect_identical(chosen_cell_types(), c("B cells", "NK", "T"))
            session$setInputs(boxplot_cell_types = c("B cells", "NK", "T"))
            session$setInputs(boxplot_cell_types = "T")
            expect_identical(chosen_cell_types(), "T")
            session$setInputs(boxplot_cell_types = NULL)
            expect_null(chosen_cell_types())
        }
    )
})

test_that("default genes that were chosen before a re-import aren't used after it", {
    project <- withr::local_tempdir()
    dir <- fs::path(project, "cache", "ds")
    fs::dir_create(dir)
    mat <- matrix(10, 30, 12, dimnames = list(paste0("g", 1:30), paste0("m", 1:12)))
    mat["g5", 1] <- 4000
    mat["g9", 2] <- 2000
    qs2::qs_save(mat, fs::path(dir, "mc_mat.qs2"))
    qs2::qs_save(colSums(mat), fs::path(dir, "mc_sum.qs2"))
    Sys.chmod(fs::path(dir, "mc_mat.qs2"), "644", use_umask = FALSE)
    local_globals(project = project, cache_dir = fs::path(project, "cache"), config = list(), mc_data = list())
    withr::defer(rm(list = c("default_gene1", "default_gene2"), envir = globalenv()))

    load_all_data(fs::path(project, "cache"), datasets = "ds")
    files <- default_genes_files("ds")
    get_mc_data("ds", "mc_mat")
    rownames(mat) <- paste0("new", 1:30)
    qs2::qs_save(mat, fs::path(dir, "mc_mat.qs2"))
    Sys.setFileTime(fs::path(dir, "mc_mat.qs2"), Sys.time() + 100)
    init_selected_genes(files)
    expect_true(file.exists(fs::path(dir, ".default_genes.qs2")))
    expect_null(stored_default_genes("ds"))

    # the file can be read by whoever can read the dataset
    umask <- Sys.umask("077")
    withr::defer(Sys.umask(umask))
    write_app_file(1, dir, ".x.qs2")
    expect_equal(file.mode(fs::path(dir, ".x.qs2")), file.mode(fs::path(dir, "mc_mat.qs2")))
})
