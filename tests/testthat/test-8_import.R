# a small anndata object with the fields import_dataset() needs
toy_adata <- function(metacells = sprintf("M%d.%02d", 1:40, 1:40), genes = sprintf("G%03d", 1:200), drop_var = NULL, obs = NULL, zeros = FALSE, uns = list(mcview_format = "1.0", outliers = 0, metacells_algorithm = "test")) {
    withr::local_seed(60427)
    n <- length(metacells)
    type <- (seq_len(n) - 1) %% 4
    profiles <- matrix(rexp(4 * length(genes)) * exp(rbinom(4 * length(genes), 1, 0.2) * rnorm(4 * length(genes), 0, 2.5)), 4)
    x <- profiles[type + 1, ] * exp(rnorm(n * length(genes), 0, 0.2))
    x <- x / rowSums(x)
    dimnames(x) <- list(metacells, genes)
    # u, v, w: the coordinates that the default colors of the cell types are taken from
    obs_df <- data.frame(row.names = metacells, grouped = rep(50, n), total_umis = rep(1e5, n), x = rnorm(n), y = rnorm(n), u = 3 * (type == 0), v = 3 * (type == 1), w = 3 * (type == 2), type = paste0("T", type))
    if (!is.null(obs)) {
        obs_df <- cbind(obs_df, obs)
    }
    if (zeros) {
        obs_df[["__zeros_downsample_umis"]] <- 1000
    }
    var <- data.frame(row.names = genes, lateral_gene = seq_along(genes) %in% 1:5, noisy_gene = seq_along(genes) %in% 5:7, marker_gene = TRUE)
    adata <- anndata::AnnData(X = x, obs = obs_df, var = var[, setdiff(colnames(var), drop_var), drop = FALSE], uns = uns)
    if (zeros) {
        adata$layers[["zeros"]] <- matrix(rpois(n * length(genes), 5) * 1.0, n)
    }
    adata$obsp[["obs_outgoing_weights"]] <- Matrix::sparseMatrix(i = seq_len(n), j = c(2:n, 1), x = 1, dims = c(n, n))
    adata
}

toy_import <- function(project, adata = toy_adata(), dataset = "ds", ...) {
    suppressWarnings(suppressMessages(import_dataset(project, dataset, adata, calc_gg_cor = FALSE, ...)))
}

toy_file <- function(project, name) {
    file <- fs::path(project, "cache", "ds", name)
    if (grepl("tsv$", name)) fread(file, colClasses = list(character = 1)) %>% as_tibble() else qs2::qs_read(file)
}

n_files <- function(dir) length(list.files(dir, recursive = TRUE, all.files = TRUE))

load_toy <- function(project) {
    init_config(project = project)
    load_all_data(cache_dir = project_cache_dir(project))
}

local_project <- function(env = parent.frame()) fs::path(withr::local_tempdir(.local_envir = env), "project")

test_that("a failed import keeps the previous dataset", {
    project <- local_project()
    toy_import(project)
    dir <- fs::path(project, "cache", "ds")
    before <- tools::md5sum(list.files(dir, full.names = TRUE))

    expect_error(toy_import(project, fs::path(project, "no_such_file.h5ad")), "doesn't\\s+exist")
    expect_error(toy_import(project, cell_type_field = "no_such_field"), "not\\s+a\\s+field")
    expect_identical(tools::md5sum(list.files(dir, full.names = TRUE)), before)
    expect_equal(as.character(dataset_ls(project)), "ds")

    # a successful import replaces it and leaves nothing else
    toy_import(project, toy_adata(paste0("N", 1:40)))
    expect_equal(toy_file(project, "metacell_types.tsv")$metacell[1], "N1")
    expect_equal(list.files(fs::path(project, "cache"), all.files = TRUE, no.. = TRUE), "ds")
})

test_that("an import in progress doesn't change the existing dataset", {
    project <- local_project()
    toy_import(project)
    dir <- fs::path(project, "cache", "ds")
    before <- tools::md5sum(list.files(dir, full.names = TRUE))
    during <- NULL
    clusterings <- calc_default_clusterings
    local_mocked_bindings(calc_default_clusterings = function(...) { # one of the last steps
        during <<- tools::md5sum(list.files(dir, full.names = TRUE))
        clusterings(...)
    })
    toy_import(project, toy_adata(paste0("N", 1:40)))
    expect_identical(during, before)
    expect_equal(toy_file(project, "metacell_types.tsv")$metacell[1], "N1")
})

test_that("an import that fails keeps the dataset that another import wrote in the meantime", {
    project <- local_project()
    local_mocked_bindings(verify_qs2_files = function(dir) {
        fs::dir_copy(dir, fs::path(project, "cache", "ds")) # the other import
        cli::cli_abort("failed")
    })
    expect_error(toy_import(project), "failed")
    expect_true(fs::file_exists(fs::path(project, "cache", "ds", "mc_mat.qs2")))
    expect_equal(list.files(fs::path(project, "cache"), all.files = TRUE, no.. = TRUE), "ds")
})

test_that("an import with a file that was not written completely fails and keeps the previous dataset", {
    project <- local_project()
    toy_import(project)
    dir <- fs::path(project, "cache", "ds")
    before <- tools::md5sum(list.files(dir, full.names = TRUE))
    verify <- verify_qs2_files
    for (size in c(0, 100)) {
        local_mocked_bindings(verify_qs2_files = function(dir) {
            file <- fs::path(dir, "mc_mat.qs2")
            writeBin(readBin(file, "raw", size), file)
            verify(dir)
        })
        expect_error(toy_import(project), "not\\s+written\\s+completely")
        expect_identical(tools::md5sum(list.files(dir, full.names = TRUE)), before)
    }
})

test_that("deleting or importing over a linked dataset keeps the files it is linked to", {
    project <- local_project()
    toy_import(project)
    dir <- fs::path(project, "cache", "ds")
    n <- n_files(dir)
    other <- fs::path(fs::path_dir(project), "other")
    suppressMessages(create_project(other, edit_config = FALSE))
    link <- fs::path(other, "cache", "ds")

    fs::link_create(dir, link)
    dataset_rm(other, "ds")
    expect_false(fs::link_exists(link))
    expect_equal(n_files(dir), n)

    fs::link_create(dir, link)
    toy_import(other)
    expect_false(fs::link_exists(link))
    expect_equal(n_files(dir), n)
    expect_true(fs::file_exists(fs::path(link, "mc_mat.qs2")))
})

test_that("dataset names that are not a directory of the cache are rejected", {
    project <- local_project()
    toy_import(project)
    n <- n_files(project)
    for (name in c("..", ".", ".hidden")) {
        expect_error(toy_import(project, dataset = name), "cannot\\s+start")
    }
    for (name in c("..", ".", "", "nope")) {
        expect_error(dataset_rm(project, name), "doesn't\\s+exist")
    }
    expect_equal(n_files(project), n)
})

test_that("create_bundle doesn't overwrite its own project", {
    project <- local_project()
    toy_import(project)
    n <- n_files(project)
    for (overwrite in c(FALSE, TRUE)) {
        expect_error(suppressMessages(create_bundle(project, fs::path_dir(project), "project", overwrite = overwrite)), "project\\s+itself")
    }
    expect_equal(n_files(project), n)
})

test_that("a light bundle can be bundled again", {
    project <- local_project()
    toy_import(project)
    dir <- fs::path_dir(project)
    capture.output(suppressMessages({
        create_bundle(project, dir, "b1", light_version = TRUE)
        create_bundle(fs::path(dir, "b1"), dir, "b2", light_version = TRUE, excluded_tabs = "QC")
        create_bundle(project, dir, "b3", excluded_tabs = "QC")
        create_bundle(project, dir, "b4")
    }))
    config <- yaml::read_yaml(project_config_file(fs::path(dir, "b2")))
    expect_true(config$light_version)
    expect_equal(config$excluded_tabs, "QC")

    # tabs can be excluded also without a light version
    config <- yaml::read_yaml(project_config_file(fs::path(dir, "b3")))
    expect_null(config$light_version)
    expect_equal(config$excluded_tabs, "QC")
    expect_null(yaml::read_yaml(project_config_file(fs::path(dir, "b4")))$excluded_tabs)
})

test_that("a project can be imported from its own copy of the metacells file", {
    project <- local_project()
    source <- fs::path(fs::path_dir(project), "source.h5ad")
    toy_adata()$write_h5ad(source)
    own <- source_metacells_file_path(project)
    toy_import(project, source, copy_source_file = TRUE)
    size <- file.size(source)
    for (copy in c(TRUE, FALSE)) {
        toy_import(project, own, copy_source_file = copy)
        expect_false(fs::link_exists(own))
        expect_equal(file.size(own), size)
    }
    # a link in the project
    toy_import(project, source)
    toy_import(project, own)
    expect_equal(fs::path_real(own), fs::path_real(source))
    toy_import(project, own, copy_source_file = TRUE)
    expect_false(fs::link_exists(own))
    expect_equal(file.size(own), size)
})

test_that("update_metadata keeps the metacells that the previous metadata doesn't have", {
    project <- local_project()
    toy_import(project)
    mcs <- toy_file(project, "metacell_types.tsv")$metacell
    suppressWarnings(suppressMessages({
        update_metadata(project, "ds", data.frame(metacell = mcs[1:20], a = 1:20))
        update_metadata(project, "ds", data.frame(metacell = c(mcs[21:40], "-1"), b = 21:41))
    }))
    md <- toy_file(project, "metadata.tsv")
    expect_setequal(md$metacell, mcs)
    expect_equal(md$a[match(mcs, md$metacell)], c(1:20, rep(NA, 20)))
    expect_equal(md$b[match(mcs, md$metacell)], c(rep(NA, 20), 21:40))
})

test_that("update_metacell_types keeps the types of metacells that are not in the file", {
    project <- local_project()
    toy_import(project)
    before <- toy_file(project, "metacell_types.tsv")
    file <- withr::local_tempfile(fileext = ".csv")
    fwrite(data.frame(metacell = before$metacell[1:3], cell_type = c("new", NA, "new")), file)
    expect_message(update_metacell_types(project, "ds", file), "37")
    after <- toy_file(project, "metacell_types.tsv")
    expect_equal(after$metacell, before$metacell)
    expect_equal(after$cell_type[-(1:3)], before$cell_type[-(1:3)])
    expect_equal(after$cell_type[c(1, 3)], c("new", "new"))
    expect_true(after$cell_type[2] %in% c(NA, ""))

    fwrite(data.frame(metacell = before$metacell[c(1, 1)], cell_type = c("a", "b")), file)
    expect_error(suppressMessages(update_metacell_types(project, "ds", file)), "more\\s+than\\s+once")
})

test_that("metacells named by numbers keep their names", {
    mcs <- c(sprintf("%03d", 0:37), "1.10", "2.20")
    project <- local_project()
    files <- withr::local_tempdir()
    types <- fs::path(files, "types.csv")
    metadata <- fs::path(files, "metadata.csv")
    graph <- fs::path(files, "graph.csv")
    layout <- fs::path(files, "layout.csv")
    fwrite(data.frame(metacell = mcs, cell_type = "A"), types)
    fwrite(data.frame(metacell = mcs, value = 1:40), metadata)
    fwrite(data.frame(from = mcs[1:5], to = mcs[2:6], weight = 1), graph)
    fwrite(data.frame(metacell = mcs, x = 1:40, y = 1:40), layout)
    toy_import(project, toy_adata(mcs), metacell_types_file = types, metadata = metadata, metacell_graphs = list(g = graph), layout = layout, default_graph = graph)
    load_toy(project)
    expect_equal(get_metacell_types_data("ds")$metacell, mcs)
    expect_equal(as.character(get_metacell_types_data("ds")$cell_type), rep("A", 40))
    expect_equal(get_mc_data("ds", "metadata")$metacell, mcs)
    expect_equal(get_mc_data("ds", "mc2d")$mc_id, mcs)
    expect_equal(get_mc_data("ds", "metacell_graphs")$g$from, mcs[1:5])
    suppressMessages(update_metadata(project, "ds", data.frame(metacell = mcs, other = 1:40)))
    expect_equal(toy_file(project, "metadata.tsv")$metacell, mcs)
})

test_that("metacell graphs can be tibbles or data.tables", {
    g <- data.frame(from = c("a", "b"), to = c("b", "c"), weight = 1)
    for (graph in list(as_tibble(g), data.table::as.data.table(g), g)) {
        res <- suppressMessages(read_metacell_graphs(list(x = graph), c("a", "b", "c")))
        expect_equal(as.data.frame(res$x), g)
    }
})

test_that("numeric sample ids get the expression of their own sample", {
    project <- local_project()
    toy_import(project)
    mcs <- toy_file(project, "metacell_types.tsv")$metacell
    # the cells of each sample are in metacells of one cell type
    cells <- tibble(cell_id = paste0("c", 1:400), samp_id = rep(c(2, 3, 5, 10), 100), metacell = rep(mcs, 10))
    file <- withr::local_tempfile(fileext = ".csv")
    fwrite(cells, file)
    for (cell_metadata in list(cells, file)) {
        suppressMessages(import_cell_metadata(project, "ds", cell_metadata))
        load_toy(project)
        assign("egc_epsilon", 1e-5, envir = globalenv())
        expect_equal(get_samples_list("ds"), c("2", "3", "5", "10"))
        expect_type(get_samp_metadata("ds")$samp_id, "character")
        gene <- "G050"
        egc <- get_samples_gene_egc(gene, "ds")
        expected <- tapply(get_mc_egc("ds", genes = gene)[1, cells$metacell], cells$samp_id, mean)
        ids <- get_samp_metadata("ds")$samp_id
        expect_equal(unname(egc[ids]), as.vector(expected[ids]), tolerance = 1e-6)
    }
})

test_that("import_cell_metadata ignores cells without a metacell of the dataset and rejects duplicated cells", {
    project <- local_project()
    toy_import(project)
    mcs <- toy_file(project, "metacell_types.tsv")$metacell
    cells <- tibble(cell_id = paste0("c", 1:400), samp_id = rep(c("s1", "s2"), 200))
    cell_to_metacell <- tibble(cell_id = cells$cell_id, metacell = c("M999.99", "-1", rep(mcs, 10)[-(1:2)]))
    suppressWarnings(suppressMessages(import_cell_metadata(project, "ds", cells, cell_to_metacell)))
    expect_equal(nrow(toy_file(project, "cell_metadata.tsv")), 398)
    expect_setequal(toy_file(project, "metadata.tsv")$metacell, mcs)

    expect_error(suppressMessages(import_cell_metadata(project, "ds", cells, rbind(cell_to_metacell, cell_to_metacell[5, ]))), "duplicated\\s+cell")
})

test_that("alternative gene names are used in the QC tables", {
    alt <- data.frame(gene_name = c("G001", "G006", "G050"), alt_name = c("LAT", "NOISY", "ALT"))
    adata <- toy_adata(zeros = TRUE)
    orig <- local_project()
    toy_import(orig, adata)
    renamed <- local_project()
    toy_import(renamed, adata, gene_names = alt)
    for (name in c("gene_qc.qs2", "gene_zero_fold.qs2")) {
        tables <- lapply(c(orig, renamed), function(project) as.data.frame(lapply(toy_file(project, name), unname)))
        tables[[1]]$gene <- modify_gene_names(tables[[1]]$gene, alt)
        expect_equal(tables[[2]], tables[[1]], info = name)
    }
    expect_equal(toy_file(renamed, "gene_qc.qs2") %>% filter(gene %in% alt$alt_name) %>% pull(type, gene), c(LAT = "lateral", NOISY = "noisy", ALT = "other"))
})

test_that("duplicated gene names are reported", {
    adata <- toy_adata()
    adata$var_names <- c(sprintf("G%03d", 1:199), "G001")
    expect_error(toy_import(local_project(), adata), "more\\s+than\\s+once")
})

test_that("optional fields of the anndata object can be missing", {
    for (drop_var in c("lateral_gene", "marker_gene", "noisy_gene")) {
        project <- local_project()
        toy_import(project, toy_adata(drop_var = drop_var))
        expect_true(fs::file_exists(fs::path(project, "cache", "ds", "qc_stats.qs2")), info = drop_var)
    }
    project <- local_project()
    toy_import(project, toy_adata(uns = list(mcview_format = "1.0")))
    expect_true(fs::file_exists(fs::path(project, "app.R")))
    expect_error(toy_import(local_project(), toy_adata(uns = list(a = 1))), "mcview_format")
})

test_that("a layout or a graph can be given without the other", {
    mcs <- rownames(toy_adata()$obs)
    layout <- data.frame(metacell = mcs, x = 101:140, y = 1:40)
    graph <- data.frame(from = mcs[1], to = mcs[3], weight = 7)
    project <- local_project()
    toy_import(project)
    default <- toy_file(project, "mc2d.qs2")

    toy_import(project, layout = layout)
    expect_equal(unname(toy_file(project, "mc2d.qs2")$mc_x), 101:140)
    expect_equal(as.data.frame(toy_file(project, "mc2d.qs2")$graph), as.data.frame(default$graph))
    toy_import(project, default_graph = graph)
    expect_equal(toy_file(project, "mc2d.qs2")$graph$weight, 7)
    expect_equal(toy_file(project, "mc2d.qs2")$mc_x, default$mc_x)
})

test_that("the default colors of the cell types don't depend on the order of the types file", {
    mcs <- rownames(toy_adata()$obs)
    types <- data.frame(metacell = mcs, cell_type = paste0("T", 0:39 %% 4))
    file <- withr::local_tempfile(fileext = ".csv")
    colors <- lapply(list(1:40, order(types$cell_type, mcs)), function(i) {
        fwrite(types[i, ], file)
        project <- local_project()
        set.seed(1)
        groups <- NULL
        local_mocked_bindings(data_colors = function(data, groups, ...) {
            groups <<- split(rownames(data), groups, drop = TRUE)
            c(T0 = "red", T1 = "blue", T2 = "green", T3 = "black")
        }, .package = "chameleon")
        toy_import(project, metacell_types_file = file)
        lapply(groups, sort)
    })
    expect_equal(colors[[1]], lapply(split(mcs, types$cell_type), sort))
    expect_equal(colors[[2]], colors[[1]])
})

test_that("categories that are numbers can have colors", {
    mcs <- rownames(toy_adata()$obs)
    cluster_colors <- c("0" = "#FF0000", "1" = "#00FF00", "2" = "#0000FF")
    adata <- toy_adata(obs = data.frame(leiden = as.character(0:39 %% 3), score = 1:40))
    project <- local_project()
    file <- withr::local_tempfile(fileext = ".yaml")
    yaml::write_yaml(list(leiden = as.list(cluster_colors), type = list(T0 = "red", T1 = "blue", T2 = "green", T3 = "black"), score = list(colors = c("white", "red"), breaks = c(1, 40))), file)
    toy_import(project, adata, metadata_fields = c("leiden", "type", "score"), metadata_colors = file)
    load_toy(project)
    expect_false(is_numeric_field(get_mc_data("ds", "metadata"), "leiden"))
    expect_true(is_numeric_field(get_mc_data("ds", "metadata"), "score"))
    expect_equal(get_metadata_colors("ds", "leiden")[names(cluster_colors)], cluster_colors)

    suppressMessages(update_metadata_colors(project, "ds", list(leiden = rev(cluster_colors))))
    expect_equal(toy_file(project, "metadata_colors.qs2")$leiden, rev(cluster_colors))
})

test_that("a self-contained bundle uses the tag of the highest version", {
    tags <- tibble(name = c("test", "v0.2.10", "v0.2.66", "v0.2.9"), commit = c("a", "b", "c", "d"))
    expect_equal(latest_version_tag(tags)$name, "v0.2.66")
    expect_equal(latest_version_tag(tags)$commit, "c")
})
