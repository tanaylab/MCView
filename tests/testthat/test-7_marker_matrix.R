# The matrices of the heatmaps (get_marker_matrix) and their markers, on a toy dataset in the global mc_data

# 21 metacells of 3 cell types (in no particular order), with genes high in each cell type, folds for the Inner,
# Stdev, Proj and Outliers heatmaps, metadata and gene modules
heatmap_data <- function(seed = 71) {
    set.seed(seed)
    n_genes <- 60
    metacells <- paste0("M", 1:21)
    types <- sample(rep(c("A", "B", "C"), 7))
    rates <- matrix(stats::rexp(n_genes * 3, 1 / 3), n_genes, 3, dimnames = list(NULL, c("A", "B", "C")))
    rates[1:10, "A"] <- rates[1:10, "A"] * 30
    rates[11:20, "B"] <- rates[11:20, "B"] * 30
    rates[21:30, "C"] <- rates[21:30, "C"] * 30
    mat <- matrix(stats::rpois(n_genes * 21, rates[, types]), n_genes, 21, dimnames = list(paste0("g", 1:n_genes), metacells))
    sparse_folds <- function(signed = FALSE) {
        f <- matrix(0, n_genes, 21, dimnames = dimnames(mat))
        f[1:40, ] <- round(stats::rexp(40 * 21) * stats::rbinom(40 * 21, 1, 0.5), 3)
        if (signed) {
            f[1:40, ] <- f[1:40, ] * sample(c(-1, 1), 40 * 21, replace = TRUE)
        }
        f[c(3, 25), ] <- 0 # genes without folds
        Matrix::Matrix(f, sparse = TRUE)
    }
    cells <- paste0("c", 1:12)
    deviant <- matrix(0, n_genes, 12, dimnames = list(rownames(mat), cells))
    deviant[1:30, ] <- round(stats::rexp(30 * 12) * stats::rbinom(30 * 12, 1, 0.4), 3)
    deviant[c(3, 25), ] <- 0
    list(
        mc_mat = mat,
        mc_sum = colSums(mat) * 1.3, # the UMIs of the genes not in mc_mat
        metacell_types = tibble(metacell = metacells, cell_type = types),
        cell_type_colors = tibble(cell_type = c("C", "A", "B"), color = c("red", "green", "blue")),
        metadata = tibble(metacell = metacells, age = sample(21) + 0.5, score = stats::rnorm(21), kind = sample(c("x", "y"), 21, replace = TRUE)),
        gene_modules = tibble(gene = paste0("g", c(1:6, 11:16, 21:26, 31:36)), module = factor(rep(c("mA", "mB", "mC", "mD"), each = 6))),
        inner_fold_mat = sparse_folds(),
        inner_stdev_mat = sparse_folds(),
        projected_fold = sparse_folds(signed = TRUE),
        deviant_fold_mat = Matrix::Matrix(deviant, sparse = TRUE),
        cell_types_of_cells = tibble(metacell = cells, cell_type = rep(c("A", "B", "C"), 4))
    )
}

# the dataset "toy" in the global mc_data (an environment, as the app keeps it), with the globals the heatmap code
# reads, until the calling test ends
local_heatmap_dataset <- function(data, env = parent.frame()) {
    prev <- mget(c("mc_data", "egc_epsilon", "config", "cache_dir"), envir = globalenv(), ifnotfound = list(NULL, NULL, NULL, NULL))
    withr::defer(purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv())), envir = env)
    assign("mc_data", list(toy = list2env(data[setdiff(names(data), "cell_types_of_cells")])), envir = globalenv())
    assign("egc_epsilon", 1e-5, envir = globalenv())
    assign("config", list(original_tabs = character(0)), envir = globalenv())
}

# the folds of the Markers heatmap, from the definition: the fraction of the gene's UMIs in each metacell plus 1e-5,
# over its median in the metacells
ref_fp <- function(data, genes, metacells = colnames(data$mc_mat)) {
    egc <- t(t(data$mc_mat[intersect(genes, rownames(data$mc_mat)), metacells, drop = FALSE]) / data$mc_sum[match(metacells, colnames(data$mc_mat))]) + 1e-5
    egc / matrixStats::rowMedians(egc)
}

# the heatmap of a fold matrix whose columns are put in the order ord: the genes ordered by the metacell they are
# highest in
ref_heatmap <- function(fp, ord, log = TRUE) {
    m <- fp[, ord, drop = FALSE]
    if (log) {
        m <- log2(m)
    }
    m[order(apply(m, 1, which.max)), , drop = FALSE]
}

with_seed <- function(seed, expr) {
    set.seed(seed) # force_cell_type breaks ties between cell types at random
    expr
}

toy_markers <- paste0("g", c(1, 2, 5, 12, 14, 18, 22, 27, 30, 41, 47, 55))

test_that("the Markers heatmap orders the metacells by the clustering of the folds of the markers", {
    data <- heatmap_data()
    local_heatmap_dataset(data)
    mt <- data$metacell_types
    fp <- ref_fp(data, toy_markers)

    for (force_cell_type in c(TRUE, FALSE)) {
        m <- with_seed(1, get_marker_matrix("toy", toy_markers, NULL, mt, data$cell_type_colors, force_cell_type = force_cell_type))
        ord <- with_seed(1, order_mc_by_most_var_genes(fp, force_cell_type = force_cell_type, metacell_types = mt))
        expect_identical(m, ref_heatmap(fp, ord))
    }
    # with force_cell_type the cell types are not split
    m <- with_seed(1, get_marker_matrix("toy", toy_markers, NULL, mt, data$cell_type_colors))
    expect_length(rle(mt$cell_type[match(colnames(m), mt$metacell)])$lengths, 3)

    # the metacells of some cell types: the folds of all the metacells, then the columns of these
    m <- with_seed(2, get_marker_matrix("toy", toy_markers, c("A", "C"), mt, data$cell_type_colors))
    sub_fp <- fp[, mt$cell_type[match(colnames(fp), mt$metacell)] %in% c("A", "C")]
    ord <- with_seed(2, order_mc_by_most_var_genes(sub_fp, force_cell_type = TRUE, metacell_types = mt))
    expect_identical(m, ref_heatmap(sub_fp, ord))

    # genes not in the dataset are left out
    expect_identical(with_seed(1, get_marker_matrix("toy", c(toy_markers, "not_a_gene"), NULL, mt, data$cell_type_colors)), with_seed(1, get_marker_matrix("toy", toy_markers, NULL, mt, data$cell_type_colors)))
})

test_that("the Local Markers heatmap takes the folds of the metacells shown", {
    data <- heatmap_data()
    local_heatmap_dataset(data)
    mt <- data$metacell_types
    zoom <- paste0("M", c(20, 3, 7, 11, 15, 2, 9, 18, 13))
    ct_mcs <- mt$metacell[mt$cell_type %in% c("A", "B")]

    cases <- list(
        list(cell_types = NULL, metacells = zoom, fp_metacells = zoom),
        list(cell_types = c("A", "B"), metacells = zoom, fp_metacells = intersect(zoom, ct_mcs)),
        list(cell_types = c("A", "B"), metacells = NULL, fp_metacells = ct_mcs)
    )
    for (case in cases) {
        m <- with_seed(3, get_marker_matrix("toy", toy_markers, case$cell_types, mt, data$cell_type_colors, recalc = TRUE, metacells = case$metacells))
        fp <- ref_fp(data, toy_markers, case$fp_metacells)
        if (!is.null(case$cell_types)) {
            fp <- fp[, colnames(fp) %in% ct_mcs, drop = FALSE]
        }
        ord <- with_seed(3, order_mc_by_most_var_genes(fp, force_cell_type = TRUE, metacell_types = mt))
        expect_identical(m, ref_heatmap(fp, ord))
    }
})

test_that("the metacells are ordered by a metadata field, and the cell types by the colors table or a metadata field", {
    data <- heatmap_data()
    local_heatmap_dataset(data)
    mt <- data$metacell_types
    colors <- data$cell_type_colors
    fp <- ref_fp(data, toy_markers)
    type_of <- function(m) mt$cell_type[match(colnames(m), mt$metacell)]
    by_age <- data$metadata$metacell[order(data$metadata$age)]

    # by age only
    m <- get_marker_matrix("toy", toy_markers, NULL, mt, colors, force_cell_type = FALSE, metadata_order = "age")
    expect_identical(m, ref_heatmap(fp, match(by_age, colnames(fp))))

    # by age within the cell types
    m <- with_seed(4, get_marker_matrix("toy", toy_markers, NULL, mt, colors, metadata_order = "age"))
    ord <- with_seed(4, order_mc_by_most_var_genes(fp, force_cell_type = TRUE, metacell_types = mt, secondary_order = by_age))
    expect_identical(m, ref_heatmap(fp, ord))
    expect_length(rle(type_of(m))$lengths, 3)
    for (ct in c("A", "B", "C")) {
        expect_identical(colnames(m)[type_of(m) == ct], by_age[by_age %in% mt$metacell[mt$cell_type == ct]])
    }

    # the cell types in the order of the colors table (C, A, B), each in the order of the clustering
    clustered <- with_seed(5, get_marker_matrix("toy", toy_markers, NULL, mt, colors))
    m <- with_seed(5, get_marker_matrix("toy", toy_markers, NULL, mt, colors, cell_type_metadata_order = "Colors table"))
    expect_identical(rle(type_of(m))$values, c("C", "A", "B"))
    for (ct in c("A", "B", "C")) {
        expect_identical(colnames(m)[type_of(m) == ct], colnames(clustered)[type_of(clustered) == ct])
    }
    # by the mean score of their metacells
    m <- with_seed(5, get_marker_matrix("toy", toy_markers, NULL, mt, colors, cell_type_metadata_order = "score"))
    mean_score <- tapply(data$metadata$score, mt$cell_type[match(data$metadata$metacell, mt$metacell)], mean)
    expect_identical(rle(type_of(m))$values, names(sort(mean_score)))
    for (ct in c("A", "B", "C")) {
        expect_identical(colnames(m)[type_of(m) == ct], colnames(clustered)[type_of(clustered) == ct])
    }

    # ignored: a categorical field for the cell types, the clustering, no field, or the cell type order without force_cell_type
    expect_identical(with_seed(5, get_marker_matrix("toy", toy_markers, NULL, mt, colors, cell_type_metadata_order = "kind")), clustered)
    for (field in list("Hierarchical-Clustering", "", "not_a_field")) {
        expect_identical(with_seed(5, get_marker_matrix("toy", toy_markers, NULL, mt, colors, metadata_order = field, cell_type_metadata_order = field)), clustered)
    }
    expect_identical(
        with_seed(6, get_marker_matrix("toy", toy_markers, NULL, mt, colors, force_cell_type = FALSE, cell_type_metadata_order = "Colors table")),
        with_seed(6, get_marker_matrix("toy", toy_markers, NULL, mt, colors, force_cell_type = FALSE))
    )
})

test_that("the Markers heatmap clusters by the stored distances of the default markers", {
    data <- heatmap_data()
    set.seed(8)
    d <- stats::dist(matrix(stats::rnorm(21 * 5), 21, 5, dimnames = list(colnames(data$mc_mat), NULL)))
    data$default_markers <- c(toy_markers, "g60")
    data$default_markers_dist <- d
    local_heatmap_dataset(data)
    mt <- data$metacell_types
    fp <- ref_fp(data, toy_markers)

    m <- with_seed(1, get_marker_matrix("toy", toy_markers, NULL, mt, data$cell_type_colors, force_cell_type = FALSE))
    expect_identical(m, ref_heatmap(fp, order_mc_by_most_var_genes(fp, cached_dist = function() d)))
    # the metacells of some cell types: the distances between them
    m <- with_seed(1, get_marker_matrix("toy", toy_markers, "B", mt, data$cell_type_colors, force_cell_type = FALSE))
    sub_fp <- fp[, mt$cell_type[match(colnames(fp), mt$metacell)] == "B"]
    expect_identical(m, ref_heatmap(sub_fp, order_mc_by_most_var_genes(sub_fp, cached_dist = function() d)))

    # not for other markers, nor for the metacells shown
    m <- with_seed(1, get_marker_matrix("toy", c(toy_markers, "g59"), NULL, mt, data$cell_type_colors, force_cell_type = FALSE))
    fp2 <- ref_fp(data, c(toy_markers, "g59"))
    expect_identical(m, ref_heatmap(fp2, order_mc_by_most_var_genes(fp2)))
    zoom <- paste0("M", 1:12)
    m <- with_seed(1, get_marker_matrix("toy", toy_markers, NULL, mt, data$cell_type_colors, force_cell_type = FALSE, recalc = TRUE, metacells = zoom))
    fp3 <- ref_fp(data, toy_markers, zoom)
    expect_identical(m, ref_heatmap(fp3, order_mc_by_most_var_genes(fp3)))
})

test_that("the Gene modules heatmap shows the folds of the summed expression of each module", {
    data <- heatmap_data()
    local_heatmap_dataset(data)
    mt <- data$metacell_types
    gm <- data$gene_modules
    modules <- c("mA", "mC", "mD")
    # the UMIs of the genes of each module, over the metacell's
    egc <- t(sapply(modules, function(mod) colSums(data$mc_mat[gm$gene[gm$module == mod], ]))) / rep(data$mc_sum, each = length(modules)) + 1e-5
    fp <- egc / matrixStats::rowMedians(egc)
    for (force_cell_type in c(TRUE, FALSE)) {
        m <- with_seed(7, get_marker_matrix("toy", modules, NULL, mt, data$cell_type_colors, gm, force_cell_type = force_cell_type, mode = "Gene modules"))
        ord <- with_seed(7, order_mc_by_most_var_genes(fp, force_cell_type = force_cell_type, metacell_types = mt))
        expect_identical(m, ref_heatmap(fp, ord))
    }
})

test_that("the Inner, Stdev, Proj and Outliers heatmaps show the stored folds of the markers that have any", {
    data <- heatmap_data()
    local_heatmap_dataset(data)
    mt <- data$metacell_types
    with_markers <- c(toy_markers, "g3", "g25", "not_a_gene") # g3 and g25 have no folds

    for (mode in c("Inner", "Stdev", "Proj", "Outliers")) {
        folds <- as.matrix(data[[c(Inner = "inner_fold_mat", Stdev = "inner_stdev_mat", Proj = "projected_fold", Outliers = "deviant_fold_mat")[[mode]]]])
        types <- if (mode == "Outliers") data$cell_types_of_cells else mt
        fp <- folds[intersect(with_markers, rownames(folds)[rowSums(folds != 0) > 0]), ]
        expect_false(any(c("g3", "g25") %in% rownames(fp)))
        for (force_cell_type in c(TRUE, FALSE)) {
            m <- with_seed(9, get_marker_matrix("toy", with_markers, NULL, types, data$cell_type_colors, force_cell_type = force_cell_type, mode = mode))
            ord <- with_seed(9, order_mc_by_most_var_genes(fp, force_cell_type = force_cell_type, metacell_types = types, epsilon = 1e-5, log_transform = FALSE))
            expect_identical(m, ref_heatmap(fp, ord, log = FALSE), label = paste(mode, force_cell_type))
        }
        # the metacells of a cell type
        m <- with_seed(9, get_marker_matrix("toy", with_markers, "B", types, data$cell_type_colors, mode = mode))
        expect_setequal(colnames(m), types$metacell[types$cell_type == "B"])
    }
})

test_that("the Proj heatmap keeps a marker whose signed folds sum to zero", {
    data <- heatmap_data()
    folds <- as.matrix(data$projected_fold)
    folds["g1", ] <- 0
    folds["g1", 1:4] <- c(1, -1, 0.5, -0.5)
    data$projected_fold <- Matrix::Matrix(folds, sparse = TRUE)
    local_heatmap_dataset(data)
    m <- get_marker_matrix("toy", toy_markers, NULL, data$metacell_types, data$cell_type_colors, force_cell_type = FALSE, mode = "Proj")
    expect_true("g1" %in% rownames(m))
})

test_that("a heatmap of a single metacell orders only the genes", {
    data <- heatmap_data()
    local_heatmap_dataset(data)
    mt <- data$metacell_types
    m <- get_marker_matrix("toy", toy_markers, NULL, mt, data$cell_type_colors, recalc = TRUE, metacells = "M4")
    expect_identical(m, log2(ref_fp(data, toy_markers, "M4")))
    # only the Markers heatmap shows the metacells chosen
    m <- get_marker_matrix("toy", toy_markers, NULL, mt, data$cell_type_colors, mode = "Inner", metacells = "M4")
    expect_setequal(colnames(m), colnames(data$mc_mat))
})

test_that("get_marker_matrix stops silently without the data of the heatmap", {
    data <- heatmap_data()
    local_heatmap_dataset(data[setdiff(names(data), c("inner_stdev_mat", "projected_fold"))])
    mt <- data$metacell_types
    expect_error(get_marker_matrix("toy", toy_markers, NULL, mt, mode = "Stdev"), class = "shiny.silent.error")
    expect_error(get_marker_matrix("toy", toy_markers, NULL, mt, mode = "Proj"), class = "shiny.silent.error")
    # no marker of the dataset, or none with folds
    expect_error(get_marker_matrix("toy", c("x", "y"), NULL, mt), class = "shiny.silent.error")
    expect_error(get_marker_matrix("toy", c("g3", "g25"), NULL, mt, mode = "Inner"), class = "shiny.silent.error")
    expect_error(get_marker_matrix("toy", toy_markers, NULL, mt, mode = "Other"), "unknown mode")
})

test_that("add_genes_to_marker_matrix adds the log folds of the genes above the heatmap, in reverse order", {
    data <- heatmap_data()
    local_heatmap_dataset(data)
    m <- with_seed(1, get_marker_matrix("toy", toy_markers, c("A", "B"), data$metacell_types, data$cell_type_colors))
    added <- add_genes_to_marker_matrix(m, c("g45", "not_a_gene", "g2"), "toy")
    expect_identical(added, rbind(log2(ref_fp(data, c("g2", "g45")))[, colnames(m)], m))
})

test_that("get_markers returns the stored markers, or computes them and keeps them", {
    data <- heatmap_data()
    local_heatmap_dataset(data)
    cache <- withr::local_tempdir()
    assign("cache_dir", cache, envir = globalenv())
    expected <- calc_marker_genes(t(t(data$mc_mat) / data$mc_sum), 20)

    expect_identical(get_markers("toy"), expected)
    expect_identical(mc_data$toy$marker_genes, expected)
    expect_identical(qs2::qs_read(fs::path(cache, "toy", "marker_genes.qs2")), expected)
    # stored markers are returned as they are
    assign("marker_genes", expected[1:5, ], envir = mc_data$toy)
    expect_identical(get_markers("toy"), expected[1:5, ])
    expect_identical(get_marker_genes("toy"), expected[1:5, ])

    # a cache directory it can't write to: kept in memory only
    rm("marker_genes", envir = mc_data$toy)
    blocker <- fs::path(cache, "file")
    writeLines("x", blocker)
    assign("cache_dir", fs::path(blocker, "cache"), envir = globalenv())
    out <- cli::cli_fmt(res <- get_markers("toy"))
    expect_identical(res, expected)
    expect_identical(mc_data$toy$marker_genes, expected)
    expect_match(paste(out, collapse = " "), "Could not save")
})

test_that("get_marker_genes returns the markers of each heatmap, and stops silently without its folds", {
    data <- heatmap_data()
    stored <- list(
        marker_genes = tibble(metacell = "M1", gene = "g1", rank = 1L, fp = c(g1 = 3)),
        marker_genes_inner_fold = tibble(metacell = "M1", gene = "g2", rank = 1L, fp = c(g2 = 3)),
        marker_genes_inner_stdev = tibble(metacell = "M1", gene = "g3", rank = 1L, fp = c(g3 = 3)),
        marker_genes_projected = tibble(metacell = "M1", gene = "g4", rank = 1L, fp = c(g4 = 3)),
        marker_genes_deviant_fold = tibble(metacell = "c1", gene = "g5", rank = 1L, fp = c(g5 = 3))
    )
    local_heatmap_dataset(c(data, stored))
    expect_identical(get_marker_genes("toy"), stored$marker_genes)
    expect_identical(get_marker_genes("toy", mode = "Markers"), stored$marker_genes)
    expect_identical(get_marker_genes("toy", mode = "Inner"), top_fold_genes(data$inner_fold_mat))
    expect_identical(get_marker_genes("toy", mode = "Stdev"), top_fold_genes(data$inner_stdev_mat, min_fold = 1))
    # a gene that varies a lot in one metacell comes before one that varies a little in all of them
    expect_identical(top_fold_genes(rbind(little = c(0.1, 0.1, 0.1), much = c(0, 0, 2)), min_fold = 1)$gene, c("much", "little"))
    expect_identical(get_marker_genes("toy", mode = "Proj"), stored$marker_genes_projected)
    expect_identical(get_marker_genes("toy", mode = "Outliers"), top_fold_genes(data$deviant_fold_mat))

    folds <- c(Inner = "inner_fold_mat", Stdev = "inner_stdev_mat", Proj = "projected_fold", Outliers = "deviant_fold_mat")
    tabs <- c(Inner = "Inner-fold", Stdev = "Stdev-fold", Proj = "Projected-fold", Outliers = "Outliers")
    local_heatmap_dataset(c(data[setdiff(names(data), folds)], stored))
    notes <- character(0)
    local_mocked_bindings(showNotification = function(ui, ...) notes <<- c(notes, as.character(ui)))
    for (mode in names(folds)) {
        assign("config", list(original_tabs = character(0)), envir = globalenv())
        expect_error(get_marker_genes("toy", mode = mode), class = "shiny.silent.error")
        expect_length(notes, 0)
        # the tab was asked for in the config: tell why it is empty
        assign("config", list(original_tabs = tabs[[mode]]), envir = globalenv())
        expect_error(get_marker_genes("toy", mode = mode), class = "shiny.silent.error")
        expect_length(notes, 1)
        notes <- character(0)
    }
})

test_that("the stored default clusterings are those of the heatmaps the app starts with", {
    data <- heatmap_data()
    prev <- mget(c("mc_data", "egc_epsilon", "config"), envir = globalenv(), ifnotfound = list(NULL, NULL, NULL))
    withr::defer(purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv())))
    assign("egc_epsilon", 1e-5, envir = globalenv())
    assign("config", list(original_tabs = character(0)), envir = globalenv())
    withr::defer(shiny::shinyOptions(cache = NULL))

    project <- withr::local_tempdir()
    fs::dir_create(fs::path(project, "config"))
    writeLines("title: toy", fs::path(project, "config", "config.yaml"))
    cache_dir <- fs::path(project, "cache")
    save <- function(object, name, flat = FALSE) serialize_shiny_data(object, name, dataset = "ds", cache_dir = cache_dir, flat = flat)
    suppressMessages({
        save(data$mc_mat, "mc_mat")
        save(data$mc_sum, "mc_sum")
        save(data$metacell_types, "metacell_types", flat = TRUE)
        save(data$cell_type_colors, "cell_type_colors", flat = TRUE)
        save(data$gene_modules, "gene_modules", flat = TRUE)
        save(data$inner_fold_mat, "inner_fold_mat")
        save(calc_marker_genes(t(t(data$mc_mat) / data$mc_sum), 20), "marker_genes")
        save(select_top_fold_genes_per_metacell(as.matrix(data$inner_fold_mat), minimal_relative_log_fraction = 0.5, fold_change_reg = 0), "marker_genes_inner_fold")
        # the outlier cells: each with the first metacell of its cell type as the most similar
        save(data$deviant_fold_mat, "deviant_fold_mat")
        save(select_top_fold_genes_per_metacell(as.matrix(data$deviant_fold_mat), minimal_relative_log_fraction = 0.5, fold_change_reg = 0), "marker_genes_deviant_fold")
        cells <- data$cell_types_of_cells
        save(tibble(cell_id = cells$metacell, most_similar = data$metacell_types$metacell[match(cells$cell_type, data$metacell_types$cell_type)]), "outliers_metadata")
    })

    suppressMessages(update_default_clusterings(project))
    clusterings <- qs2::qs_read(fs::path(cache_dir, "ds", "default_clusterings.qs2"))
    expect_length(clusterings, 4) # Markers, Gene modules, Inner and Outliers
    expect_true(all(purrr::map_lgl(clusterings, ~ inherits(.x, "hclust"))))

    # the heatmaps the app starts with, as it computes them
    heatmaps <- function() {
        load_all_data(cache_dir, datasets = "ds")
        mt <- get_metacell_types_data("ds")
        colors <- get_cell_type_data("ds")
        gm <- get_mc_data("ds", "gene_modules") %>% mutate(gene = as.character(gene), module = factor(module))
        # the outlier cells have the cell types of their most similar metacells
        cell_types <- get_mc_data("ds", "outliers_metadata") %>%
            left_join(mt, by = c(most_similar = "metacell")) %>%
            select(metacell = cell_id, cell_type)
        purrr::map(c("Markers", "Gene modules", "Inner", "Outliers"), function(mode) {
            m <- if (mode == "Gene modules") levels(gm$module) else choose_markers(get_marker_genes("ds", mode = mode), 100)
            types <- if (mode == "Outliers") cell_types else mt
            with_seed(10, get_marker_matrix("ds", m, colors$cell_type, types, colors, gm, mode = mode))
        })
    }
    shiny::shinyOptions(cache = cachem::cache_mem())
    unlink(fs::path(cache_dir, "ds", "default_clusterings.qs2"))
    clustered <- heatmaps()
    # with the stored clusterings the app clusters none of them
    qs2::qs_save(clusterings, fs::path(cache_dir, "ds", "default_clusterings.qs2"))
    shiny::shinyOptions(cache = cachem::cache_mem())
    local_mocked_bindings(cor_dist = function(feat) stop("clustered the metacells"))
    expect_equal(heatmaps(), clustered, tolerance = 1e-12)
    # but other markers are clustered
    expect_error(with_seed(10, get_marker_matrix("ds", paste0("g", 1:20), NULL, get_metacell_types_data("ds"), mode = "Markers")), "clustered the metacells")
})
