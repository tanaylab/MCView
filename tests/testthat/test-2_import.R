MCView::create_project(project_dir)

test_that("import_dataset works", {
    set.seed(60427)
    dataset <- "PBMC163k"
    MCView::import_dataset(
        project = project_dir,
        dataset = dataset,
        anndata_file = fs::path(raw_dir, "metacells.h5ad"),
        cell_type_field = NULL,
        calc_gg_cor = FALSE
    )
    test_dataset(project_dir, dataset)
})

test_that("dataset_ls works", {
    expect_equal(dataset_ls(project_dir), c("PBMC163k"))
})

test_that("update_default_clusterings stores the clusterings that import_dataset stores", {
    file <- fs::path(project_dir, "cache", "PBMC163k", "default_clusterings.qs2")
    stored <- qs2::qs_read(file)
    update_default_clusterings(project_dir) # skips the dataset
    fs::file_delete(file)
    update_default_clusterings(project_dir)
    expect_identical(qs2::qs_read(file), stored)
})

test_that("import_dataset works when project was not created yet", {
    set.seed(60427)
    MCView::import_dataset(
        project = fs::path(test_dir, "PBMC1"),
        dataset = "PBMC163k",
        anndata_file = fs::path(raw_dir, "metacells.h5ad"),
        cell_type_field = NULL,
        calc_gg_cor = FALSE
    )

    test_dataset(fs::path(test_dir, "PBMC1"), "PBMC163k")
})

test_that("import_dataset works with implicit cell type field", {
    set.seed(60427)
    dataset <- "PBMC163k_ctf"
    MCView::import_dataset(
        project = project_dir,
        dataset = dataset,
        anndata_file = fs::path(raw_dir, "metacells.h5ad"),
        calc_gg_cor = FALSE
    )
    test_dataset(project_dir, dataset)
    expect_true("PBMC163k" %in% dataset_ls(project_dir)) # the other datasets are kept
    withr::defer(unlink(fs::path(project_dir, "cache", dataset)))
    withr::defer(gc())
})

test_that("import_dataset fails with non existing cell type field", {
    set.seed(60427)
    expect_error(
        MCView::import_dataset(
            project = project_dir,
            dataset = "PBMC163k_ctf1",
            anndata_file = fs::path(raw_dir, "metacells.h5ad"),
            cell_type_field = "savta",
            calc_gg_cor = FALSE
        ),
        "savta"
    )
    expect_false("PBMC163k_ctf1" %in% dataset_ls(project_dir)) # no partial dataset is left
    withr::defer(gc())
})

test_that("import_dataset works with cell type field and cell_type_colors file", {
    set.seed(60427)
    dataset <- "PBMC163k_ctf_ctcf"
    MCView::import_dataset(
        project = project_dir,
        dataset = dataset,
        anndata_file = fs::path(raw_dir, "metacells.h5ad"),
        cell_type_colors_file = fs::path(raw_dir, "cell-type-colors.csv"),
        calc_gg_cor = FALSE
    )
    test_dataset(project_dir, dataset)
    withr::defer(unlink(fs::path(project_dir, "cache", dataset)))
    withr::defer(gc())
})

test_that("import_dataset works with calc_gg_cor=TRUE", {
    MCView::import_dataset(
        project = project_dir,
        dataset = "PBMC163k_gg_cor",
        anndata_file = fs::path(raw_dir, "metacells.h5ad"),
        cell_type_colors_file = fs::path(raw_dir, "cell-type-colors.csv"),
        calc_gg_cor = TRUE
    )
    test_dataset(
        project_dir,
        "PBMC163k_gg_cor",
        required_files = c(
            "mc_mat.qs2",
            "mc_sum.qs2",
            "mc2d.qs2",
            "metacell_types.tsv",
            "cell_type_colors.tsv",
            "gg_mc_top_cor.qs2"
        )
    )
    withr::defer(unlink(fs::path(project_dir, "cache", "PBMC163k_ctf_ctcf")))
    withr::defer(gc())
})

test_that("import_dataset works with metacell_types file", {
    set.seed(60427)
    dataset <- "PBMC163k_mct"
    MCView::import_dataset(
        project = project_dir,
        dataset = dataset,
        anndata_file = fs::path(raw_dir, "metacells.h5ad"),
        metacell_types_file = fs::path(raw_dir, "metacell-types.csv"),
        calc_gg_cor = FALSE
    )
    test_dataset(project_dir, dataset)
    withr::defer(unlink(fs::path(project_dir, "cache", dataset)))
    withr::defer(gc())
})

test_that("import_dataset fails with non existing metacells in metacell types", {
    mc_types_file <- tempfile()
    mc_types <- tgutil::fread(fs::path(raw_dir, "metacell-types.csv"))
    mc_types$metacell[1] <- "savta"
    tgutil::fwrite(mc_types, mc_types_file)

    expect_error(
        MCView::import_dataset(
            project = project_dir,
            dataset = "PBMC163k_mct",
            anndata_file = fs::path(raw_dir, "metacells.h5ad"),
            metacell_types_file = mc_types_file,
            calc_gg_cor = FALSE
        )
    )

    withr::defer(unlink(mc_types_file))
    withr::defer(gc())
})

test_that("import_dataset warns about missing metacells in metacell types", {
    mc_types_file <- tempfile()
    mc_types <- tgutil::fread(fs::path(raw_dir, "metacell-types.csv"))
    mc_types <- mc_types[2:nrow(mc_types), ]
    tgutil::fwrite(mc_types, mc_types_file)

    expect_warning(
        MCView::import_dataset(
            project = project_dir,
            dataset = "PBMC163k_mct",
            anndata_file = fs::path(raw_dir, "metacells.h5ad"),
            metacell_types_file = mc_types_file,
            calc_gg_cor = FALSE
        )
    )

    withr::defer(unlink(mc_types_file))
    withr::defer(gc())
})

test_that("import_dataset works with metacell_types file and cell_type_colors file", {
    set.seed(60427)
    dataset <- "PBMC163k_mct"
    MCView::import_dataset(
        project = project_dir,
        dataset = dataset,
        anndata_file = fs::path(raw_dir, "metacells.h5ad"),
        metacell_types_file = fs::path(raw_dir, "metacell-types.csv"),
        cell_type_colors_file = fs::path(raw_dir, "cell-type-colors.csv"),
        calc_gg_cor = FALSE
    )
    test_dataset(project_dir, dataset)
    withr::defer(unlink(fs::path(project_dir, "cache", dataset)))
    withr::defer(gc())
})

test_that("dataset_rm works", {
    fs::dir_copy(fs::path(project_dir, "cache", dataset_ls(project_dir)[1]), fs::path(project_dir, "cache", "PBMC163k_rm"))
    expect_true("PBMC163k_rm" %in% dataset_ls(project_dir))
    dataset_rm(project_dir, "PBMC163k_rm")
    expect_true(!fs::dir_exists(fs::path(project_dir, "cache", "PBMC163k_rm")))
    expect_true(!("PBMC163k_rm" %in% dataset_ls(project_dir)))
})
