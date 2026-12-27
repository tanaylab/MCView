library(golem)

test_that("app ui", {
    init_config(project = project_dir)
    load_all_data(cache_dir = project_cache_dir(project_dir))
    init_defs()
    ui <- app_ui()
    expect_shinytaglist(ui)
})

test_that("default genes are different marker genes that separate the cell types", {
    init_config(project = project_dir)
    load_all_data(cache_dir = project_cache_dir(project_dir))
    config$selected_gene1 <<- NULL
    config$selected_gene2 <<- NULL
    init_selected_genes()

    dataset <- dataset_ls(project_dir)[1]
    genes <- c(default_gene1, default_gene2)
    expect_length(unique(genes), 2)
    expect_true(all(genes %in% get_mc_data(dataset, "marker_genes")$gene))
    expect_false(any(genes %in% c(get_mc_data(dataset, "lateral_genes"), get_mc_data(dataset, "noisy_genes"))))

    egc <- log2(t(get_mc_egc(dataset, genes = genes)) + 1e-5)
    types <- get_mc_data(dataset, "metacell_types")
    types <- types$cell_type[match(rownames(egc), types$metacell)]
    for (gene in genes) {
        # expressed in many metacells, and most of its variance is between the cell types
        expect_gt(mean(egc[, gene] > min(egc[, gene]) + 3), 0.1)
        expect_gt(summary(lm(egc[, gene] ~ types))$r.squared, 0.5)
    }
    expect_lt(abs(cor(egc[, 1], egc[, 2])), 0.7)
})

test_that("app server", {
    init_config(project = project_dir)
    load_all_data(cache_dir = project_cache_dir(project_dir))
    init_defs()
    server <- app_server
    expect_is(server, "function")
})


test_that(
    "app launches",
    {
        skip_on_ci()
        skip_on_cran()
        skip_on_travis()
        skip_on_appveyor()
        x <- processx::process$new(
            "R",
            c(
                "-e",
                glue("pkgload::load_all(here::here());run_app(project = '{project_dir}')")
            )
        )
        Sys.sleep(5)
        expect_true(x$is_alive())
        x$kill()
    }
)
