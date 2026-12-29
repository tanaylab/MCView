test_bundle <- function(project_bundle) {
    expect_true(fs::dir_exists(project_bundle))
    expect_true(fs::dir_exists(fs::path(project_bundle, "cache")))
    expect_true(fs::dir_exists(fs::path(project_bundle, "cache", "PBMC163k")))
    expect_true(fs::dir_exists(fs::path(project_bundle, "config")))
    expect_true(fs::file_exists(fs::path(project_bundle, "app.R")))
    expect_true(fs::file_exists(fs::path(project_bundle, "config", "config.yaml")))
    expect_true(fs::file_exists(fs::path(project_bundle, "config", "about.Rmd")))

    test_dataset(project_bundle, "PBMC163k")

    config_file <- project_config_file(project_dir)
    config <- yaml::read_yaml(config_file)
    config_bundle <- yaml::read_yaml(fs::path(project_bundle, "config", "config.yaml"))

    expect_equal(config, config_bundle)
}


test_that("create_bundle works", {
    MCView::create_bundle(project = project_dir, path = bundle_dir, name = "PBMC")

    project_bundle <- fs::path(bundle_dir, "PBMC")
    withr::defer(fs::dir_delete((project_bundle)))
    test_bundle(project_bundle)
})

test_that("create_bundle works with self-contained=TRUE", {
    MCView::create_bundle(project = project_dir, path = bundle_dir, name = "PBMC_sc", self_contained = TRUE)

    project_bundle <- fs::path(bundle_dir, "PBMC_sc")
    test_bundle(project_bundle)
})

test_that("create_bundle works with overwrite=TRUE", {
    MCView::create_bundle(project = project_dir, path = bundle_dir, name = "PBMC")
    MCView::create_bundle(project = project_dir, path = bundle_dir, name = "PBMC", overwrite = TRUE)

    project_bundle <- fs::path(bundle_dir, "PBMC")
    withr::defer(fs::dir_delete((project_bundle)))
    test_bundle(project_bundle)
})

test_that("create_bundle fails with overwrite=FALSE", {
    MCView::create_bundle(project = project_dir, path = bundle_dir, name = "PBMC")
    expect_error(MCView::create_bundle(project = project_dir, path = bundle_dir, name = "PBMC"))
})

test_that(
    "bundle app launches",
    {
        withr::local_dir(fs::path(bundle_dir, "PBMC"))

        skip_on_ci()
        skip_on_cran()
        skip_on_travis()
        skip_on_appveyor()
        x <- processx::process$new(
            "Rscript",
            "app.R"
        )
        Sys.sleep(5)
        expect_true(x$is_alive())
        x$kill()
    }
)

test_that(
    "bundle app launches when self-contaiend=TRUE",
    {
        withr::local_dir(fs::path(bundle_dir, "PBMC_sc"))

        skip_on_ci()
        skip_on_cran()
        skip_on_travis()
        skip_on_appveyor()
        x <- processx::process$new(
            "Rscript",
            "app.R"
        )
        Sys.sleep(5)
        expect_true(x$is_alive())
        x$kill()
    }
)

test_that("bundles and local copies include the data file, and not the login name", {
    dir <- withr::local_tempdir()
    project <- fs::path(dir, "proj")
    fs::dir_create(fs::path(project, c("config", "cache/ds")))
    writeLines("a", fs::path(project, "cache/ds/mat.tsv"))
    writeLines("title: x", project_config_file(project))
    writeLines("data", fs::path(dir, "source.h5ad"))
    fs::link_create(fs::path(dir, "source.h5ad"), source_metacells_file_path(project))
    command <- c("library(MCView)", "", 'setwd("/home/someone/x")', 'import_dataset("proj")', "", "# Command was run by someone at 2026-01-02 03:04:05", "# MCView version: 0.3.0")
    writeLines(command, command_file_path(project))
    check <- function(path, has_data) {
        expect_identical(readLines(fs::path(path, "cache/ds/mat.tsv")), "a")
        expect_false(fs::link_exists(source_metacells_file_path(path)))
        expect_identical(file.exists(source_metacells_file_path(path)), has_data)
        expect_identical(
            readLines(command_file_path(path)),
            c("library(MCView)", "", 'import_dataset("proj")', "", "# Command was run at 2026-01-02 03:04:05", "# MCView version: 0.3.0")
        )
    }
    for (has_data in c(TRUE, FALSE)) { # FALSE: a broken link
        if (!has_data) fs::file_delete(fs::path(dir, "source.h5ad"))
        out <- fs::path(dir, paste0("out", has_data))
        fs::dir_create(out)
        suppressMessages(create_bundle(project, path = out, name = "b"))
        check(fs::path(out, "b"), has_data)
        download_project(fs::path(out, "p.zip"), project)
        zip::unzip(fs::path(out, "p.zip"), exdir = out)
        check(fs::path(out, "proj"), has_data)
    }
    expect_identical(readLines(command_file_path(project)), command) # the project itself doesn't change
})
