# Extracted from test-6_bundle.R:29

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "MCView", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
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

# test -------------------------------------------------------------------------
MCView::create_bundle(project = project_dir, path = bundle_dir, name = "PBMC_sc", self_contained = TRUE)
