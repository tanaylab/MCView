# Extracted from test-2_import.R:184

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "MCView", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
MCView::create_project(project_dir)

# test -------------------------------------------------------------------------
fs::dir_copy(fs::path(project_dir, "cache", dataset_ls(project_dir)[1]), fs::path(project_dir, "cache", "PBMC163k_rm"))
