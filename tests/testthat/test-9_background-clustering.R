# Run the timers and the observers that shiny runs in an app, until done() or 60 seconds
run_until <- function(done) {
    end <- Sys.time() + 60
    while (!done() && Sys.time() < end) {
        shiny:::timerCallbacks$executeElapsed()
        shiny:::flushReact()
        Sys.sleep(0.05)
    }
    expect_true(done())
}

no_jobs <- function() length(clustering_jobs$running) == 0

# Cluster any number of metacells in the background, with an app cache as run_app() sets it
local_background_clustering <- function(env = parent.frame()) {
    skip_if_not_installed("processx")
    testthat::local_mocked_bindings(background_clustering_min_metacells = 3, .env = env)
    withr::local_envvar(MCVIEW_CLUSTERING_CACHE_DIR = NA, R_TESTS = "", .local_envir = env)
    prev <- shiny::getShinyOption("cache")
    shiny::shinyOptions(cache = without_running_clusterings(cachem::cache_mem()))
    withr::defer(
        {
            shiny::shinyOptions(cache = prev)
            for (job in clustering_jobs$running) job$process$kill()
            clustering_jobs$running <- list()
            clustering_jobs$waiting <- list()
            clustering_jobs$failed <- list()
        },
        envir = env
    )
}

toy_feat <- function(n = 30) {
    set.seed(60427)
    matrix(rnorm(10 * n), 10, n, dimnames = list(paste0("g", 1:10), paste0("m", 1:n)))
}

test_that("a clustering in the background is the one computed in place, and is computed once for all that wait", {
    local_background_clustering()
    feat <- toy_feat()
    called <- c(a = 0, b = 0)
    a <- function() called["a"] <<- called["a"] + 1
    b <- function() called["b"] <<- called["b"] + 1

    e <- expect_error(cluster_metacells(feat, "k", on_clustered = a), class = "clustering_running")
    expect_s3_class(e, "shiny.silent.error")
    expect_equal(e$n_metacells, 30)
    pid <- clustering_jobs$running$k$process$get_pid()
    expect_error(cluster_metacells(feat, "k", on_clustered = b), class = "clustering_running")
    expect_error(cluster_metacells(feat, "k", on_clustered = a), class = "clustering_running")
    expect_length(clustering_jobs$running, 1)
    expect_identical(clustering_jobs$running$k$process$get_pid(), pid)
    dir <- clustering_jobs$running$k$dir

    run_until(no_jobs)
    expect_equal(called, c(a = 1, b = 1))
    expect_false(dir.exists(dir))
    hc <- cluster_metacells(feat, "k", cached_dist = function() stop("clustered again"), on_clustered = a)
    expect_identical(hc, compute_clustering(feat))
})

test_that("a clustering by stored distances reads them in the background", {
    local_background_clustering()
    feat <- toy_feat()
    d <- tgs_dist(t(feat))
    file <- withr::local_tempfile(fileext = ".qs2")
    qs2::qs_save(d, file)
    cached_dist <- structure(function() stop("read in the app"), file = file)
    expect_error(cluster_metacells(feat[, -3], "k", cached_dist, on_clustered = identity), class = "clustering_running")
    run_until(no_jobs)
    expect_identical(cluster_metacells(feat[, -3], "k", cached_dist, on_clustered = identity)$merge, compute_clustering(feat[, -3], function() d)$merge)
})

test_that("only a few clusterings run at once, and those that wait are told when one ends", {
    local_background_clustering()
    feat <- toy_feat()
    again <- 0
    for (key in c("k1", "k2", "k3")) {
        expect_error(cluster_metacells(feat, key, on_clustered = function() again <<- again + 1), class = "clustering_running")
    }
    expect_named(clustering_jobs$running, c("k1", "k2"))
    run_until(function() again > 0)
    run_until(no_jobs)
    expect_error(cluster_metacells(feat, "k3", on_clustered = identity), class = "clustering_running")
    run_until(no_jobs)
    expect_s3_class(cluster_metacells(feat, "k3", on_clustered = identity), "hclust")
})

test_that("a clustering that fails in the background is computed in place, unless it was killed", {
    local_background_clustering()
    withr::local_options(cli.default_handler = function(...) NULL)
    feat <- toy_feat()
    expected <- compute_clustering(feat)
    again <- 0
    start <- function(...) expect_error(cluster_metacells(feat, "k", ..., on_clustered = function() again <<- again + 1), class = "clustering_running")

    start(structure(function() tgs_dist(t(feat)), file = "no_such_file.qs2"))
    run_until(no_jobs)
    expect_equal(again, 1)
    expect_identical(cluster_metacells(feat, "k", on_clustered = identity), expected)

    # hangs
    shiny::getShinyOption("cache")$reset()
    real_start <- start_clustering
    local({
        local_mocked_bindings(start_clustering = function(...) {
            job <- real_start(...)
            job$process$suspend()
            job$timeout <- Sys.time() + 0.5
            job
        })
        start()
    })
    process <- clustering_jobs$running$k$process
    run_until(no_jobs)
    expect_false(process$is_alive())
    expect_identical(cluster_metacells(feat, "k", on_clustered = identity), expected)

    # killed, e.g. out of memory: the app could be next
    skip_on_os("windows")
    shiny::getShinyOption("cache")$reset()
    local({
        local_mocked_bindings(start_clustering = function(...) {
            job <- real_start(...)
            while (!file.exists(job$output)) Sys.sleep(0.01)
            job$process$signal(9)
            unlink(job$output)
            file.create(job$output) # it may have been done
            job
        })
        start()
    })
    run_until(no_jobs)
    expect_error(cluster_metacells(feat, "k", on_clustered = identity), "out of memory", class = "clustering_killed")
    start() # another try

    # no process can be started
    local_mocked_bindings(start_clustering = function(...) stop("no process"))
    expect_identical(cluster_metacells(feat, "k2", on_clustered = identity), expected)
})

test_that("few metacells, and callers outside the app, are clustered in place", {
    local_background_clustering()
    feat <- toy_feat()
    expect_s3_class(cluster_metacells(feat, "k"), "hclust")
    local_mocked_bindings(background_clustering_min_metacells = 31)
    expect_s3_class(cluster_metacells(feat, "k2", on_clustered = identity), "hclust")
    expect_length(clustering_jobs$running, 0)
})

# Stop the background clusterings until resume_clusterings(), so that they don't end before the test looks
local_suspended_clusterings <- function(env = parent.frame()) {
    skip_on_os("windows")
    real_start <- start_clustering
    testthat::local_mocked_bindings(start_clustering = function(...) {
        job <- real_start(...)
        job$process$suspend()
        job
    }, .env = env)
}
resume_clusterings <- function() {
    for (job in clustering_jobs$running) job$process$resume()
}

# the reactives of the Markers heatmap of the toy dataset
toy_heatmap <- function(app, markers) {
    function(id) {
        heatmap_reactives(id, app$dataset, app$metacell_types, app$gene_modules, app$cell_type_colors, app$globals, markers, shiny::reactiveVal(c(-3, 3)), "Markers")
    }
}

test_that("a heatmap waits for its clustering, shows it, and follows the choice made meanwhile", {
    app <- local_toy_app()
    assign("config", list(light_version = FALSE), envir = globalenv()) # local_toy_app() restores it
    local_background_clustering()
    local_suspended_clusterings()
    withr::local_options(cli.default_handler = function(...) NULL)
    all_genes <- rownames(get_mc_data("toy", "mc_mat"))
    markers <- shiny::reactiveVal(all_genes[1:4])
    expected <- get_marker_matrix("toy", all_genes[1:4], NULL, isolate(app$metacell_types()), isolate(app$cell_type_colors()))
    testServer(toy_heatmap(app, markers), args = list(id = "h"), {
        shiny::shinyOptions(cache = without_running_clusterings(cachem::cache_mem())) # testServer() has its own cache
        session$flushReact()
        expect_error(mat(), class = "clustering_running")
        session$flushReact()
        expect_match(output$clustering_message, "Clustering .* metacells")
        resume_clusterings()
        run_until(no_jobs)
        session$flushReact()
        expect_setequal(colnames(mat()), colnames(expected))
        expect_identical(mat()[rownames(expected), colnames(expected)], expected)
        expect_equal(output$clustering_message, "")

        # another choice while the clustering of the first one runs
        markers(all_genes[5:8])
        session$flushReact()
        expect_error(mat(), class = "clustering_running")
        markers(all_genes[1:4])
        session$flushReact()
        expect_setequal(rownames(mat()), all_genes[1:4])
        resume_clusterings()
        run_until(no_jobs)
        session$flushReact()
        expect_setequal(rownames(mat()), all_genes[1:4])
        markers(all_genes[5:8])
        session$flushReact()
        expect_setequal(rownames(mat()), all_genes[5:8])
    })
})

test_that("a session that closed while its heatmap waited is left alone", {
    app <- local_toy_app()
    assign("config", list(light_version = FALSE), envir = globalenv()) # local_toy_app() restores it
    local_background_clustering()
    local_suspended_clusterings()
    withr::local_options(cli.default_handler = function(...) NULL)
    markers <- shiny::reactiveVal(rownames(get_mc_data("toy", "mc_mat"))[1:4])
    testServer(toy_heatmap(app, markers), args = list(id = "h"), {
        shiny::shinyOptions(cache = without_running_clusterings(cachem::cache_mem())) # testServer() has its own cache
        session$flushReact()
        expect_error(mat(), class = "clustering_running")
    })
    expect_length(clustering_jobs$running, 1)
    resume_clusterings()
    expect_no_error(run_until(no_jobs))
    expect_length(clustering_jobs$failed, 0)
})
