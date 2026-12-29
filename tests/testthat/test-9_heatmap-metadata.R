# Ordering the heatmaps by categorical metadata, and the metadata that they show at the start

# 40 metacells of 4 cell types, on 4 days
day_data <- function() {
    set.seed(60427)
    metacells <- paste0("M", 1:40)
    types <- rep(c("A", "B", "C", "D"), 10)
    rates <- matrix(stats::rexp(80 * 4, 1 / 20) + 5, 80, 4, dimnames = list(NULL, unique(types)))
    for (i in 1:4) {
        rates[(i - 1) * 15 + 1:15, i] <- rates[(i - 1) * 15 + 1:15, i] * 20
    }
    mat <- matrix(as.double(stats::rpois(80 * 40, rates[, types])), 80, 40, dimnames = list(paste0("g", 1:80), metacells))
    list(
        mc_mat = mat, mc_sum = colSums(mat),
        metacell_types = tibble(metacell = metacells, cell_type = types),
        cell_type_colors = tibble(cell_type = c("C", "A", "D", "B"), color = c("red", "green", "blue", "orange")),
        metadata = tibble(metacell = rev(metacells), score = 40:1 + 0.5, day = sample(rep(c("day 10", "day 2", "day 1", NA, ""), 8)), batch = rep("b", 40)),
        lateral_genes = character(0), noisy_genes = character(0)
    )
}

local_day_dataset <- function(data, options = list(), env = parent.frame()) {
    prev <- mget(c("mc_data", "egc_epsilon", "config", "cache_dir"), envir = globalenv(), ifnotfound = list(NULL))
    withr::defer(purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv())), envir = env)
    assign("mc_data", list(toy = list2env(data)), envir = globalenv())
    assign("egc_epsilon", 1e-5, envir = globalenv())
    assign("config", c(list(original_tabs = character(0), light_version = FALSE), options), envir = globalenv())
    prev_cache <- shiny::getShinyOption("cache")
    shiny::shinyOptions(cache = cachem::cache_mem())
    withr::defer(shiny::shinyOptions(cache = prev_cache), envir = env)
}

day_heatmap_server <- function(data, code, mode = "Markers") {
    testServer(heatmap_reactives, args = list(
        id = "heatmap", dataset = reactive("toy"), metacell_types = reactive(data$metacell_types), gene_modules = reactive(NULL),
        cell_type_colors = reactive(data$cell_type_colors), globals = reactiveValues(clipboard = NULL),
        markers = reactiveVal(rownames(data$mc_mat)[1:60]), lfp_range = reactiveVal(), mode = mode
    ), {{ code }})
}

day_of <- function(data, metacells) dplyr::na_if(data$metadata$day[match(metacells, data$metadata$metacell)], "")

test_that("categories are in the order of their colors, or in natural order", {
    data <- day_data()
    data$metadata <- tibble(metacell = paste0("M", 1:6), stage = c("E10.5", "E7.5", "E7.25", NA, "", "E7.5"), day = c("1", "10", "2", "3", "10", "1"))
    local_day_dataset(data)
    expect_equal(metadata_category_order("toy", "stage"), c("E7.25", "E7.5", "E10.5"))
    expect_equal(metadata_category_order("toy", "day"), c("1", "2", "3", "10"))

    # an order that was chosen, with a category that has no color and a color of no category
    data$metadata_colors <- list(day = c("3" = "red", "1" = "blue", "7" = "gray", "10" = "green"))
    local_day_dataset(data)
    expect_equal(metadata_category_order("toy", "day"), c("3", "1", "10", "2"))
    # the order of sort() is not one that was chosen
    data$metadata_colors <- list(day = c("1" = "red", "10" = "blue", "2" = "gray", "3" = "green"))
    local_day_dataset(data)
    expect_equal(metadata_category_order("toy", "day"), c("1", "2", "3", "10"))
})

test_that("the numbers after a point in the names of cell types are still numbers of their own", {
    expect_equal(natural_sort_cell_types(c("T 1.10", "T 1.9")), c("T 1.9", "T 1.10"))
})

test_that("metacells are ordered by a category, and by the clustering within it", {
    data <- day_data()
    local_day_dataset(data)
    days <- c("day 1", "day 2", "day 10", NA)
    types <- deframe(data$metacell_types)
    matrix_of <- function(...) withr::with_seed(1, get_marker_matrix("toy", paste0("g", 1:60), NULL, data$metacell_types, data$cell_type_colors, ...))

    clustered <- matrix_of(force_cell_type = FALSE)
    m <- matrix_of(force_cell_type = FALSE, metadata_order = "day")
    by_day <- match(day_of(data, colnames(clustered)), days)
    expect_identical(colnames(m), colnames(clustered)[order(by_day)])
    expect_identical(m[rownames(clustered), colnames(clustered)], clustered)

    # within the cell types, whose order doesn't change
    for (type_order in c("Hierarchical-Clustering", "Colors table", "score")) {
        clustered <- matrix_of(cell_type_metadata_order = type_order)
        m <- matrix_of(cell_type_metadata_order = type_order, metadata_order = "day")
        expect_identical(unname(types[colnames(m)]), unname(types[colnames(clustered)]))
        for (type in unique(types)) {
            metacells <- colnames(clustered)[types[colnames(clustered)] == type]
            expect_identical(colnames(m)[types[colnames(m)] == type], metacells[order(match(day_of(data, metacells), days))])
        }
    }

    # a field with a single category has nothing to order by
    expect_identical(matrix_of(metadata_order = "batch"), matrix_of())
})

test_that("a filter, a zoom and Local keep the order of the categories, and the field is shown", {
    data <- day_data()
    local_day_dataset(data)
    day_heatmap_server(data, {
        session$setInputs(max_gene_num = 60, lfp_range = c(-3, 3), filter_by_clipboard = FALSE)
        expect_length(shown_metadata(), 0)
        in_order <- function() !is.unsorted(match(day_of(data, colnames(mat())), c("day 1", "day 2", "day 10", NA)))
        choices <- list(force_cell_type = FALSE, metadata_order_var = "day", selected_cell_types = c("A", "B", "C", "D"))
        do.call(session$setInputs, choices)
        expect_length(shown_metadata(), 0) # until "Update Heatmap"
        session$setInputs(apply_heatmap_changes = 1)
        expect_true(in_order())
        expect_equal(ncol(mat()), 40)
        expect_equal(shown_metadata(), "day")

        session$setInputs(enable_categorical_filter = TRUE, categorical_filter_field = "day", categorical_filter_values = c("day 10", "day 2"), selected_md = c("score", "day"), apply_heatmap_changes = 2)
        expect_true(in_order())
        expect_equal(ncol(mat()), 16)
        expect_equal(shown_metadata(), c("score", "day"))

        metacell_filter(colnames(mat())[5:12])
        session$setInputs(mat_value = "Local")
        expect_true(in_order())
        expect_equal(ncol(mat()), 8)
    })
})

test_that("the order by a category waits for a clustering in the background", {
    data <- day_data()
    local_day_dataset(data)
    withr::local_envvar(MCVIEW_CLUSTERING_CACHE_DIR = NA)
    local_mocked_bindings(
        background_clustering_min_metacells = 3,
        cluster_in_background = function(...) stop(structure(class = c("clustering_running", "error", "condition"), list(message = "", call = NULL)))
    )
    expect_error(get_marker_matrix("toy", paste0("g", 1:60), NULL, data$metacell_types, data$cell_type_colors, force_cell_type = FALSE, metadata_order = "day", on_clustered = identity), class = "clustering_running")
})

test_that("the heatmaps start with the metadata of the config", {
    data <- day_data()
    start <- function(options, mode = "Markers") {
        local_day_dataset(data, options)
        default_heatmap_metadata("toy", mode)
    }
    option <- function(...) stats::setNames(list(...), heatmap_metadata_option)
    expect_null(start(list()))
    expect_equal(start(option("day")), "day")
    expect_equal(start(option(c("score", "day"))), c("score", "day"))
    expect_equal(start(option("day"), "Inner"), "day")
    expect_null(start(option("day"), "Outliers"))
    # the option of the dataset overrides the one of the project
    expect_equal(start(c(option("day"), list(datasets = list(toy = option("score"))))), "score")
    expect_null(start(c(option("day"), list(datasets = list(toy = option(list()))))))
    expect_equal(start(c(option("day"), list(datasets = list(other = option("score"))))), "day")

    expect_message(fields <- start(option(c("missing", "day"))), "missing")
    expect_equal(fields, "day")
    expect_no_message(start(option(c("missing", "day")))) # once per process
    expect_message(expect_null(start(option("nothing"))), "nothing")

    local_day_dataset(data, option("day"))
    day_heatmap_server(data, {
        session$flushReact()
        expect_equal(applied_params()$selected_md, "day")
        # before the selector is shown its value is the one of the heatmap, and then NULL is no field
        expect_equal(sidebar_params()$selected_md, "day")
        session$setInputs(selected_md = "day")
        session$setInputs(selected_md = NULL)
        expect_null(sidebar_params()$selected_md)
    })
})
