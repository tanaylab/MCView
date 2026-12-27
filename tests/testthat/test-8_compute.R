# Diff. expression, heatmaps, gene correlations and marker selection on a toy dataset in the global mc_data:
# 40 metacells of 4 cell types, with 15 genes high in each cell type
toy_data <- function(n_genes = 200) {
    set.seed(60427)
    metacells <- paste0("M", 1:40)
    types <- rep(c("A", "B", "C", "D"), 10)
    rates <- matrix(stats::rexp(n_genes * 4, 1 / 20) + 5, n_genes, 4, dimnames = list(NULL, c("A", "B", "C", "D")))
    for (i in 1:4) {
        rates[(i - 1) * 15 + 1:15, i] <- rates[(i - 1) * 15 + 1:15, i] * 20
    }
    mat <- matrix(as.double(stats::rpois(n_genes * 40, rates[, types])), n_genes, 40, dimnames = list(paste0("g", 1:n_genes), metacells))
    list(
        mc_mat = mat,
        mc_sum = colSums(mat),
        metacell_types = tibble(metacell = metacells, cell_type = types),
        cell_type_colors = tibble(cell_type = c("A", "B", "C", "D"), color = c("red", "green", "blue", "orange")),
        # not in the order of the metacells
        metadata = tibble(metacell = rev(metacells), score = 40:1 + 0.5, kind = rep(c("x", "y"), each = 20)),
        lateral_genes = character(0),
        noisy_genes = character(0)
    )
}

local_toy_dataset <- function(data, env = parent.frame()) {
    prev <- mget(c("mc_data", "egc_epsilon", "config", "cache_dir"), envir = globalenv(), ifnotfound = list(NULL))
    withr::defer(purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv())), envir = env)
    assign("mc_data", list(toy = list2env(data)), envir = globalenv())
    assign("egc_epsilon", 1e-5, envir = globalenv())
    assign("config", list(original_tabs = character(0), light_version = FALSE), envir = globalenv())
    prev_cache <- shiny::getShinyOption("cache")
    shiny::shinyOptions(cache = cachem::cache_mem())
    withr::defer(shiny::shinyOptions(cache = prev_cache), envir = env)
}

# log2 enrichment over the median of the metacells
toy_lfp <- function(data, metacells = colnames(data$mc_mat)) {
    egc <- t(t(data$mc_mat[, metacells]) / data$mc_sum[metacells]) + 1e-5
    log2(egc / apply(egc, 1, stats::median))
}

toy_heatmap_server <- function(data, markers, code, mode = "Markers", metacell_types = data$metacell_types, clipboard = NULL) {
    testServer(
        heatmap_reactives,
        args = list(
            id = "heatmap", dataset = reactive("toy"), metacell_types = reactive(metacell_types), gene_modules = reactive(NULL),
            cell_type_colors = reactive(data$cell_type_colors), globals = reactiveValues(clipboard = clipboard),
            markers = markers, lfp_range = reactiveVal(), mode = mode
        ),
        {{ code }}
    )
}

test_that("diff. expression p-values are relative to all the UMIs", {
    mat <- cbind(a = c(800, rep(50, 999)), b = rep(50, 1000))
    rownames(mat) <- paste0("g", 1:1000)
    df <- calc_diff_expr(mat, t(t(mat) / colSums(mat)) + 1e-5, c("a", "b"))
    expected <- stats::chisq.test(matrix(c(800, 50, sum(mat[, "a"]), sum(mat[, "b"])), 2))$p.value
    expect_lt(expected, 1e-100)
    expect_equal(df$pval[df$gene == "g1"], expected)
    expect_equal(as.character(df$col[df$gene == "g1"]), "darkred")
})

test_that("the significant genes are emptied when there is no comparison", {
    comparison <- reactiveVal(NULL)
    globals <- reactiveValues()
    server <- function(id) {
        moduleServer(id, function(input, output, session) {
            df <- reactive({
                validate(need(comparison(), "choose groups"))
                comparison()
            })
            diff_expr_auto_update_globals(df, globals, input, reactiveVal("toy"))
        })
    }
    testServer(server, {
        session$flushReact()
        expect_null(globals$significant_genes) # nothing was compared yet
        comparison(tibble(gene = c("g1", "g2"), diff = c(2, 0), col = c("darkred", "gray")))
        session$flushReact()
        expect_equal(globals$significant_genes, "g1")
        comparison(NULL)
        session$flushReact()
        expect_equal(globals$significant_genes, character(0))
    })
})

test_that("top folds of sparse fold matrices are those of the dense matrix", {
    set.seed(60427)
    dense <- matrix(stats::rnorm(50 * 20, sd = 3) * stats::rbinom(50 * 20, 1, 0.3), 50, 20, dimnames = list(paste0("g", 1:50), paste0("M", 1:20)))
    expected <- select_top_fold_genes_per_metacell(dense, genes_per_metacell = 5)
    for (class in c("CsparseMatrix", "RsparseMatrix")) {
        expect_identical(select_top_fold_genes_per_metacell(methods::as(dense, class), genes_per_metacell = 5), expected)
    }
})

test_that("select_top_fold_genes doesn't depend on the size of its blocks", {
    mat <- toy_data()$mc_mat
    legc <- log2(t(t(mat) / colSums(mat)) + 1e-5)
    fold <- apply(abs(legc - apply(legc, 1, stats::median)), 1, max)
    expected <- names(sort(fold[apply(legc, 1, max) >= -13 & fold >= 3], decreasing = TRUE))
    expect_gt(length(expected), 20)
    top <- select_top_fold_genes(mat, 1000)
    top_few <- select_top_fold_genes(mat, 10)
    expect_equal(top, expected)
    local_mocked_bindings(marker_block_size = function(n_cols) 7)
    expect_identical(select_top_fold_genes(mat, 1000), top)
    expect_identical(select_top_fold_genes(mat, 10), top_few)
})

test_that("Local enrichment is relative to the metacells of the clipboard and categorical filters", {
    data <- toy_data()
    local_toy_dataset(data)
    shown <- rownames(data$mc_mat)[1:60]
    a <- data$metacell_types$metacell[data$metacell_types$cell_type == "A"]
    x <- data$metadata$metacell[data$metadata$kind == "x"]
    params <- list(selected_cell_types = c("A", "B", "C", "D"), force_cell_type = TRUE)
    toy_heatmap_server(data, reactiveVal(shown), clipboard = a, code = {
        session$setInputs(max_gene_num = 60, lfp_range = c(-3, 3), mat_value = "Local", filter_by_clipboard = TRUE)
        check <- function(metacells, lfp) {
            expect_setequal(colnames(mat()), metacells)
            expect_equal(mat()[shown, metacells], lfp[shown, metacells])
        }
        check(a, toy_lfp(data, a))

        categorical <- c(params, list(enable_categorical_filter = TRUE, categorical_filter_field = "kind", categorical_filter_values = "x"))
        applied_params(categorical)
        session$flushReact()
        check(intersect(a, x), toy_lfp(data, intersect(a, x)))
        session$setInputs(filter_by_clipboard = FALSE)
        check(x, toy_lfp(data, x))
        metacell_filter(a[4:8])
        session$flushReact()
        check(intersect(a[4:8], x), toy_lfp(data, intersect(a[4:8], x)))

        metacell_filter(NULL)
        session$setInputs(mat_value = "Global")
        check(x, toy_lfp(data))
    })
})

test_that("\"Order by\" of a heatmap waits for \"Update Heatmap\"", {
    data <- toy_data()
    local_toy_dataset(data)
    toy_heatmap_server(data, reactiveVal(rownames(data$mc_mat)[1:60]), {
        session$setInputs(max_gene_num = 60, lfp_range = c(-3, 3), filter_by_clipboard = FALSE, force_cell_type = FALSE)
        before <- colnames(mat())
        session$setInputs(metadata_order_var = "score")
        expect_identical(colnames(mat()), before)
        session$setInputs(selected_cell_types = c("A", "B", "C", "D"), apply_heatmap_changes = 1)
        expect_identical(colnames(mat()), data$metadata$metacell[order(data$metadata$score)])
    })
})

test_that("the downloaded matrix has the metadata of its metacells", {
    data <- toy_data()
    local_toy_dataset(data)
    toy_heatmap_server(data, reactiveVal(rownames(data$mc_mat)[1:60]), {
        session$setInputs(max_gene_num = 60, lfp_range = c(-3, 3), filter_by_clipboard = FALSE, include_metadata = TRUE)
        check <- function(n_metacells, fields) {
            m <- data.table::fread(output$download_matrix, header = TRUE) %>%
                as.data.frame() %>%
                column_to_rownames("gene")
            expect_equal(dim(m), c(60 + 1 + length(fields), n_metacells))
            expect_equal(unlist(m["Cell type", ]), deframe(data$metacell_types)[colnames(m)])
            for (field in fields) {
                expect_equal(trimws(unlist(m[field, ], use.names = FALSE)), as.character(data$metadata[[field]][match(colnames(m), data$metadata$metacell)]))
            }
        }
        params <- applied_params()
        params$selected_md <- c("score", "kind")
        applied_params(params)
        session$flushReact()
        check(40, c("score", "kind"))
        metacell_filter(paste0("M", 3:9))
        session$flushReact()
        check(7, c("score", "kind"))
        params$selected_md <- NULL
        applied_params(params)
        session$flushReact()
        check(7, character(0))
    })
})

test_that("\"Update genes\" takes only genes with a fold", {
    data <- toy_data()
    local_toy_dataset(data)
    a <- data$metacell_types$metacell[data$metacell_types$cell_type == "A"]
    b <- setdiff(data$metacell_types$metacell, a)
    # g199 and g200 make up metacells with too few markers
    data$marker_genes <- tibble(metacell = rep(c(a, b), each = 2), gene = c(rep(c("g1", "g199"), 10), rep(c("g20", "g200"), 30)), rank = rep(1:2, 40), fp = rep(c(5, NA), 40))
    local_toy_dataset(data)
    markers <- reactiveVal(rownames(data$mc_mat)[1:60])
    toy_heatmap_server(data, markers, {
        session$setInputs(max_gene_num = 100, lfp_range = c(-3, 3), filter_by_clipboard = FALSE, mat_value = "Global", use_markers = TRUE)
        session$setInputs(update_genes = 1)
        expect_equal(markers(), c("g1", "g20"))
        session$setInputs(selected_cell_types = "A")
        session$setInputs(update_genes = 2)
        expect_equal(markers(), "g1")
    })
})

test_that("\"Update genes\" with Local doesn't change the markers of the fold heatmaps", {
    data <- toy_data()
    folds <- matrix(0, 200, 12, dimnames = list(rownames(data$mc_mat), paste0("cell", 1:12)))
    folds[101:130, ] <- stats::rexp(30 * 12)
    data$deviant_fold_mat <- folds
    data$marker_genes_deviant_fold <- tibble(gene = paste0("g", 101:120), fp = 20:1)
    local_toy_dataset(data)
    markers <- reactiveVal(paste0("g", 101:110))
    toy_heatmap_server(data, markers,
        {
            session$setInputs(max_gene_num = 100, lfp_range = c(-3, 3), filter_by_clipboard = FALSE, mat_value = "Local", use_markers = FALSE)
            session$setInputs(update_genes = 1)
            expect_false(session$isClosed())
            expect_setequal(markers(), paste0("g", 101:120))
        },
        mode = "Outliers", metacell_types = tibble(metacell = colnames(folds), cell_type = rep(c("A", "B"), 6))
    )
})

test_that("cell types are ordered by a field with missing values", {
    data <- toy_data()
    data$metadata <- tibble(metacell = data$metacell_types$metacell, score = match(data$metacell_types$cell_type, c("D", "B", "A", "C")))
    data$metadata$score[4] <- NA # of cell type D
    local_toy_dataset(data)
    m <- get_marker_matrix("toy", rownames(data$mc_mat)[1:60], NULL, data$metacell_types, data$cell_type_colors, cell_type_metadata_order = "score")
    expect_equal(unique(deframe(data$metacell_types)[colnames(m)]), c("D", "B", "A", "C"), ignore_attr = TRUE)
})

test_that("heatmaps that can't be clustered are drawn", {
    data <- toy_data()
    folds <- matrix(0, 200, 40, dimnames = dimnames(data$mc_mat))
    folds[1:5, "M7"] <- 1:5 # the only metacell with more than one fold
    folds[6, ] <- 1
    data$inner_fold_mat <- folds
    data$deviant_fold_mat <- matrix(stats::rexp(200 * 12), 200, 12, dimnames = list(rownames(folds), paste0("cell", 1:12)))
    local_toy_dataset(data)
    types <- deframe(data$metacell_types)

    # a single gene keeps the cell types together
    m <- get_marker_matrix("toy", "g1", NULL, data$metacell_types, data$cell_type_colors)
    expect_length(rle(unname(types[colnames(m)]))$lengths, 4)

    for (force in c(TRUE, FALSE)) {
        m <- get_marker_matrix("toy", paste0("g", 1:6), NULL, data$metacell_types, data$cell_type_colors, force_cell_type = force, mode = "Inner")
        expect_setequal(colnames(m), colnames(folds))
    }

    # the columns of the Outliers heatmap are cells, which have no metadata
    cell_types <- tibble(metacell = paste0("cell", 1:12), cell_type = rep(c("A", "B"), 6))
    m <- get_marker_matrix("toy", rownames(folds), NULL, cell_types, data$cell_type_colors, force_cell_type = FALSE, mode = "Outliers", metadata_order = "score")
    expect_setequal(colnames(m), cell_types$metacell)
})

test_that("a metacell without UMIs doesn't stop the heatmap", {
    data <- toy_data()
    genes <- rownames(data$mc_mat)[1:60]
    others <- setdiff(colnames(data$mc_mat), "M5")
    data$mc_mat[, "M5"] <- 0
    data$mc_sum["M5"] <- 0
    local_toy_dataset(data)
    for (force in c(TRUE, FALSE)) {
        m <- get_marker_matrix("toy", genes, NULL, data$metacell_types, data$cell_type_colors, force_cell_type = force)
        expect_setequal(colnames(m), c(others, "M5"))
        expect_equal(m[genes, others], toy_lfp(data, others)[genes, ])
    }
})

test_that("the correlation heatmap uses the chosen metacells and masks low correlations", {
    skip_if_not_installed("ComplexHeatmap")
    data <- toy_data()
    local_toy_dataset(data)
    genes <- paste0("g", 1:6)
    metacells <- data$metacell_types$metacell[data$metacell_types$cell_type %in% c("A", "B")]
    cors <- expand.grid(input_gene = genes[1:2], gene2 = genes[3:6], stringsAsFactors = FALSE) %>% mutate(cor = 0.5)
    plot <- function(...) plot_correlation_heatmap(cors, genes[1:2], "toy", ...)
    ht <- plot(metacells = metacells)
    egc <- t(data$mc_mat[genes, metacells]) / data$mc_sum[metacells]
    expect_equal(ht@matrix[genes, genes], stats::cor(egc))

    colors <- function(ht, x) substr(ht@matrix_color_mapping@col_fun(x), 1, 7)
    expect_true(all(colors(ht, c(-0.2, 0.2)) != "#FFFFFF"))
    masked <- plot(metacells = metacells, mask_low_correlations = TRUE)
    expect_equal(masked@matrix, ht@matrix)
    expect_equal(colors(masked, c(-0.29, 0, 0.29)), rep("#FFFFFF", 3))
    high <- c(-0.9, -0.4, 0.4, 0.9)
    expect_lte(max(abs(grDevices::col2rgb(colors(masked, high)) - grDevices::col2rgb(colors(ht, high)))), 1) # rounding
})

test_that("the gene correlation export describes the calculation", {
    data <- toy_data()
    local_toy_dataset(data)
    testServer(
        mod_gene_correlation_server,
        args = list(
            dataset = reactive("toy"), metacell_types = reactive(data$metacell_types), cell_type_colors = reactive(data$cell_type_colors),
            gene_modules = reactive(NULL), globals = reactiveValues()
        ),
        {
            session$setInputs(
                gene_list = "g1 g20", correlation_mode = "individual", analysis_type = "find_genes", n_correlations = 10,
                cor_threshold = 0, correlation_direction = "both", enable_cell_type_filter = TRUE, selected_cell_types = NULL
            )
            session$setInputs(calculate_correlations = 1)
            expect_null(correlation_results()) # no cell type is chosen

            session$setInputs(selected_cell_types = c("A", "B"))
            session$setInputs(calculate_correlations = 2)
            expect_setequal(correlation_results()$input_gene, c("g1", "g20"))
            expect_setequal(calculation()$metacells, data$metacell_types$metacell[data$metacell_types$cell_type %in% c("A", "B")])

            session$setInputs(gene_list = "g30", correlation_mode = "module", cor_threshold = 0.5, selected_cell_types = "D")
            header <- grep("^#", readLines(output$download_correlations), value = TRUE)
            expect_true(all(c("# Mode: individual", "# Input genes: g1, g20", "# Threshold: 0", "# Cell types: A, B") %in% header))
        }
    )
})

test_that("a gene module without genes shows a message", {
    data <- toy_data()
    data$gene_modules <- tibble(gene = c("g1", "g2"), module = factor("m1", levels = c("m1", "empty")))
    local_toy_dataset(data)
    expect_equal(get_gene_module_egc("m1", "toy"), colSums(data$mc_mat[1:2, ]) / data$mc_sum)
    expect_error(get_gene_module_egc("empty", "toy"), "has no genes", class = "shiny.silent.error")
})
