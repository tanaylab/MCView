# (local_toy_app() is in test-8_reactive.R, which testthat doesn't load here)
local_newcomer_app <- function(metadata = NULL, env = parent.frame()) {
    set.seed(60427)
    mat <- matrix(rpois(60 * 30, 20), 60, 30, dimnames = list(paste0("g", 1:60), paste0("mc", 1:30)))
    toy <- list2env(list(
        mc_mat = mat, mc_sum = colSums(mat),
        metacell_types = tibble(
            metacell = colnames(mat), cell_type = rep(c("B", "NK", "T"), each = 10),
            top1_gene = "g1", top2_gene = "g2", top1_lfp = 1, top2_lfp = 1
        ),
        cell_type_colors = tibble(cell_type = c("T", "NK", "B"), color = c("#FF0000", "#00FF00", "#0000FF"), order = 1:3),
        gene_modules = tibble(gene = paste0("g", 1:4), module = c("m1", "m1", "m2", "m2")),
        gg_mc_top_cor = tibble(gene1 = "g1", gene2 = "g2", cor = 1, type = "pos"),
        metadata = metadata
    ))
    new <- list(mc_data = list(toy = toy), egc_epsilon = 1e-5, project = tempdir(), config = list(tabs = c("Genes")), default_gene1 = "g1", default_gene2 = "g2", expr_breaks = 10^(-5:0))
    # default_gene1 and 2 are removed and not restored: reading them computes them from the project of a
    # previous test file, which was deleted (see init_defs())
    keep <- setdiff(names(new), c("default_gene1", "default_gene2"))
    existed <- keep[purrr::map_lgl(keep, exists, envir = globalenv(), inherits = FALSE)]
    prev <- mget(existed, envir = globalenv())
    withr::defer(
        {
            purrr::iwalk(prev, ~ assign(.y, .x, envir = globalenv()))
            rm(list = setdiff(names(new), existed), envir = globalenv())
        },
        envir = env
    )
    purrr::iwalk(new, ~ assign(.y, .x, envir = globalenv()))
    withr::local_options(list(shiny.testmode = NULL), .local_envir = env)

    list(
        dataset = reactiveVal("toy"),
        metacell_types = reactiveVal(get_metacell_types_data("toy")),
        cell_type_colors = reactiveVal(get_cell_type_data("toy")),
        gene_modules = reactiveVal(toy$gene_modules %>% mutate(module = factor(module))),
        globals = reactiveValues(clipboard = character(0), plotly_scale = 1, plotly_format = "svg")
    )
}

test_that("Manifold: 'Add genes' and 'Recompute' without genes show a message", {
    app <- local_newcomer_app()
    msgs <- character(0)
    local_mocked_bindings(showNotification = function(ui, ...) msgs <<- c(msgs, ui))
    testServer(mod_manifold_server, args = c(list(id = "manifold"), app), {
        session$setInputs(add_genes = 1)
        session$setInputs(recompute = 1)
        expect_length(globals$anchor_genes, 0)
        session$setInputs(genes_to_add = c("g5", "g1"), add_genes = 2)
        expect_equal(unname(globals$anchor_genes), c("g1", "g5"))
    })
    expect_match(msgs[1], "Select the genes")
    expect_match(msgs[2], "Add anchor genes")
    expect_length(msgs, 2)
})

test_that("the buttons of the correlated genes also work when the axis doesn't show a gene", {
    app <- local_newcomer_app()
    genes <- types <- character(0)
    local_mocked_bindings(update_gene_select = function(session, inputId, dataset, selected = NULL, ...) genes <<- c(genes, setNames(selected, inputId)))
    local_mocked_bindings(updatePrettyRadioButtons = function(session, inputId, ..., selected) types <<- c(types, setNames(selected, inputId)), .package = "shinyWidgets")
    testServer(mod_gene_mc_server, args = c(list(id = "gene_mc"), app), {
        session$setInputs(x_axis_type = "Gene", color_by_type = "Metadata", color_proj = "Scatter Axis", selected_top_x_axis = "g7")
        # the color shows metadata: its type changes first, and then its gene is the chosen one
        session$setInputs(select_top_cor_x_axis_color = 1)
        expect_equal(types, c(color_by_type = "Gene"))
        session$setInputs(color_by_type = "Gene")
        expect_equal(tail(genes, 1), c(color_by_var = "g7"))
        # only once: later changes of the type start from the default gene
        session$setInputs(color_by_type = "Metadata")
        session$setInputs(color_by_type = "Gene")
        expect_equal(tail(genes, 1), c(color_by_var = "g1"))
        session$setInputs(select_top_cor_x_axis_proj2d = 1)
        expect_equal(tail(types, 1), c(color_proj = "Gene"))
    })
})

# the message shown instead of an output ("" for an output that waits for an input)
validation_message <- function(expr) tryCatch(
    {
        force(expr)
        NA_character_
    },
    error = conditionMessage
)

test_that("the Cell types plot says why it is empty", {
    app <- local_newcomer_app()
    testServer(mod_cell_type_server, args = c(list(id = "cell_type"), app), {
        plot_message <- function(...) {
            session$setInputs(...)
            validation_message(output$cell_type_boxplot)
        }
        # nothing is said before the inputs are there
        expect_equal(plot_message(boxplot_axis_type = "Gene", boxplot_axis_var = "g1", x_axis_type = "cell_types", facet_by = "none", plot_type = "boxplot"), "")
        expect_equal(plot_message(boxplot_cell_types = c("B", "T")), NA_character_)
        expect_match(plot_message(boxplot_cell_types = NULL), "Select at least one cell type")
        expect_match(plot_message(boxplot_cell_types = "B", boxplot_axis_type = "Metadata"), "This dataset has no metadata")
        expect_match(plot_message(boxplot_axis_type = "Gene", x_axis_type = "metadata"), "no categorical metadata")
        expect_match(plot_message(x_axis_type = "cell_types", facet_by = "metadata"), "categorical metadata to facet by")
    })
})

test_that("categorical metadata fields of the Cell types plot", {
    local_newcomer_app(metadata = tibble(metacell = paste0("mc", 1:30), age = 1:30, ok = TRUE, batch = rep(c("a", "b"), 15)))
    expect_equal(cell_type_plot_categories("toy"), "batch")
    expect_silent(validate_axis_has_choices("Metadata", "X axis", "age", NULL))
    expect_silent(validate_axis_has_choices("Gene", "X axis", NULL, NULL))
    expect_error(validate_axis_has_choices("Gene module", "X axis", NULL, NULL), "no gene modules")
})

test_that("Genes: an empty selection of cell types is not applied", {
    app <- local_newcomer_app()
    msgs <- character(0)
    local_mocked_bindings(showNotification = function(ui, ...) msgs <<- c(msgs, ui))
    testServer(mod_gene_mc_server, args = c(list(id = "gene_mc"), app), {
        session$setInputs(selected_cell_types = "B", apply_cell_types = 1)
        session$setInputs(selected_cell_types = NULL, apply_cell_types = 2)
        expect_equal(selected_cell_types(), "B")
        session$setInputs(filter_by_clipboard_scatter = TRUE)
    })
    expect_match(msgs[2], "Select at least one cell type")
    expect_match(msgs[3], "clipboard is empty")
})

test_that("a gene is not in the list of its own correlated genes, also with some of the cell types", {
    local_newcomer_app()
    cors <- get_top_cor_gene("toy", "g3", type = "both", metacell_filter = paste0("mc", 1:20))
    expect_gt(length(cors), 10)
    expect_false("g3" %in% cors)
})

test_that("correlated genes are listed also when the dataset has no stored correlations", {
    app <- local_newcomer_app()
    mc_data$toy$gg_mc_top_cor <- NULL
    testServer(mod_gene_mc_server, args = c(list(id = "gene_mc"), app), {
        session$setInputs(show_correlations = TRUE, x_axis_type = "Gene", x_axis_var = "g3")
        expect_match(as.character(output$top_correlated_select_x_axis$html), "Top correlated to g3")
    })
})

test_that("the help buttons of the boxes open their help", {
    ns <- NS("tab")
    expect_match(as.character(title_with_help("Genes", ns, "gene_gene")), "tab-help_gene_gene", fixed = TRUE)
    expect_equal(title_with_help("Other", ns, "no_help"), "Other")

    app <- local_newcomer_app()
    ui <- as.character(mod_qc_ui("qc"))
    ids <- unique(regmatches(ui, gregexpr("(?<=qc-help_)[a-z_]+", ui, perl = TRUE))[[1]])
    expect_length(ids, 7)
    titles <- character(0)
    local_mocked_bindings(showModal = function(ui, ...) titles <<- c(titles, as.character(ui)))
    testServer(mod_qc_server, args = c(list(id = "qc"), app), {
        for (id in ids) do.call(session$setInputs, setNames(list(1), paste0("help_", id)))
    })
    expect_length(titles, 7)
})

test_that("QC plots of measurements that the dataset doesn't have show a message", {
    app <- local_newcomer_app()
    mc_data$toy$mc_qc_metadata <- tibble(metacell = paste0("mc", 1:30), umis = 1:30)
    testServer(mod_qc_server, args = c(list(id = "qc"), app), {
        session$setInputs(plot_qc_umis_type = "Density", plot_qc_std_type = "Density")
        expect_equal(validation_message(output$plot_qc_umis), NA_character_)
        expect_match(validation_message(output$plot_qc_std), "don't include this measurement")
        expect_match(validation_message(output$plot_zero_fold), "don't include this measurement")
    })
})

test_that("the About tab describes the dataset", {
    types <- tibble(metacell = 1:2000, cell_type = rep(c("B", "T", NA, "(Missing)"), 500))
    local_newcomer_app()
    expect_equal(about_dataset_summary("toy", types), "toy: 2,000 metacells, of 2 cell types")
    mc_data$toy$qc_stats <- list(n_cells = 150000)
    expect_equal(about_dataset_summary("toy", types[1, ]), "toy: 150,000 cells in 1 metacells, of 1 cell type")
})

test_that("an about.Rmd that was not edited is replaced by the current default, and an edited one is kept", {
    project <- withr::local_tempdir()
    fs::dir_create(project, "config")
    fn <- as.character(fs::path(project, "config", "about.Rmd"))
    default <- app_sys("default-config", "about.Rmd")
    expect_equal(project_about_file(project), default)
    writeLines("# My dataset", fn)
    expect_equal(as.character(project_about_file(project)), fn)
    local_mocked_bindings(previous_default_about = unname(tools::md5sum(fn)))
    expect_equal(project_about_file(project), default)
})
