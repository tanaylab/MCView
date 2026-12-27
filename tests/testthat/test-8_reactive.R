# A toy dataset, as the app keeps it in memory: 60 genes, 30 metacells of the cell types B, NK and T
local_toy_app <- function(env = parent.frame()) {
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
        metadata = tibble(metacell = colnames(mat), score = unname(mat["g5", ]))
    ))
    new <- list(mc_data = list(toy = toy), egc_epsilon = 1e-5, project = tempdir(), config = list(tabs = c("Genes", "Annotate")), tab_defs = list())
    prev <- mget(names(new), envir = globalenv(), ifnotfound = list(NULL))
    existed <- names(new)[purrr::map_lgl(names(new), exists, envir = globalenv(), inherits = FALSE)]
    withr::defer(
        {
            purrr::iwalk(prev[existed], ~ assign(.y, .x, envir = globalenv()))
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

test_annotate <- function(app, expr) {
    expr <- rlang::enquo(expr)
    rlang::inject(testServer(mod_annotate_server, !!expr, args = c(list(id = "annotate"), app)))
}

no_type_without_color <- function(metacell_types, cell_type_colors) {
    expect_length(setdiff(metacell_types$cell_type, c(cell_type_colors$cell_type, "(Missing)")), 0)
    expect_identical(anyDuplicated(cell_type_colors$cell_type), 0L)
    expect_equal(cell_type_colors$order, seq_len(nrow(cell_type_colors)))
}

# the inputs of each change of the cell types table (its rows are T, NK, B)
annotation_edits <- list(
    rename = list(cell_type_table_rows_selected = 3, new_cell_type_name = "B cells", rename_cell_type_colors = 1),
    merge = list(cell_type_table_rows_selected = 2:3, new_merged_cell_type_name = "lymph", new_merged_cell_type_color = "#123456", merge_cell_types = 1),
    delete = list(cell_type_table_rows_selected = 2, delete_cell_type_colors = 1)
)

test_that("Reset of the metacell annotation restores its cell types", {
    purrr::iwalk(annotation_edits, function(edit, name) {
        app <- local_toy_app()
        test_annotate(app, {
            session$flushReact()
            do.call(session$setInputs, edit)
            session$setInputs(reset_metacell_types = 1)
            expect_identical(metacell_types()$cell_type, get_metacell_types_data("toy")$cell_type)
            no_type_without_color(metacell_types(), cell_type_colors())
            expect_true(all(c("B", "NK", "T") %in% selected_cell_types()))
            # with their stored colors
            expect_identical(cell_type_colors()$color[match(c("B", "NK", "T"), cell_type_colors()$cell_type)], c("#0000FF", "#00FF00", "#FF0000"))
            # and the other Reset then gives the stored table
            session$setInputs(reset_cell_type_colors = 1)
            expect_equal(cell_type_colors(), get_cell_type_data("toy"))
        })
    })
})

test_that("Reset of the cell type colors keeps the cell types that metacells have", {
    purrr::iwalk(annotation_edits, function(edit, name) {
        app <- local_toy_app()
        test_annotate(app, {
            session$flushReact()
            do.call(session$setInputs, edit)
            selected_cell_types(all_cell_types(cell_type_colors()))
            before <- metacell_types()$cell_type
            session$setInputs(reset_cell_type_colors = 1)
            expect_identical(metacell_types()$cell_type, before)
            no_type_without_color(metacell_types(), cell_type_colors())
            expect_identical(cell_type_colors()$cell_type[1:3], c("T", "NK", "B"))
            expect_true(all(cell_type_colors()$cell_type %in% selected_cell_types()))
            session$setInputs(reset_metacell_types = 1)
            no_type_without_color(metacell_types(), cell_type_colors())
        })
    })
})

test_that("Reset of the cell type colors keeps a new cell type and the shown cell types", {
    app <- local_toy_app()
    test_annotate(app, {
        session$flushReact()
        cell_type_colors(bind_rows(cell_type_colors(), tibble(cell_type = "new", color = "#111111", order = 4)))
        metacell_types(metacell_types() %>% mutate(cell_type = ifelse(metacell == "mc1", "new", cell_type)))
        selected_cell_types(c("new", "B"))
        session$setInputs(reset_cell_type_colors = 1)
        expect_identical(cell_type_colors()$color[cell_type_colors()$cell_type == "new"], "#111111")
        expect_setequal(selected_cell_types(), c("new", "B"))
    })
})

test_that("an exported annotation is loaded with the same order of cell types", {
    app <- local_toy_app()
    test_annotate(app, {
        session$flushReact()
        before <- cell_type_colors()
        session$setInputs(metacell_types_fn = list(datapath = output$metacell_types_download))
        expect_equal(as.data.frame(cell_type_colors()), as.data.frame(before))
    })
})

test_that("an annotation file can have several colors of a cell type, or no cell types", {
    app <- local_toy_app()
    file <- withr::local_tempfile(fileext = ".csv")
    test_annotate(app, {
        session$flushReact()
        df <- metacell_types() %>%
            select(metacell, cell_type) %>%
            mutate(color = "#AAAAAA")
        df$color[2] <- "#BBBBBB"
        fwrite(df, file)
        session$setInputs(metacell_types_fn = list(datapath = file))
        no_type_without_color(metacell_types(), cell_type_colors())
        expect_identical(cell_type_colors()$color, rep("#AAAAAA", 3))

        session$setInputs(cell_type_table_rows_selected = 1:3, delete_cell_type_colors = 1)
        session$setInputs(metacell_types_fn = list(datapath = output$metacell_types_download))
        expect_identical(nrow(cell_type_colors()), 0L)
        expect_true(all(metacell_types()$cell_type == "(Missing)"))
        # cell types can be added again
        session$setInputs(add_cell_type_modal = 1)
        session$setInputs(cell_type_table_rows_selected = NULL, new_cell_type_name = "X", new_cell_type_color = "#010203", add_cell_type = 1)
        expect_identical(cell_type_colors()$cell_type, "X")
    })
})

test_that("cell types can be moved after one was deleted", {
    app <- local_toy_app()
    test_annotate(app, {
        session$flushReact()
        session$setInputs(cell_type_table_rows_selected = 2, delete_cell_type_colors = 1)
        session$setInputs(cell_type_table_rows_selected = 2, move_cell_type_up = 1)
        expect_identical(cell_type_colors()$cell_type, c("B", "T"))
    })
})

test_that("a metacell is selected once also after its cell type changed", {
    app <- local_toy_app()
    test_annotate(app, {
        session$setInputs(add_to_selection = TRUE)
        globals$clipboard <- c("mc1", "mc2", "mc3")
        session$setInputs(paste_metacells = 1)
        do.call(session$setInputs, annotation_edits$rename)
        session$setInputs(paste_metacells = 2)
        expect_identical(nrow(selected_metacell_types()), 3L)
        expect_identical(unique(selected_metacell_types()$cell_type), "B cells")
    })
})

# as the browser sends a click: an event, which counts also when its value is the same
plotly_click <- function(session, source, id) {
    root <- session$rootScope()
    value <- as.character(jsonlite::toJSON(data.frame(customdata = id)))
    .subset2(root$input, "impl")$set(paste0("plotly_click-", source), value, force = TRUE)
    root$flushReact()
}

test_that("the same metacell can be clicked again after the selection was reset", {
    app <- local_toy_app()
    test_annotate(app, {
        session$flushReact()
        plotly_click(session, "proj_annot_plot", "mc1")
        expect_identical(selected_metacell_types()$metacell, "mc1")
        session$setInputs(reset_annotation = 1)
        expect_identical(nrow(selected_metacell_types()), 0L)
        plotly_click(session, "proj_annot_plot", "mc1")
        expect_identical(selected_metacell_types()$metacell, "mc1")
    })
})

test_that("moving a new gene to its own module keeps it", {
    app <- local_toy_app()
    genes <- reactiveVal()
    server <- function(id) {
        moduleServer(id, function(input, output, session) {
            mod_gene_module_controllers(session$ns, app$dataset, input, output, session, app$gene_modules, genes, reactiveVal(), reactiveVal(), app$globals)
        })
    }
    testServer(server, args = list(id = "gm"), {
        session$setInputs(selected_gene_module = "m1", genes_to_add = "g9", add_genes = 1)
        expect_identical(genes(), c("g9", "g1", "g2"))
        session$setInputs(genes_table_rows_selected = 1, selected_gene_module_move = "m1", move_genes = 1)
        expect_identical(genes(), c("g9", "g1", "g2"))
        session$setInputs(selected_gene_module_move = "m2", move_genes = 2)
        expect_identical(genes(), c("g1", "g2"))
        expect_identical(as.character(app$gene_modules()$module[app$gene_modules()$gene == "g9"]), "m2")
        # genes that the dataset doesn't have are not added
        session$setInputs(genes_to_add = "other_gene", add_genes = 2)
        expect_identical(genes(), c("g1", "g2"))
    })
})

test_that("the genes correlated with a module or metadata are of the selected cell types", {
    app <- local_toy_app()
    filters <- list()
    local_mocked_bindings(
        get_top_cor_gene = function(..., metacell_filter = NULL) {
            filters <<- c(filters, list(metacell_filter))
            c(a = "g3")
        },
        has_gg_mc_top_cor = function(...) TRUE
    )
    server <- function(input, output, session) {
        top_correlated_selector("var", "x", "type", input, output, session, app$dataset, identity, gene_modules = app$gene_modules, metacell_types = app$metacell_types, selected_cell_types = reactiveVal("NK"))
    }
    testServer(server, {
        session$setInputs(show_correlations = TRUE, type = "Gene", var = "g1")
        output$top_correlated_select_x
        session$setInputs(type = "Gene module", var = "m1")
        output$top_correlated_select_x
        session$setInputs(type = "Metadata", var = "score")
        output$top_correlated_select_x
    })
    expect_gte(length(filters), 3)
    expect_true(all(purrr::map_lgl(filters, identical, paste0("mc", 11:20))))
})

test_that("the scatter is drawn again when the clipboard filter changes", {
    server <- function(input, output, session) changed <- clipboard_changed_scatter_reactive(input, globals)
    globals <- reactiveValues(clipboard = c("mc1", "mc2"))
    environment(server) <- environment()
    testServer(server, {
        session$setInputs(color_by_type = "Metadata", color_by_var = "Clipboard", filter_by_clipboard_scatter = FALSE)
        off <- changed()
        session$setInputs(filter_by_clipboard_scatter = TRUE)
        expect_false(identical(changed(), off))
    })
})

test_that("a metacell click is ignored when the pickers have no metacells", {
    updated <- character(0)
    enabled <- FALSE
    server <- function(input, output, session) {
        plotly_click_observer("src", session, "metacell1", update_function = function(session, id, selected) updated <<- c(updated, selected), enabled = function() enabled)
    }
    testServer(server, {
        session$flushReact()
        plotly_click(session, "src", "mc1")
        expect_identical(updated, character(0))
        enabled <<- TRUE
        plotly_click(session, "src", "mc2")
        expect_identical(updated, "mc2")
    })
})

test_that("the metacell pickers have the colors of the current annotation", {
    app <- local_toy_app()
    server <- function(input, output, session) {
        colors <- metacell_colors_reactive(app$dataset, metacell_names_reactive(app$dataset), app$metacell_types, app$cell_type_colors)
    }
    testServer(server, {
        expect_identical(colors()[c(1, 11)], c("#0000FF", "#00FF00"))
        app$metacell_types(app$metacell_types() %>% mutate(cell_type = replace(cell_type, 1:2, c("NK", "(Missing)"))))
        expect_identical(colors()[1:3], c("#00FF00", "gray", "#0000FF"))
    })
})

test_that("a dataset switch keeps the plot download options", {
    app <- local_toy_app()
    mc_data$toy2 <<- mc_data$toy
    local_mocked_bindings(
        dataset_ls = function(...) c("toy", "toy2"),
        available_tabs = function(...) character(0)
    )
    testServer(app_server, {
        session$setInputs(dataset = "toy", plotly_format = "png", plotly_width = 1500, plotly_height = 1000, plotly_scale = 3)
        globals$clipboard <- "mc1"
        session$setInputs(dataset = "toy2")
        expect_identical(globals$plotly_format, "png")
        expect_identical(globals$plotly_width, 1500)
        expect_identical(globals$plotly_scale, 3)
        # the clipboard has metacells of the previous dataset
        expect_length(globals$clipboard, 0)
    })
})

test_that("a project is zipped without touching the files of another download", {
    project <- fs::path(withr::local_tempdir(), "proj")
    fs::dir_create(project, "cache", "ds")
    writeLines("a", fs::path(project, "app.R"))
    writeLines("b", fs::path(project, "cache", "ds", "b.tsv"))
    # where a copy of the project would be made
    other <- fs::path(tempdir(), project, "in_use")
    fs::dir_create(fs::path_dir(other))
    withr::defer(unlink(fs::path_dir(other), recursive = TRUE))
    writeLines("c", other)

    file <- withr::local_tempfile(fileext = ".zip")
    download_project(file, project)
    expect_true(fs::file_exists(other))
    out <- withr::local_tempdir()
    zip::unzip(file, exdir = out)
    expect_setequal(list.files(out, recursive = TRUE), c("proj/app.R", "proj/cache/ds/b.tsv"))
})

test_that("the menu has no tabs that the dataset has no data for", {
    app <- local_toy_app()
    local_mocked_bindings(available_tabs = function(dataset) if (dataset == "toy") c("Genes", "Annotate", "Samples") else c("Genes", "Annotate"))
    tabs <- c("Genes", "Samples")
    expect_identical(menu_tabs(tabs, "toy"), tabs)
    expect_identical(menu_tabs(tabs, "toy2"), "Genes")
    # tabs of the config are always shown
    config$tabs <<- c("Genes", "Samples")
    expect_identical(menu_tabs(tabs, "toy2"), tabs)
})

test_that("editing the cell types keeps their order when their file is not sorted by it", {
    app <- local_toy_app()
    mc_data$toy$cell_type_colors <- mc_data$toy$cell_type_colors %>% mutate(order = 3:1)
    app$cell_type_colors(get_cell_type_data("toy"))
    expect_identical(isolate(app$cell_type_colors())$cell_type, c("B", "NK", "T"))
    test_annotate(app, {
        session$flushReact()
        session$setInputs(cell_type_table_rows_selected = 2, delete_cell_type_colors = 1)
        expect_identical(cell_type_colors()$cell_type, c("B", "T"))
        session$setInputs(reset_metacell_types = 1)
        expect_identical((cell_type_colors() %>% arrange(order))$cell_type, c("B", "T", "NK"))
    })
})
