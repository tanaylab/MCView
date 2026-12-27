#' The application server-side
#'
#' @param input,output,session Internal parameters for {shiny}.
#'     DO NOT REMOVE.
#' @import shiny
#' @noRd
app_server <- function(input, output, session) {
    # listed once: dataset() is called many times, and the project can be on a slow file system
    datasets <- dataset_ls(project)
    if (length(datasets) > 1) {
        dataset <- reactive(input$dataset)
    } else {
        dataset <- function() datasets[1]
    }

    # The tabs that show genes need the expression matrix, which takes seconds to read for a large project. run_app()
    # doesn't read it when the default genes are stored: read it a few seconds after the first page is shown, unless
    # a tab already did (e.g. About, once it shows its 2D projection).
    if (is.null(config$selected_gene1) || is.null(config$selected_gene2)) {
        waited <- FALSE
        observe({
            if (waited) {
                get_mc_data(datasets[1], "mc_mat")
            } else {
                waited <<- TRUE
                invalidateLater(5000)
            }
        })
    }

    # the choices of the user that a dataset switch keeps
    globals <- reactiveValues(active_tabs = config$tabs, plotly_scale = 1, plotly_format = "svg")

    observe({
        globals$screen_width <- input$screen_width
        globals$screen_height <- input$screen_height
    })

    # Old browsers can't decompress plots (see plotly_to_json()). Such a session has its own cache of
    # uncompressed plots.
    observeEvent(input$no_plot_compression, {
        shinyOptions(mcview_compress_plots = FALSE, cache = cachem::cache_mem(max_size = 200e6))
    })

    observe({
        globals$clipboard <- character(0)
        globals$mc2d <- get_mc_data(dataset(), "mc2d")
        globals$anchor_genes <- get_mc_data(dataset(), "umap_anchors")
    })

    observe({
        globals$plotly_format <- input$plotly_format
        globals$plotly_width <- input$plotly_width
        globals$plotly_height <- input$plotly_height
        globals$plotly_scale <- input$plotly_scale
    })

    output$menu <- shinydashboard::renderMenu({
        # open on the About tab, and stay in the current tab when the menu is rendered again (another dataset or tabs):
        # without a selected item (e.g. no About tab) the first tab is opened
        current_tab <- isolate(input$tab_sidebar) %||% "about"
        items_list <- purrr::map(tab_defs[menu_tabs(globals$active_tabs, dataset())], ~ {
            shinydashboard::menuSubItem(.x$title, tabName = .x$module_name, icon = icon(.x$icon), selected = identical(.x$module_name, current_tab))
        })

        shinydashboard::sidebarMenu(
            id = "tab_sidebar",
            shinydashboard::menuItem("Tabs",
                tabname = "tabs",
                startExpanded = TRUE,
                items_list
            )
        )
    })

    observeEvent(input$update_tabs, {
        if (length(input$selected_tabs) == 0) {
            showNotification("Select at least one tab.", type = "warning")
        }
        req(input$selected_tabs)
        globals$active_tabs <- c(config$tabs, setdiff(input$selected_tabs, config$tabs))
        globals$active_tabs <- globals$active_tabs[globals$active_tabs %in% input$selected_tabs]
        globals$active_tabs <- order_tabs(globals$active_tabs)
    })

    observe({
        updateCheckboxGroupInput(
            inputId = "selected_tabs",
            selected = globals$active_tabs,
            choices = available_tabs(dataset())
        )
    })

    # annotation reactives
    metacell_types <- reactiveVal()
    cell_type_colors <- reactiveVal()
    gene_modules <- reactiveVal()

    # the annotation and gene modules of the session's other datasets, so that a dataset switch and back keeps
    # the user's changes
    dataset_edits <- list()
    shown_dataset <- NULL

    observe({
        if (!is.null(shown_dataset)) {
            dataset_edits[[shown_dataset]] <<- isolate(list(metacell_types = metacell_types(), cell_type_colors = cell_type_colors(), gene_modules = gene_modules()))
        }
        shown_dataset <<- dataset()
        edits <- dataset_edits[[dataset()]]
        if (!is.null(edits)) {
            metacell_types(edits$metacell_types)
            cell_type_colors(edits$cell_type_colors)
            gene_modules(edits$gene_modules)
            return()
        }

        initial_cell_type_colors <- get_cell_type_data(dataset())
        initial_metacell_types <- get_metacell_types_data(dataset())
        initial_gene_modules <- get_mc_data(dataset(), "gene_modules")

        if (!is.null(initial_gene_modules)) {
            initial_gene_modules <- initial_gene_modules %>%
                filter(gene %in% gene_names(dataset())) %>%
                mutate(gene = as.character(gene))
        }

        # remove metacell color column if exists
        initial_metacell_types$mc_col <- NULL

        # add cell type color from initial cell type annotation
        initial_metacell_types <- initial_metacell_types %>%
            left_join(initial_cell_type_colors %>% select(cell_type, mc_col = color), by = "cell_type")

        metacell_types(initial_metacell_types)
        cell_type_colors(initial_cell_type_colors)
        gene_modules(initial_gene_modules)
    })

    observe({
        req(gene_modules())
        if (!is.factor(gene_modules()$module)) {
            gene_modules(gene_modules() %>%
                mutate(module = factor(module)))
        }
    })

    # Load plotly.js (1.1 MB) while the first plot is computed: by default the browser loads it when the first plot
    # arrives. The first flush, before it, has the menu.
    session$onFlushed(function() {
        insertUI("body", "beforeEnd", htmltools::attachDependencies(tags$span(style = "display: none;"), plotly::plot_ly()$dependencies), immediate = TRUE, session = session)
    }, once = TRUE)

    unsaved_changes_reactives(dataset, session, metacell_types, cell_type_colors, gene_modules, globals)

    # start a tab's server once: when the tab is first opened, so tabs the user never visits don't compute
    # anything or send data to the browser, or when another tab needs its results (globals$load_tab, e.g. the
    # heatmaps' "Use DE genes" reads the Diff. Expression comparison)
    loaded_tabs <- character(0)
    load_tab <- function(tab_name) {
        if (tab_name %in% loaded_tabs) {
            return(invisible(NULL))
        }
        loaded_tabs <<- c(loaded_tabs, tab_name)
        func_name <- glue("mod_{tab_name}_server")
        if (exists(func_name)) {
            module <- get(func_name)
            # in the app's session, also when called from inside another module
            withReactiveDomain(session, module(tab_name, dataset = dataset, metacell_types = metacell_types, cell_type_colors = cell_type_colors, gene_modules = gene_modules, globals = globals))
        } else {
            warning(paste0("Tab ", tab_name, " not found"))
        }
    }

    globals$load_tab <- load_tab
    observeEvent(input$tab_sidebar, load_tab(input$tab_sidebar))

    clipboard_reactives(dataset, input, output, session, metacell_types, cell_type_colors, gene_modules, globals)

    download_modal_reactives(input, output, session, globals)
    download_data_modal_reactives(input, output, session, globals)

    if (!is.null(config$profile) && config$profile) {
        if (!requireNamespace("profvis", quietly = TRUE)) {
            stop("Please install profvis R package in order to use profiling")
        }
        callModule(profvis::profvis_server, "profiler")
        # Rprof(strftime(Sys.time(), "%Y-%m-%d-%H-%M-%S.Rprof"),
        #     interval = 0.01, line.profiling = TRUE,
        #     gc.profiling = FALSE, memory.profiling = FALSE
        # )

        # onStop(function() {
        #     Rprof(NULL)
        # })
    }
}

# The annotation and the gene modules live in the session: tell the browser when some were changed and not
# downloaded since, so that it asks before the page is refreshed or closed (see inst/app/www/unsaved_changes.js).
# globals$downloaded() marks one of them ("annotation", "cell_types" or "gene_modules") as downloaded.
unsaved_changes_reactives <- function(dataset, session, metacell_types, cell_type_colors, gene_modules, globals) {
    # the state of each part of each dataset when it was loaded or last downloaded
    saved <- list()
    unsaved <- list()
    current <- function() {
        gm <- gene_modules()
        list(
            annotation = as.character(metacell_types()$cell_type),
            cell_types = list(as.character(cell_type_colors()$cell_type), as.character(cell_type_colors()$color)),
            gene_modules = split(as.character(gm$gene), factor(as.character(gm$module), levels = as.character(levels(gm$module)))) %>% purrr::map(sort)
        )
    }
    update <- function(state) {
        changed <- purrr::map2_lgl(state, saved[[dataset()]], ~ !identical(.x, .y))
        unsaved[[dataset()]] <<- names(state)[changed]
        session$sendCustomMessage("mcview-unsaved", any(lengths(unsaved) > 0))
    }

    # the low priority: after the observers that set the annotation of a new dataset
    observe(priority = -1, {
        req(metacell_types(), cell_type_colors())
        # (as a factor: it is turned into one after it is loaded)
        req(is.null(gene_modules()) || is.factor(gene_modules()$module))
        state <- current()
        if (is.null(saved[[dataset()]])) {
            saved[[dataset()]] <<- state
        }
        update(state)
    })

    globals$downloaded <- function(parts) {
        state <- isolate(current())
        isolate({
            saved[[dataset()]][parts] <<- state[parts]
            update(state)
        })
    }
}

# The tabs to show in the menu: without the ones that the user added in another dataset, if this one has no data for them
menu_tabs <- function(active_tabs, dataset) {
    active_tabs[active_tabs %in% c(config$tabs, available_tabs(dataset))]
}

# The tabs that dataset has the data for
available_tabs <- function(dataset) {
    tabs <- names(tab_defs)
    if (!has_atlas(dataset)) {
        tabs <- tabs[!(tabs %in% c("Atlas", "Query", "Projected-fold", "Projection QC"))]
    }
    if (!has_samples(dataset)) {
        tabs <- tabs[tabs != "Samples"]
    }
    if (!has_mc_data(dataset, "inner_fold_mat")) {
        tabs <- tabs[tabs != "Inner-fold"]
    }
    if (!has_mc_data(dataset, "inner_stdev_mat")) {
        tabs <- tabs[tabs != "Stdev-fold"]
    }
    if (!has_mc_data(dataset, "deviant_fold_mat")) {
        tabs <- tabs[tabs != "Outliers"]
    }
    if (!has_mc_data(dataset, "type_flow")) {
        tabs <- tabs[tabs != "Flow"]
    }
    tabs
}
