#' about UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_about_ui <- function(id) {
    if (!is_new_look()) {
        return(previous_mod_about_ui(id))
    }
    ns <- NS(id)
    start <- generic_box(
        id = ns("start"),
        title = "Where to start",
        status = "primary",
        solidHeader = TRUE,
        collapsible = TRUE,
        closable = FALSE,
        width = 12,
        textOutput(ns("dataset_summary"), container = h4),
        about_start_ui(ns)
    )
    about_file <- project_about_file(project)
    about <- generic_box(
        id = ns("about"),
        title = config$about_title %||% "About",
        status = "primary",
        solidHeader = TRUE,
        collapsible = TRUE,
        closable = FALSE,
        width = 12,
        includeRMarkdown(about_file)
    )
    # what the authors wrote about their data comes first, with "Where to start" beside it: their text can be long
    own_text <- about_file != app_sys("default-config", "about_new_look.Rmd")
    # (in columns, as the boxes of the other tabs: directly in the row, the boxes ran to the right edge of the page)
    fluidRow(
        generic_column(width = 6, if (!own_text) start, about),
        generic_column(
            width = 6,
            if (own_text) start,
            generic_box(
                id = ns("projection"),
                title = "The metacells",
                status = "primary",
                solidHeader = TRUE,
                collapsible = TRUE,
                closable = FALSE,
                width = 12,
                p("Each point is a metacell: a group of cells whose gene expression should differ only by sampling variance. The color is its cell type. The 2D layout is only a rough map: distances in it can mislead, so check similarity in the genes themselves."),
                if ("Manifold" %in% config$tabs) actionButton(ns("open_manifold"), "Show the names of the cell types", title = "Open the tab \"Manifold\"", class = "btn-sm"),
                plotOutput(ns("about_2d_plot"), height = "450px")
            )
        )
    )
}

# What the app is used for, each with what to choose and the buttons that open its tabs: first the two that are used the
# most, and then questions that it answers. Only those of the tabs that the app has.
about_start_ui <- function(ns) {
    has_tab <- function(...) any(c(...) %in% config$tabs)
    tab_button <- function(id, tab, label, ...) {
        if (has_tab(tab)) actionButton(ns(id), label, title = glue("Open the tab \"{tab_defs[[tab]]$title}\""), ...)
    }
    question <- function(text, ..., class = NULL) div(class = c("mcv-start", class), div(class = "mcv-start-question", text), div(class = "mcv-start-answer", ...))

    gene_picker <- function(id, label) {
        shinyWidgets::virtualSelectInput(ns(id), NULL, choices = c(), multiple = FALSE, autoSelectFirstOption = FALSE, search = TRUE, optionsCount = 6, markSearchResults = TRUE, searchByStartsWith = TRUE, placeholder = "Choose a gene", ariaLabelText = label)
    }

    tagList(
        if (has_tab("Genes")) {
            question(
                "Plot two genes against each other",
                gene_picker("gene_x", "Gene of the X axis"),
                span("and"),
                gene_picker("gene_y", "Gene of the Y axis"),
                tab_button("gene_gene", "Genes", "Plot", class = "btn-primary"),
                class = "mcv-start-main"
            )
        },
        if (has_tab("Markers")) {
            question(
                "Marker genes across all the metacells",
                tab_button("open_markers", "Markers", "Show the heatmap", class = "btn-primary"),
                class = "mcv-start-main mcv-start-row"
            )
        },
        if (has_tab("Cell types")) {
            question(
                "Where is a gene expressed?",
                gene_picker("gene", "Gene"),
                tab_button("gene_cell_types", "Cell types", "In each cell type")
            )
        },
        if (has_tab("Diff. Expression")) uiOutput(ns("compare_types")),
        if (has_tab("Query", "Projection QC")) {
            question(
                "How well do the cells match the atlas?",
                tab_button("open_projection_qc", "Projection QC", "Summary"),
                tab_button("open_query", "Query", "By cell type and gene")
            )
        }
    )
}

#' about sidebar UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_about_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        list()
    )
}

#' about Server Function
#'
#' @noRd
mod_about_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns
            output$dataset_summary <- renderText(about_dataset_summary(dataset(), metacell_types()))


            output$about_2d_plot <- renderPlot(
                {
                    mc2d <- get_mc_data(dataset(), "mc2d")
                    ct <- tibble::deframe(cell_type_colors() %>% select(cell_type, color))
                    graph <- mc2d_to_graph_df(mc2d, min_d = min_edge_length(dataset()))
                    p_proj <- mc2d_to_df(mc2d) %>%
                        left_join(metacell_types(), by = "metacell") %>%
                        ggplot(aes(x = x, y = y, fill = cell_type)) +
                        geom_segment(data = graph, inherit.aes = FALSE, aes(x = x_mc1, y = y_mc1, xend = x_mc2, yend = y_mc2), color = "black", size = 0.1) +
                        geom_point(size = initial_proj_point_size(dataset(), 900, 700), shape = 21, color = "black", stroke = 0.1) +
                        scale_fill_manual(values = ct) +
                        theme_void() +
                        theme(legend.position = "none") +
                        theme(aspect.ratio = 1) +
                        guides(color = "none")
                    p_proj
                },
                res = 96
            ) %>% bindCache(req_plot_size(), dataset(), metacell_types(), cell_type_colors(), sizePolicy = plot_size_policy)

            if (is_new_look()) {
                about_start_reactives(input, output, session, dataset, metacell_types, cell_type_colors, globals)
            } else {
                previous_about_scatter_plot(output, session, dataset, metacell_types, cell_type_colors, globals)
            }
        }
    )
}

about_start_reactives <- function(input, output, session, dataset, metacell_types, cell_type_colors, globals) {
    ns <- session$ns

    observe(update_gene_select(session, "gene", dataset(), plain_names = TRUE))
    observeEvent(input$gene_cell_types, {
        if (!isTruthy(input$gene)) {
            showNotification("Choose a gene first.", type = "warning")
        }
        globals$show_gene(req(input$gene), "Cell types")
    })

    # The default genes are not chosen yet when it needs the expression matrix (see init_defs()), which takes seconds to
    # read for a large project: the pickers get them after app_server() read it, and until then the button opens the tab,
    # which has them
    waited <- FALSE
    # (after the outputs of the page: the browser takes ~20 ms to fill each picker)
    page_sent <- reactiveVal(FALSE)
    session$onFlushed(function() page_sent(TRUE))
    observe({
        req(page_sent())
        known <- waited || (!is.null(config$selected_gene1) && !is.null(config$selected_gene2)) || !is.null(stored_default_genes(dataset_ls(project)[1]))
        waited <<- TRUE
        if (!known) invalidateLater(6000)
        update <- function(id, default) {
            current <- isolate(input[[id]])
            update_gene_select(session, id, dataset(), selected = if (isTruthy(current)) current else if (known) default, plain_names = TRUE)
        }
        update("gene_x", default_gene1)
        update("gene_y", default_gene2)
    })
    observeEvent(input$gene_gene, {
        genes <- purrr::keep(list(x_axis = input$gene_x, y_axis = input$gene_y), isTruthy)
        if (length(genes) == 1) {
            showNotification("Choose two genes.", type = "warning")
            req(FALSE)
        }
        purrr::iwalk(genes, ~ globals$show_gene(.x, "Genes", axis = .y))
        if (length(genes) == 0) globals$open_tab("Genes")
    })

    all_others <- "(all the others)" # not a cell type
    output$compare_types <- renderUI({
        types <- cell_type_colors() %>% filter(cell_type %in% setdiff(metacell_types()$cell_type, c(NA, "(Missing)")))
        req(nrow(types) > 0)
        type_picker <- function(id, label, choices, colors, default) {
            shinyWidgets::pickerInput(ns(id),
                label = NULL,
                choices = choices,
                selected = keep_selected(isolate(input[[id]]), choices, default),
                options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE),
                choicesOpt = list(style = ifelse(is.na(colors), "", paste0("color: ", colors, ";")))
            ) %>% tagAppendAttributes(`aria-label` = label)
        }
        colors <- col2hex(types$color)
        div(
            class = "mcv-start",
            div(class = "mcv-start-question", "Which genes differ between cell types?"),
            div(
                class = "mcv-start-answer",
                type_picker("type", "Cell type", types$cell_type, colors, types$cell_type[1]),
                span("and"),
                type_picker("other_type", "Compared to", c("all the others" = all_others, rlang::set_names(types$cell_type)), c(NA, colors), all_others),
                actionButton(ns("compare"), "Compare", title = "Open the tab \"Diff. Expression\"")
            )
        )
    })
    observeEvent(input$compare, {
        if (identical(input$type, input$other_type)) {
            showNotification("Choose two different cell types.", type = "warning")
        }
        req(input$type != input$other_type)
        globals$compare_types(input$type, if (input$other_type != all_others) input$other_type)
    })

    purrr::iwalk(
        c(open_manifold = "Manifold", open_markers = "Markers", open_projection_qc = "Projection QC", open_query = "Query"),
        ~ observeEvent(input[[.y]], globals$open_tab(.x))
    )
}

# e.g. "PBMC163k: 146,342 cells in 1,518 metacells, of 18 cell types"
about_dataset_summary <- function(dataset, metacell_types) {
    n_cells <- get_mc_data(dataset, "qc_stats")$n_cells
    n_types <- dplyr::n_distinct(setdiff(metacell_types$cell_type, c(NA, "(Missing)")))
    paste0(
        dataset, ": ",
        if (!is.null(n_cells)) paste0(scales::comma(n_cells), " cells in "),
        scales::comma(nrow(metacell_types)), " metacells",
        if (n_types > 0) paste0(", of ", n_types, " cell type", if (n_types > 1) "s")
    )
}
