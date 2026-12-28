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
    ns <- NS(id)
    # (in columns, as the boxes of the other tabs: directly in the row, the boxes ran to the right edge of the page)
    fluidRow(
        generic_column(
            width = 6,
            generic_box(
                id = ns("start"),
                title = "Where to start",
                status = "primary",
                solidHeader = TRUE,
                collapsible = TRUE,
                closable = FALSE,
                width = 12,
                textOutput(ns("dataset_summary"), container = h4),
                about_start_ui(ns)
            ),
            generic_box(
                id = ns("about"),
                title = config$about_title %||% "About",
                status = "primary",
                solidHeader = TRUE,
                collapsible = TRUE,
                closable = FALSE,
                width = 12,
                includeRMarkdown(about_file)
            )
        ),
        generic_column(
            width = 6,
            generic_box(
                id = ns("projection"),
                title = "The metacells",
                status = "primary",
                solidHeader = TRUE,
                collapsible = TRUE,
                closable = FALSE,
                width = 12,
                p("Each point is a metacell: a group of cells with very similar gene expression, in the color of its cell type. Similar metacells are close to each other."),
                plotOutput(ns("about_2d_plot")),
                p("The expression of two genes, as an example, in the same metacells. Choose other genes in the Genes tab."),
                plotOutput(ns("about_scatter_plot"))
            )
        )
    )
}

# The questions that the app answers, each with what to choose and the buttons that open its tabs. Only those of the tabs
# that the app has.
about_start_ui <- function(ns) {
    has_tab <- function(...) any(c(...) %in% config$tabs)
    tab_button <- function(id, tab, label) {
        if (has_tab(tab)) actionButton(ns(id), label, title = glue("Open the tab \"{tab_defs[[tab]]$title}\""))
    }
    question <- function(text, ...) div(class = "mcv-start", div(class = "mcv-start-question", text), div(class = "mcv-start-answer", ...))

    tagList(
        if (has_tab("Cell types", "Genes")) {
            question(
                "Where is a gene expressed?",
                shinyWidgets::virtualSelectInput(ns("gene"), NULL, choices = c(), multiple = FALSE, autoSelectFirstOption = FALSE, search = TRUE, markSearchResults = TRUE, searchByStartsWith = TRUE, placeholder = "Choose a gene", ariaLabelText = "Gene"),
                tab_button("gene_cell_types", "Cell types", "In each cell type"),
                tab_button("gene_metacells", "Genes", "In each metacell")
            )
        },
        if (has_tab("Diff. Expression")) uiOutput(ns("compare_types")),
        if (has_tab("Manifold", "Markers")) {
            question(
                "What are the cell types?",
                tab_button("open_manifold", "Manifold", "Names on the 2D projection"),
                tab_button("open_markers", "Markers", "Heatmap of marker genes")
            )
        },
        if (has_tab("Query", "Projection QC")) {
            question(
                "How well do the cells match the atlas?",
                tab_button("open_projection_qc", "Projection QC", "Summary"),
                tab_button("open_query", "Query", "By cell type and gene")
            )
        },
        p(class = "mcv-start-note", strong("Copy link"), " at the top of the screen copies a link to what you see. The camera at the top right of a plot saves it as an image.")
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

            about_start_reactives(input, output, session, dataset, metacell_types, cell_type_colors, globals)

            output$about_2d_plot <- renderPlot(
                {
                    mc2d <- get_mc_data(dataset(), "mc2d")
                    ct <- tibble::deframe(cell_type_colors() %>% select(cell_type, color))
                    graph <- mc2d_to_graph_df(mc2d, min_d = min_edge_length(dataset()))
                    p_proj <- mc2d_to_df(mc2d) %>%
                        left_join(metacell_types(), by = "metacell") %>%
                        ggplot(aes(x = x, y = y, fill = cell_type)) +
                        geom_segment(data = graph, inherit.aes = FALSE, aes(x = x_mc1, y = y_mc1, xend = x_mc2, yend = y_mc2), color = "black", size = 0.1) +
                        geom_point(size = initial_proj_point_size(dataset()), shape = 21, color = "black", stroke = 0.1) +
                        scale_fill_manual(values = ct) +
                        theme_void() +
                        theme(legend.position = "none") +
                        theme(aspect.ratio = 1) +
                        guides(color = "none")
                    p_proj
                },
                res = 96
            ) %>% bindCache(req_plot_size(), dataset(), metacell_types(), cell_type_colors(), sizePolicy = plot_size_policy)

            # The plot of the genes needs the expression matrix, which takes seconds to read for a large project (the
            # app usually opens on this tab, before it is read): draw it after the 2D projection is shown.
            projection_shown <- reactiveVal(FALSE)
            observe({
                req(session$clientData[[paste0("output_", ns("about_2d_plot"), "_width")]] > 0)
                session$onFlushed(function() projection_shown(TRUE))
            })

            output$about_scatter_plot <- renderPlot(
                {
                    validate(need(all(c(default_gene1, default_gene2) %in% gene_names(dataset())), "The genes of this example are not in this dataset."))
                    plot_gg_over_mc(dataset(), default_gene1, default_gene2, metacell_types = metacell_types(), cell_type_colors = cell_type_colors(), plot_text = FALSE) +
                        theme(legend.position = "none") +
                        theme(aspect.ratio = 1) +
                        guides(color = "none")
                },
                res = 96
            ) %>% bindCache(req(projection_shown()), req_plot_size(), dataset(), metacell_types(), cell_type_colors(), sizePolicy = plot_size_policy)
        }
    )
}

about_start_reactives <- function(input, output, session, dataset, metacell_types, cell_type_colors, globals) {
    ns <- session$ns

    observe(update_gene_select(session, "gene", dataset(), plain_names = TRUE))
    purrr::iwalk(c(gene_cell_types = "Cell types", gene_metacells = "Genes"), ~ observeEvent(input[[.y]], {
        if (!isTruthy(input$gene)) {
            showNotification("Choose a gene first.", type = "warning")
        }
        globals$show_gene(req(input$gene), .x)
    }))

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
