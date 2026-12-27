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
    tagList(
        fluidRow(
            # (in a column, as the boxes of the other tabs: directly in the row, the box ran to the right edge
            # of the page)
            generic_column(
                width = 12,
                generic_box(
                    id = ns("about"),
                    title = config$about_title %||% "About",
                    collapsible = FALSE,
                    closable = FALSE,
                    width = 12,
                    height = "80vh",
                    fluidRow(
                        column(
                            width = 6,
                            textOutput(ns("dataset_summary"), container = h4),
                            includeRMarkdown(about_file)
                        ),
                        column(
                            width = 6,
                            p("The 2D projection of the metacells: each point is a metacell, in the color of its cell type. Similar metacells are close to each other. The Manifold tab has the interactive plot, with the names of the cell types."),
                            plotOutput(ns("about_2d_plot")),
                            p("The expression of two genes, as an example, in the same metacells. Choose other genes in the Genes tab."),
                            plotOutput(ns("about_scatter_plot"))
                        )
                    )
                )
            )
        )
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
