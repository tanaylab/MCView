#' atlas UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_atlas_ui <- function(id) {
    if (!is_new_look()) {
        return(previous_mod_atlas_ui(id))
    }
    ns <- NS(id)
    tagList(
        fluidRow(
            generic_column(
                width = 12,
                generic_box(
                    id = ns("metacell_projection"),
                    title = "Atlas 2D Projection",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    height = "80vh",
                    sidebar = plot_box_sidebar(
                        startOpen = FALSE,
                        id = ns("gene_projection_sidebar"),
                        uiOutput(ns("proj_stat_ui")),
                        uiOutput(ns("set_range_ui")),
                        uiOutput(ns("expr_range_ui")),
                        uiOutput(ns("enrich_range_ui")),
                        uiOutput(ns("point_size_ui")),
                        uiOutput(ns("stroke_ui")),
                        uiOutput(ns("edge_distance_ui")),
                        legend_orientation_selector(ns)
                    ),
                    plot_controls(
                        plot_control(
                            ns("color_proj"), "Color by", c("Cell type", "Gene", "Gene module", "Metadata", "Query metacell", "Query cell type"),
                            div(id = ns("gene_selector"), shinyWidgets::virtualSelectInput(ns("color_proj_gene"), "Gene", choices = c(), multiple = FALSE, search = TRUE, dropboxWrapper = "body", markSearchResults = TRUE, searchByStartsWith = TRUE)),
                            div(id = ns("metadata_selector"), shinyWidgets::virtualSelectInput(ns("color_proj_metadata"), "Metadata", choices = c(), multiple = FALSE, search = TRUE, dropboxWrapper = "body")),
                            # starts hidden, so that the picker of all the query metacells is built only when coloring
                            # by "Query metacell" shows it
                            shinyjs::hidden(uiOutput(ns("metacell_selector"))),
                            uiOutput(ns("cell_type_selector")),
                            div(id = ns("proj_gene_module_selector"), shinyWidgets::virtualSelectInput(ns("color_proj_gene_module"), "Gene module", choices = c(), multiple = FALSE, search = TRUE, dropboxWrapper = "body"))
                        ),
                        shinyjs::hidden(div(
                            id = ns("query_color_options"),
                            class = "mcv-control",
                            htmltools::tagAppendAttributes(
                                shinyWidgets::prettyRadioButtons(ns("color_by_scale"), label = "Color scale", choices = c("Cell type", "Discrete", "Continuous"), inline = TRUE, status = "primary", fill = TRUE),
                                class = "mcv-segments"
                            ),
                            sliderInput(ns("query_threshold"), "Threshold", 0, 1, 0.1)
                        ))
                    ),
                    projection_legend_css(),
                    # room for the legend's scrollbar (see projection_legend_css())
                    div(
                        style = "padding-right: 12px;",
                        shinycssloaders::withSpinner(
                            plotly::plotlyOutput(ns("plot_mc_proj_2d"), height = "80vh")
                        )
                    )
                )
            )
        )
    )
}

#' atlas sidebar UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_atlas_sidebar_ui <- function(id) {
    if (!is_new_look()) {
        return(previous_mod_atlas_sidebar_ui(id))
    }
    ns <- NS(id)
    tagList(
        list(
            uiOutput(ns("top_correlated_select_color_proj"))
        )
    )
}

#' atlas Server Function
#'
#' @noRd
mod_atlas_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns

            atlas_colors <- reactive({
                req(has_atlas(dataset()))
                get_mc_data(dataset(), "cell_type_colors", atlas = TRUE)
            })

            atlas_metacell_types <- reactive({
                req(has_atlas(dataset()))
                get_mc_data(dataset(), "metacell_types", atlas = TRUE)
            })

            atlas_gene_modules <- gene_modules <- reactive({
                mods <- get_mc_data(dataset(), "gene_modules", atlas = TRUE)
                if (is.null(mods)) {
                    mods <- tibble(gene = character(0), module = factor())
                }
                if (!is.factor(mods$module)) {
                    mods <- mods %>% mutate(module = factor(module))
                }
                return(mods)
            })

            projection_selectors(ns, dataset, output, input, atlas_gene_modules, globals, session, atlas = TRUE, plot_id = "plot_mc_proj_2d")
            output$top_correlated_select_color_proj <- renderUI({
                req(input$gene1)
                req(has_gg_mc_top_cor(project, dataset()))
                tagList(
                    selectInput(
                        ns("selected_top_gene"),
                        glue("Top correlated to {input$color_proj_gene}:"),
                        choices = c(get_top_cor_gene(dataset(), input$color_proj_gene, type = "pos"), get_top_cor_gene(dataset(), input$color_proj_gene, type = "neg")),
                        selected = NULL,
                        size = 10,
                        selectize = FALSE
                    )
                )
            })

            output$cell_type_selector <- cell_type_selector(dataset, ns, id = "selected_cell_types", label = "Cell types", cell_type_colors = cell_type_colors, selected = "all")

            # (it starts hidden, and shiny renders a hidden output only once it is shown)
            output$metacell_selector <- renderUI({
                metacell_names <- dataset_metacell_names(dataset())
                shinyWidgets::virtualSelectInput(ns("selected_metacell"), "Metacell",
                    choices = metacell_names,
                    selected = config$selected_mc1 %||% metacell_names[1],
                    multiple = FALSE,
                    search = TRUE
                )
            })

            observe({
                req(input$color_proj)
                shinyjs::toggle(id = "gene_selector", condition = input$color_proj == "Gene")
                shinyjs::toggle(id = "metadata_selector", condition = input$color_proj == "Metadata")
                shinyjs::toggle(id = "proj_gene_module_selector", condition = input$color_proj == "Gene module")
                shinyjs::toggle(id = "cell_type_selector", condition = input$color_proj == "Query cell type")
                shinyjs::toggle(id = "metacell_selector", condition = input$color_proj == "Query metacell")
                purrr::walk(if (is_new_look()) "query_color_options" else c("color_by_scale", "query_threshold"), ~ shinyjs::toggle(id = .x, condition = input$color_proj %in% c("Query metacell", "Query cell type")))
            })

            # the query selectors are in the key only when coloring by them, so that their
            # initialization doesn't draw the plot a second time
            output$plot_mc_proj_2d <- render_2d_plotly(input, output, session, dataset, atlas_metacell_types, atlas_colors, globals = globals, atlas = TRUE, query_types = metacell_types, atlas_gene_modules, source = "proj_mc_plot_atlas_tab") %>% bindCache("proj_mc_plot_atlas_tab", dataset(), input$color_proj, atlas_metacell_types(), atlas_colors(), metacell_types(), input$point_size, input$stroke, input$min_edge_size, input$set_range, input$proj_stat, input$expr_range, input$lfp, proj_color_var(input), if (isTRUE(input$color_proj %in% c("Query cell type", "Query metacell"))) list(input$selected_cell_types, input$selected_metacell, input$color_by_scale, input$query_threshold), input$graph_name, input$legend_orientation, globals$plotly_format, globals$plotly_width, globals$plotly_height, globals$plotly_scale)
        }
    )
}
