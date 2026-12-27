#' samples UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_samples_ui <- function(id) {
    ns <- NS(id)
    tagList(
        fluidRow(
            generic_column(
                width = 12,
                generic_box(
                    id = ns("sample_types_box"),
                    title = "Sample types",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_sample_stacked_types"))
                    ),
                    shinydashboardPlus::accordion(
                        id = ns("sample_types_accordion"),
                        shinydashboardPlus::accordionItem(
                            title = "Order by",
                            collapsed = FALSE,
                            div(
                                title = "Choose how to order samples in the stacked bar chart. Options include numeric metadata fields or 'Default' ordering.",
                                style = "cursor: help;",
                                shinyWidgets::virtualSelectInput(
                                    ns("sample_types_ordering"),
                                    "",
                                    choices = c(),
                                    multiple = FALSE,
                                    search = TRUE,
                                    dropboxWrapper = "body"
                                )
                            )
                        )
                    )
                )
            ),
            generic_column(
                width = 5,
                generic_box(
                    id = ns("sample_sample_box"),
                    title = "Sample/Sample",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    sidebar = plot_box_sidebar(
                        startOpen = FALSE,
                        id = ns("gene_gene_sidebar"),
                        uiOutput(ns("gene_gene_point_size_ui")),
                        uiOutput(ns("gene_gene_stroke_ui"))
                    ),
                    textOutput(ns("please_select_cell_types")),
                    textOutput(ns("no_samples1")),
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_gene_gene_mc"))
                    ),
                    shinydashboardPlus::accordion(
                        id = ns("gene_gene_accordion"),
                        shinydashboardPlus::accordionItem(
                            title = "Select axes",
                            collapsed = FALSE,
                            div(
                                title = "Choose what to display on the X-axis: metadata variables, gene expression, or cell type proportions",
                                style = "cursor: help;",
                                axis_selector("x_axis", "Metadata", ns, choices = c("Metadata", "Gene", "Cell type"))
                            ),
                            div(
                                title = "Choose what to display on the Y-axis: metadata variables, gene expression, or cell type proportions",
                                style = "cursor: help;",
                                axis_selector("y_axis", "Metadata", ns, choices = c("Metadata", "Gene", "Cell type"))
                            ),
                            div(
                                title = "Choose how to color points: by metadata variables, gene expression, or cell types",
                                style = "cursor: help;",
                                axis_selector("color_by", "Metadata", ns, choices = c("Metadata", "Gene", "Cell type"))
                            )
                        )
                    )
                ),
                uiOutput(ns("diff_expr_box"))
            ),
            generic_column(
                width = 7,
                projection_box(
                    ns,
                    "sample_projection",
                    title = "Sample projections",
                    color_choices = c("Sample", "Cell type"),
                    additional_elements = textOutput(ns("no_samples2"))
                ),
                uiOutput(ns("sample_info_box"))
            )
        )
    )
}


#' samples sidebar UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_samples_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        list(
            uiOutput(ns("cell_type_list")),
            uiOutput(ns("sample_select_ui")),
            uiOutput(ns("top_correlated_select_x_axis")),
            uiOutput(ns("top_correlated_select_y_axis")),
            uiOutput(ns("top_correlated_select_color_by"))
        )
    )
}

#' samples Server Function
#'
#' @noRd
mod_samples_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns
            top_correlated_selectors(input, output, session, dataset, metacell_types, ns, button_labels = c("X", "Y", "Color"), gene_modules = gene_modules)

            output$cell_type_list <- cell_type_selector(dataset, ns, id = "selected_cell_types", label = "Cell types", cell_type_colors = cell_type_colors, metacell_types = metacell_types)

            observe({
                # only fields with a single value per sample can order the samples (the plot shows
                # nothing for the others)
                fields <- intersect(dataset_cell_metadata_fields_numeric(dataset()), colnames(get_samp_metadata(dataset())))
                choices <- c(fields, "Default")
                shinyWidgets::updateVirtualSelect(
                    session = session,
                    inputId = "sample_types_ordering",
                    choices = choices,
                    selected = choices[1]
                )
            })

            output$plot_sample_stacked_types <- plot_sample_stacked_types(dataset, globals, metacell_types, cell_type_colors, input)

            scatter_selectors(ns, dataset, output, globals)
            projection_selectors(ns, dataset, output, input, gene_modules, globals, session, weight = 0.6)

            output$sample_select_ui <- renderUI({
                # (no dependency on the 2D projection coloring: it re-rendered the pickers, which
                # reset the chosen samples)
                req(dataset())
                samp_list <- get_samples_list(dataset())
                if (length(samp_list) > 1) {
                    selected2 <- samp_list[2]
                } else {
                    selected2 <- samp_list[1]
                }

                picker_options <- shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE)
                tagList(
                    div(
                        title = "Select the first sample for comparison. This will be shown in scatter plots and differential expression analysis.",
                        style = "cursor: help;",
                        shinyWidgets::pickerInput(
                            ns("samp1"),
                            label = "Sample A:",
                            choices = samp_list,
                            selected = samp_list[1],
                            width = "100%",
                            multiple = FALSE,
                            options = picker_options
                        )
                    ),
                    div(
                        title = "Select the second sample for comparison. This will be compared against Sample A in differential expression analysis.",
                        style = "cursor: help;",
                        shinyWidgets::pickerInput(
                            ns("samp2"),
                            label = "Sample B:",
                            choices = samp_list,
                            selected = selected2,
                            width = "100%",
                            multiple = FALSE,
                            options = picker_options
                        )
                    )
                )
            })

            clipboard_changed <- clipboard_changed_2d_reactive(input, globals)

            # Projection plots
            output$plot_gene_proj_2d <- render_2d_plotly(input, output, session, dataset, metacell_types, cell_type_colors, gene_modules, globals, source = "proj_mc_plot_gene_tab") %>%
                bindCache(dataset(), input$color_proj, metacell_types(), cell_type_colors(), input$point_size, input$stroke, input$min_edge_size, input$set_range, input$metacell1, input$metacell2, input$proj_stat, input$expr_range, input$lfp, if (isTRUE(input$color_proj == "Sample")) input$samp1, proj_color_var(input), if (isTRUE(input$color_proj == "Gene module")) gene_modules(), clipboard_changed(), input$graph_name, input$legend_orientation, input$show_legend_projection, globals$mc2d, globals$plotly_format, globals$plotly_width, globals$plotly_height, globals$plotly_scale)

            # Info box
            output$sample_info_box <- renderUI({
                req(input$samp1)
                generic_box(
                    id = ns("sample_info_box_1"),
                    title = "Sample information",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    shinycssloaders::withSpinner(
                        DT::dataTableOutput(ns("sample_info_table"))
                    )
                )
            })

            sample_info <- reactive({
                req(input$samp1)
                samp_md <- get_samp_metadata(dataset())
                req(samp_md)
                samp_md %>%
                    filter(samp_id == input$samp1) %>%
                    select(-samp_id) %>%
                    gather("variable", "value")
            })

            output$sample_info_table <- DT::renderDataTable(
                sample_info(),
                escape = FALSE,
                server = FALSE,
                rownames = FALSE,
                caption = paste0("Sample ", input$samp1),
                filter = "none",
                options = list(
                    dom = "t",
                    paging = FALSE,
                    language = list(emptyTable = "Please select metacells")
                )
            )

            # Differential expression
            output$diff_expr_box <- renderUI({
                generic_box(
                    title = "Diff. Expression",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_samp_samp_gene_scatter"))
                    ),
                    div(
                        title = "Toggle display of the differential expression results table showing detailed statistics for each gene",
                        style = "cursor: help;",
                        shinyWidgets::prettySwitch(inputId = ns("show_diff_expr_table"), value = FALSE, label = "Show table")
                    ),
                    DT::DTOutput(ns("diff_expr_table"))
                )
            })

            samp_samp_scatter_df <- reactive({
                req(input$samp1)
                req(input$samp2)
                validate(
                    need(input$selected_cell_types, "Please choose cell types (on the left) to compare their expression in the two samples."),
                    need(input$samp1 != input$samp2, "Please choose two different samples to compare.")
                )
                samp_frac <- get_samp_mc_frac(dataset())
                req(input$samp1 %in% rownames(samp_frac))
                req(input$samp2 %in% rownames(samp_frac))
                req(sum(samp_frac[input$samp1, ], na.rm = TRUE) > 0)
                req(sum(samp_frac[input$samp2, ], na.rm = TRUE) > 0)
                samples <- unique(c(input$samp1, input$samp2))
                weights <- get_samples_mc_weights(input$selected_cell_types, metacell_types(), dataset(), samples = samples)
                no_cells <- setdiff(samples, colnames(weights))
                validate(need(
                    length(no_cells) == 0,
                    glue("The chosen cell types have no metacells in {if (length(no_cells) > 1) 'samples' else 'sample'} {paste(no_cells, collapse = ' and ')}. Please choose other cell types or samples.")
                ))
                calc_samp_samp_gene_df(dataset(), input$samp1, input$samp2, metacell_types(), cell_types = input$selected_cell_types)
            }) %>% bindCache(dataset(), input$selected_cell_types, input$samp1, input$samp2, metacell_types())

            output$plot_samp_samp_gene_scatter <- render_mc_mc_gene_plotly(input, output, session, ns, dataset, globals, gene_modules, samp_samp_scatter_df, metacell_names, cell_type_colors, mode = "Samples", output_id = "plot_samp_samp_gene_scatter")

            output$diff_expr_table <- render_mc_mc_gene_diff_table(input, output, session, ns, dataset, samp_samp_scatter_df)

            # Metadata/Metadata plots
            render_axis_select_ui("x_axis", "X axis", "x_axis_select", md_choices = dataset_cell_metadata_fields_numeric(dataset()), md_selected = dataset_cell_metadata_fields_numeric(dataset())[1], selected_gene = default_gene1, input = input, output = output, ns = ns, dataset = dataset, cell_types = sort(names(get_cell_type_colors(dataset())), decreasing = TRUE), gene_modules = gene_modules, session = session)
            render_axis_select_ui("y_axis", "Y axis", "y_axis_select", md_choices = dataset_cell_metadata_fields_numeric(dataset()), md_selected = dataset_cell_metadata_fields_numeric(dataset())[2], selected_gene = default_gene2, input = input, output = output, ns = ns, dataset = dataset, cell_types = sort(names(get_cell_type_colors(dataset())), decreasing = TRUE), gene_modules = gene_modules, session = session)
            render_axis_select_ui("color_by", "Color", "color_by_select", md_choices = c("None", sample_color_fields(dataset())), md_selected = "None", selected_gene = default_gene1, input = input, output = output, ns = ns, dataset = dataset, cell_types = sort(names(get_cell_type_colors(dataset())), decreasing = TRUE), gene_modules = gene_modules, session = session)

            output$please_select_cell_types <- renderPrint({
                if (input$x_axis_type == "Gene" || input$y_axis_type == "Gene" || input$color_by_type == "Gene") {
                    if (is.null(input$selected_cell_types) || length(input$selected_cell_types) == 0) {
                        glue("Please select at least one cell type")
                    }
                } else {
                    req(FALSE)
                }
            })

            for (out in c("no_samples1", "no_samples2")) {
                output[[out]] <- renderPrint({
                    if (!has_samples(dataset())) {
                        glue("No samples were loaded to MCView.\nPlease make sure your cell metadata has a field called 'samp_id' and run 'import_cell_metadata' again.")
                    } else {
                        req(FALSE)
                    }
                })
            }

            output$plot_gene_gene_mc <- plotly::renderPlotly({
                # (NULL before the selectors are ready)
                req(!is.null(input$x_axis_var), !is.null(input$y_axis_var))
                validate(need(input$x_axis_var != "" && input$y_axis_var != "", "Please choose the X and Y axes below."))
                req(input$x_axis_var)
                req(input$y_axis_var)
                req(input$color_by_var)
                req(input$x_axis_type)
                req(input$y_axis_type)
                req(input$color_by_type)
                req(input$gene_gene_point_size)
                req(input$gene_gene_stroke)
                get_samp_metadata(dataset())

                req(axis_vars_ok(dataset(), input, "cell_metadata", gene_modules))

                color_var <- input$color_by_var
                if (input$color_by_var == "Cell type") {
                    color_var <- NULL
                }

                fig <- plot_sample_scatter(
                    dataset(),
                    input$x_axis_var,
                    input$y_axis_var,
                    color_var,
                    x_type = input$x_axis_type,
                    y_type = input$y_axis_type,
                    color_type = input$color_by_type,
                    metacell_types = metacell_types(),
                    cell_type_colors = cell_type_colors(),
                    cell_types = input$selected_cell_types,
                    point_size = input$gene_gene_point_size,
                    stroke = input$gene_gene_stroke,
                    plot_text = FALSE
                ) %>%
                    plotly::ggplotly(tooltip = "tooltip_text", source = "samp_samp_plot") %>%
                    sanitize_for_WebGL() %>%
                    plotly::toWebGL() %>%
                    sanitize_plotly_buttons() %>%
                    sanitize_plotly_download(globals)

                if (input$color_by_var == "Cell type") {
                    fig <- plotly::hide_legend(fig)
                } else {
                    # This ugly hack is due to https://github.com/ropensci/plotly/issues/1234
                    # We need to remove the legend generated by scale_color_identity
                    fig$x$data <- fig$x$data %>% purrr::map(~ {
                        .x$showlegend <- FALSE
                        .x
                    })
                }

                return(fig)
            }) %>% bindCache(dataset(), input$x_axis_var, input$x_axis_type, input$y_axis_var, input$y_axis_type, input$color_by_type, input$color_by_var, metacell_types(), cell_type_colors(), input$gene_gene_point_size, input$gene_gene_stroke, input$selected_cell_types, globals$plotly_format, globals$plotly_width, globals$plotly_height, globals$plotly_scale)

            sample_click_observer("samp_samp_plot", session, "samp1")
            sample_click_observer("samp_types_plot", session, "samp1")
            observeEvent(plotly::event_data("plotly_click", source = "samp_samp_diff_expr_plot"), {
                req(input$x_axis_type == "Gene")
                el <- plotly::event_data("plotly_click", source = "samp_samp_diff_expr_plot")
                selected <- plotly_event_ids(el)
                shinyWidgets::updatePickerInput(session, "x_axis_var", selected = selected)
                showNotification(glue("Selected gene {selected}"))
            })
        }
    )
}

# The cell metadata fields that can color the samples: the numeric ones (averaged over the cells of a sample), and
# categorical ones with a single value per sample.
sample_color_fields <- function(dataset) {
    fields <- dataset_cell_metadata_fields(dataset)
    fields[fields %in% c(dataset_cell_metadata_fields_numeric(dataset), colnames(get_samp_metadata(dataset)))]
}
