#' projection UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_query_ui <- function(id) {
    if (!is_new_look()) {
        return(previous_mod_query_ui(id))
    }
    ns <- NS(id)
    tagList(
        fluidRow(
            generic_column(
                width = 7,
                projection_box(
                    ns,
                    "metacell_projection",
                    uiOutput(ns("query_metadata_selector")),
                    uiOutput(ns("atlas_metadata_selector")),
                    title = "Query 2D Projection",
                    color_choices = c("Cell type", "Similarity", "Query Metadata", "Atlas Metadata", "Gene", "Gene module", "Selected")
                )
            ),
            generic_column(
                width = 5,
                generic_box(
                    title = title_with_help("Diff. Expression", ns, "query_diff_expr"),
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    sidebar = plot_box_sidebar(
                        startOpen = FALSE,
                        id = ns("mc_mc_sidebar"),
                        checkboxInput(ns("hide_lateral"), "Hide lateral genes", value = FALSE),
                        checkboxInput(ns("hide_noisy"), "Hide noisy genes", value = FALSE),
                        checkboxInput(ns("show_only_fitted"), "Show only fitted genes", value = FALSE)
                    ),
                    plot_controls(
                        div(class = "mcv-control", comparison_mode(ns, c("MC", "Type", "Group"), "Type")),
                        uiOutput(ns("diff_select"), class = "mcv-comparison")
                    ),
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_mc_mc_gene_scatter"))
                    ),
                    checkboxInput(ns("show_diff_expr_table"), "Show table", value = FALSE),
                    DT::DTOutput(ns("diff_expr_table"))
                )
            )
        ),
        fluidRow(
            generic_column(
                width = 7,
                generic_box(
                    id = ns("metacell_projection"),
                    title = span(title_with_help("Type Projections", ns, "type_projections"), uiOutput(ns("types_zoom"), inline = TRUE)),
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    plot_controls(type_predictions_controls(ns)),
                    type_predictions_plot(ns)
                )
            ),
            generic_column(
                width = 5,
                generic_box(
                    id = ns("scatter_box"),
                    title = title_with_help("Gene Observed / Projected", ns, "query_gene"),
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
                    plot_controls(
                        axis_selector("axis", "Gene", "Gene", ns, choices = c("Gene")),
                        axis_selector("color_by", "Color", "Metadata", ns, choices = c("Gene", "Metadata"))
                    ),
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_gene_gene_mc"))
                    )
                )
            ),
            column(
                width = 3,
                uiOutput(ns("group_box"))
            )
        ),
        fluidRow(
            generic_column(
                width = 12,
                generic_box(
                    id = ns("gene_metadata_box"),
                    title = "Gene metadata",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    height = "50vh",
                    uiOutput(ns("gene_metadata_cell_type_selector")),
                    checkboxInput(ns("gene_metadata_any_cell_type"), "Any cell type", value = FALSE),
                    downloadButton(ns("download_gene_metadata"), "Export", title = "Download the genes of the chosen cell types as a CSV file (the filters above the columns are not applied)"),
                    shinycssloaders::withSpinner(
                        DT::dataTableOutput(ns("gene_metadata_table"))
                    )
                )
            )
        )
    )
}


#' projection sidebar UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_query_sidebar_ui <- function(id) {
    if (!is_new_look()) {
        return(previous_mod_query_sidebar_ui(id))
    }
    ns <- NS(id)
    tagList(
        list(
            uiOutput(ns("top_correlated_select_axis"))
        )
    )
}

#' projection Server Function
#'
#' @noRd
mod_query_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns

            help_observers(input, c("query_diff_expr", "type_projections", "query_gene"))

            group <- reactiveVal()
            # the group holds metacells of a dataset
            observeEvent(dataset(), ignoreInit = TRUE, group(NULL))

            # The scatter depends on input$mode only through its drag mode (select in Group mode). A
            # reactiveVal invalidates only when its value changes, so switching between MC and Type
            # doesn't draw and send the plot again. It is also in the cache key of the projection, which
            # render_2d_plotly() draws with a copy that an observer of priority 0 sets (and the cached plot
            # doesn't depend on): set after it, so that the key changes only once the plot would be drawn
            # with the new drag mode.
            group_mode <- reactiveVal(FALSE)
            observe(group_mode(isTRUE(input$mode %in% c("Groups", "Group"))), priority = -1)

            projected_metacell_types <- reactive({
                get_mc_data(dataset(), "projected_metacell_types") %>%
                    mutate(metacell = as.character(metacell))
            })

            atlas_colors <- reactive({
                req(has_atlas(dataset()))
                get_mc_data(dataset(), "cell_type_colors", atlas = TRUE)
            })

            metacell_names <- metacell_names_reactive(dataset)
            metacell_colors <- metacell_colors_reactive(dataset, metacell_names, metacell_types, cell_type_colors)

            mod_query_globals_observers(input, session, globals, dataset)

            picker_options <- shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE, container = if (is_new_look()) "body")

            output$query_metadata_selector <- renderUI({
                if (!has_metadata(dataset())) {
                    print(glue("Query doesn't have any metadata."))
                } else {
                    shinyWidgets::pickerInput(
                        ns("color_proj_query_metadata"),
                        label = if (is_new_look()) "Metadata" else "Metadata:",
                        width = if (!is_new_look()) "70%",
                        choices = dataset_metadata_fields(dataset()),
                        selected = dataset_metadata_fields(dataset())[1],
                        multiple = FALSE,
                        options = picker_options
                    )
                }
            })

            output$atlas_metadata_selector <- renderUI({
                if (!has_metadata(dataset(), atlas = TRUE)) {
                    print(glue("Atlas doesn't have any metadata."))
                } else {
                    shinyWidgets::pickerInput(
                        ns("color_proj_atlas_metadata"),
                        label = if (is_new_look()) "Metadata" else "Metadata:",
                        width = if (!is_new_look()) "70%",
                        choices = dataset_metadata_fields_numeric(dataset(), atlas = TRUE),
                        selected = dataset_metadata_fields_numeric(dataset(), atlas = TRUE)[1],
                        multiple = FALSE,
                        options = picker_options
                    )
                }
            })

            observe({
                req(input$color_proj)
                shinyjs::toggle(id = "query_metadata_selector", condition = input$color_proj == "Query Metadata")
                shinyjs::toggle(id = "atlas_metadata_selector", condition = input$color_proj == "Atlas Metadata")
            })


            scatter_selectors(ns, dataset, output, globals)
            projection_selectors(ns, dataset, output, input, gene_modules, globals, session, weight = 0.6)
            top_correlated_selector("axis_var", "axis", "axis_type", input, output, session, dataset, ns, button_labels = c("Axes", "Color"), ids = c("axis", "color"), gene_modules = gene_modules)

            group_selectors_mod_query(input, output, session, dataset, ns, group, metacell_types, cell_type_colors, globals)
            metacell_selectors_mod_query(input, output, session, dataset, ns, metacell_names, metacell_colors, projected_metacell_types, atlas_colors, group)

            mc_mc_gene_scatter_df <- reactive({
                req(input$mode)

                if (input$mode == "MC") {
                    req(input$metacell1)
                    req(input$metacell1 %in% metacell_names())
                    df <- calc_obs_exp_mc_df(dataset(), input$metacell1)
                } else if (input$mode == "Type") {
                    req(input$metacell1)
                    req(input$metacell1 %in% atlas_colors()$cell_type)
                    req(input$metacell1 %in% metacell_types()$cell_type) # we cannot show diff expression if the cell type doesn't exist in the query
                    req(projected_metacell_types())
                    df <- calc_obs_exp_type_df(dataset(), input$metacell1, projected_metacell_types())
                } else if (input$mode == "Group") {
                    group_metacells <- intersect(group(), metacell_names())
                    validate(need(
                        length(group_metacells) > 1,
                        glue("Please add at least two metacells to the group: select them in the 2D projection, add them with the button {if (is_new_look()) 'above' else 'on the left'}, or paste them from the clipboard.")
                    ))
                    group_types_df <- tibble(metacell = group_metacells, cell_type = "Group")
                    df <- calc_obs_exp_type_df(dataset(), "Group", group_types_df)
                }

                disjoined <- get_mc_data(dataset(), "disjoined_genes_no_atlas")
                df <- df %>%
                    filter(!(gene %in% disjoined))

                return(df)
            })

            # Projection plots
            output$plot_gene_proj_2d <- render_2d_plotly(input, output, session, dataset, projected_metacell_types, atlas_colors, gene_modules, globals, group = group, source = "proj_mc_plot_proj_tab") %>%
                bindCache(
                    "proj_mc_plot_proj_tab", # the projections of other tabs have the same code, other sources and buttons
                    dataset(),
                    input$color_proj,
                    projected_metacell_types(),
                    atlas_colors(),
                    input$point_size,
                    input$stroke,
                    input$min_edge_size,
                    input$graph_name,
                    input$legend_orientation,
                    input$show_legend_projection,
                    input$set_range,
                    input$proj_stat,
                    input$expr_range,
                    input$lfp,
                    proj_color_var(input),
                    if (isTRUE(input$color_proj %in% c("Gene module", "Scatter Axis"))) gene_modules(),
                    if (isTRUE(input$color_proj == "Metadata") && isTRUE(input$color_proj_metadata == "Clipboard")) globals$clipboard,
                    if (isTRUE(input$color_proj == "Query Metadata")) input$color_proj_query_metadata,
                    if (isTRUE(input$color_proj == "Atlas Metadata")) input$color_proj_atlas_metadata,
                    # the compared metacell / type / group, shown when coloring by "Selected"
                    if (isTRUE(input$color_proj == "Selected")) list(input$mode, input$metacell1, group()),
                    group_mode(),
                    globals$mc2d,
                    globals$plotly_format,
                    globals$plotly_width,
                    globals$plotly_height,
                    globals$plotly_scale
                )

            # Differential expression
            output$plot_mc_mc_gene_scatter <- render_mc_mc_gene_plotly(input, output, session, ns, dataset, globals, gene_modules, mc_mc_gene_scatter_df, metacell_names, atlas_colors, metacell_types = metacell_types, group = group)

            # Select a gene when clicking on it
            plotly_click_observer("projection_diff_expr_plot", session, "axis_var", notification_prefix = "Selected ", update_function = shinyWidgets::updatePickerInput)

            output$diff_expr_table <- render_mc_mc_gene_diff_table(input, output, session, ns, dataset, mc_mc_gene_scatter_df, metacell_types = metacell_types, group = group)

            # Scatter
            render_axis_select_ui("axis", "Data", "axis_select", md_choices = dataset_metadata_fields_numeric(dataset(), atlas = TRUE), md_selected = dataset_metadata_fields_numeric(dataset(), atlas = TRUE)[1], selected_gene = default_gene1, input = input, output = output, ns = ns, dataset = dataset, gene_modules = gene_modules, session = session)

            render_axis_select_ui(
                "color_by",
                "Color",
                "color_by_select",
                md_choices = c(
                    "Cell type",
                    paste0(dataset_metadata_fields_numeric(dataset(), atlas = TRUE), "_atlas"),
                    dataset_metadata_fields(dataset(), atlas = FALSE)
                ),
                md_selected = "Cell type",
                selected_gene = default_gene1,
                input = input,
                output = output,
                ns = ns,
                dataset = dataset,
                gene_modules = gene_modules,
                session = session
            )

            output$plot_gene_gene_mc <- plotly::renderPlotly({
                req(input$axis_var)
                req(input$color_by_var)
                req(input$axis_type)
                req(input$color_by_type)
                req(input$gene_gene_point_size)
                req(input$gene_gene_stroke)
                req(axis_vars_ok(dataset(), input, "metadata", gene_modules, axes = c("axis", "color_by"), atlas = TRUE) || axis_vars_ok(dataset(), input, "metadata", axes = c("axis", "color_by"), atlas = FALSE))

                color_var <- input$color_by_var
                if (input$color_by_var == "Cell type") {
                    color_var <- NULL
                }

                fig <- plot_obs_proj_scatter(
                    dataset(),
                    input$axis_var,
                    color_var,
                    axis_type = input$axis_type,
                    color_type = input$color_by_type,
                    metacell_types = metacell_types(),
                    cell_type_colors = cell_type_colors(),
                    point_size = input$gene_gene_point_size,
                    stroke = input$gene_gene_stroke,
                    plot_text = FALSE,
                    source = "obs_proj_plot"
                ) %>%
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

                if (group_mode()) {
                    fig <- fig %>% plotly::layout(dragmode = "select")
                }


                return(fig)
            }) %>% bindCache(dataset(), input$axis_var, input$axis_type, input$color_by_type, input$color_by_var, metacell_types(), cell_type_colors(), input$gene_gene_point_size, input$gene_gene_stroke, group_mode(), globals$plotly_format, globals$plotly_width, globals$plotly_height, globals$plotly_scale, globals$expr_percent)

            # Point size selector
            output$point_size_ui <- renderUI({
                numericInput(ns("point_size"), label = "Point size", value = initial_proj_point_size(dataset(), globals$screen_width, globals$screen_height, weight = 0.6), min = 0.1, max = 3, step = 0.1)
            })

            # Minimal edge length selector
            output$edge_distance_ui <- renderUI({
                sliderInput(ns("min_edge_size"), label = "Min edge length", min = 0, max = 0.3, value = min_edge_length(dataset()), step = 0.001)
            })

            type_predictions_outputs(input, output, session, dataset, metacell_types, cell_type_colors, projected_metacell_types, group, globals)

            output$gene_metadata_cell_type_selector <- cell_type_selector(dataset, ns, id = "gene_metadata_cell_type", label = "Cell types", selected = "all", cell_type_colors = cell_type_colors, metacell_types = metacell_types)

            current_gene_table <- reactiveVal()

            observe({
                req(!is.null(input$gene_metadata_any_cell_type))
                gene_metadata <- get_mc_data(dataset(), "gene_metadata")
                if (input$gene_metadata_any_cell_type) {
                    req(has_name(gene_metadata, "fitted_gene_any"))
                    req(has_name(gene_metadata, "marker_gene"))
                    gene_metadata <- gene_metadata %>%
                        select(-cell_type, -fitted_gene) %>%
                        rename(fitted_gene = fitted_gene_any) %>%
                        distinct() %>%
                        arrange(desc(marker_gene), fitted_gene) %>%
                        select(everything(), fitted_gene)
                    current_gene_table(gene_metadata)
                } else {
                    req(input$gene_metadata_cell_type)
                    req(gene_metadata)
                    gene_metadata <- gene_metadata %>%
                        select(-any_of("fitted_gene_any")) %>%
                        filter(cell_type %in% input$gene_metadata_cell_type)


                    if (has_name(gene_metadata, "marker_gene") && has_name(gene_metadata, "fitted_gene")) {
                        gene_metadata <- gene_metadata %>%
                            arrange(cell_type, desc(marker_gene), fitted_gene)
                    }

                    current_gene_table(gene_metadata)
                }
            })

            observe({
                req(!is.null(input$gene_metadata_any_cell_type))
                shinyjs::toggle(id = "gene_metadata_cell_type", condition = !input$gene_metadata_any_cell_type)
            })

            observe({
                req(input$gene_metadata_table_rows_selected)
                gene <- current_gene_table() %>%
                    slice(input$gene_metadata_table_rows_selected) %>%
                    pull(gene)
                showNotification(glue("selecting {gene}"))
                shinyWidgets::updatePickerInput(session, "axis_var", selected = gene)
            })

            output$download_gene_metadata <- downloadHandler(
                filename = function() paste0("gene_metadata-", dataset(), "-", Sys.Date(), ".csv"),
                content = function(file) {
                    req(current_gene_table())
                    # (without the filters of the columns: the browser doesn't send the rows that pass them, see dt_filter_without_rows_all)
                    fwrite(current_gene_table(), file)
                }
            )

            output$gene_metadata_table <- DT::renderDataTable(
                {
                    req(current_gene_table())
                    dt <- DT::datatable(
                        current_gene_table(),
                        escape = FALSE,
                        rownames = FALSE,
                        extensions = c("Scroller", "FixedColumns"),
                        selection = "single",
                        filter = "top",
                        options = list(
                            dom = "Bfrtip",
                            deferRender = TRUE,
                            scrollY = 200,
                            scroller = TRUE,
                            scrollX = TRUE,
                            fixedColumns = list(leftColumns = 2)
                        )
                    )

                    round_columns <- c("correction_factor")
                    round_columns <- round_columns[round_columns %in% colnames(current_gene_table())]
                    if (length(round_columns) > 0) {
                        dt <- dt %>% DT::formatRound(columns = round_columns, digits = 2)
                    }

                    return(dt)
                },
                server = TRUE,
                funcFilter = dt_filter_without_rows_all
            )
        }
    )
}

mod_query_globals_observers <- function(input, session, globals, dataset, notification_suffix = " in \"Query\" tab") {
    observe({
        req(globals$selected_query_gene)
        req(input$axis_type == "Gene")
        req(input$axis_var)
        shinyWidgets::updatePickerInput(session, "axis_var", selected = globals$selected_query_gene)

        showNotification(glue("Selected {globals$selected_query_gene}{notification_suffix}"))
        globals$selected_query_gene <- NULL
    })

    observe({
        req(input$mode == "MC")
        req(input$metacell1)
        req(globals$selected_query_metacell)
        shinyWidgets::updatePickerInput(session, "metacell1", selected = globals$selected_query_metacell)
        showNotification(glue("Selected {globals$selected_query_metacell}{notification_suffix}"))
        globals$selected_query_metacell <- NULL
    })
}


metacell_selectors_mod_query <- function(input, output, session, dataset, ns, metacell_names, metacell_colors, metacell_types, cell_type_colors, group) {
    # do not show cell types that do not exist in the query
    query_types <- reactive(cell_type_colors() %>% filter(cell_type %in% metacell_types()$cell_type))

    # (outside of the renderer below, which runs only for the first user who needs its result: link_value() tells every user
    # when the link has something that is not in the app)
    initial_choice <- reactive({
        if (isTRUE(input$mode == "MC")) {
            link_value(session, "metacell1", metacell_names(), config$selected_mc1 %||% metacell_names()[1])
        } else if (isTRUE(input$mode == "Type")) {
            link_value(session, "metacell1", query_types()$cell_type, query_types()$cell_type[1])
        }
    })

    output$diff_select <- renderUI({
        req(dataset())
        req(input$mode)
        if (input$mode == "MC") {
            req(metacell_colors())
            req(metacell_names())
            # add 'similar' annotation (matched by metacell: the metadata can be in another order, or miss
            # metacells)
            choices <- metacell_choices_with_similarity(metacell_names(), get_mc_data(dataset(), "metadata"))

            metacell_select_input(ns("metacell1"), "Metacell",
                choices = choices,
                colors = metacell_colors(),
                selected = initial_choice()
            )
        } else if (input$mode == "Type") {
            req(cell_type_colors())
            req(metacell_types())
            cell_types_hex <- col2hex(query_types()$color)
            shinyWidgets::pickerInput(ns("metacell1"), "Cell type",
                choices = query_types()$cell_type,
                selected = initial_choice(),
                multiple = FALSE,
                options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE, container = if (is_new_look()) "body"),
                choicesOpt = list(
                    style = paste0("color: ", cell_types_hex, ";")
                )
            )
        } else if (input$mode == "Group") {
            req(metacell_colors())
            req(metacell_names())
            tagList(
                div(
                    title = "Select a metacell to add to the custom group for analysis",
                    style = "cursor: help;",
                    metacell_select_input(ns("metacell"), "Metacell",
                        choices = metacell_names(),
                        colors = metacell_colors(),
                        selected = config$selected_mc1 %||% metacell_names()[1]
                    )
                ),
                div(
                    title = "Add the selected metacell to your custom group for differential expression analysis",
                    style = "cursor: help;",
                    shinyWidgets::actionGroupButtons(
                        ns("add_metacell_to_group"),
                        labels = c("Add to group"),
                        size = "sm"
                    )
                )
            )
        }
    }) %>% bindCache(
        # building the metacells picker takes ~1-2s in a dataset with 5-15K metacells
        dataset(), input$mode, initial_choice(), is_new_look(),
        if (isTRUE(input$mode == "Type")) {
            list(cell_type_colors(), metacell_types())
        } else {
            list(metacell_names(), metacell_colors(), get_mc_data(dataset(), "metadata")$similar)
        }
    )

    # Select metacell / cell type when clicking on it
    select_metacell_plotly_event_projection("proj_mc_plot_proj_tab", input, session, metacell_types, group)
    select_metacell_plotly_event_projection("obs_proj_plot", input, session, metacell_types, group)
}

select_metacell_plotly_event_projection <- function(source, input, session, metacell_types, group) {
    # Select metacell / cell type when clicking on it
    observeEvent(plotly::event_data("plotly_click", source = source), {
        el <- plotly::event_data("plotly_click", source = source)
        compare_query_metacell(plotly_event_ids(el), input, session, metacell_types, group)
    })
}

# Compare a metacell with the atlas, or its cell type, or add it to the group: by the mode of the comparison
compare_query_metacell <- function(metacell, input, session, metacell_types, group) {
    if (input$mode == "MC") {
        updateSelectInput(session, "metacell1", selected = metacell)
        showNotification(glue("Selected Metacell: #{metacell}"))
    } else if (input$mode == "Type") {
        cell_type <- metacell_types() %>%
            filter(metacell == !!metacell) %>%
            slice(1) %>%
            pull(cell_type)
        req(cell_type)
        updateSelectInput(session, "metacell1", selected = cell_type)
        showNotification(glue("Selected Cell type: {cell_type}"))
    } else if (input$mode == "Group") {
        if (is.null(group())) {
            group(metacell)
        } else {
            group(unique(c(group(), metacell)))
        }
    }
}

group_selectors_mod_query <- function(input, output, session, dataset, ns, group, metacell_types, cell_type_colors, globals) {
    output$group_box <- renderUI({
        req(input$mode == "Group")
        generic_box(
            id = ns("group_box_1"),
            title = "Group metacells",
            status = "primary",
            solidHeader = TRUE,
            collapsible = TRUE,
            closable = FALSE,
            width = 12,
            div(
                title = "Clear all metacells from the custom group",
                style = "cursor: help; display: inline-block;",
                actionButton(ns("reset_group"), "Reset")
            ),
            div(
                title = "Remove selected metacells from the group (select rows in table first)",
                style = "cursor: help; display: inline-block;",
                actionButton(ns("remove_group_metacells"), "Remove")
            ),
            div(
                title = "Add metacells from clipboard to the group",
                style = "cursor: help; display: inline-block;",
                actionButton(ns("paste_group_metacells"), "Paste")
            ),
            shinycssloaders::withSpinner(
                DT::dataTableOutput(ns("group_table"))
            )
        )
    })

    output$group_table <- DT::renderDataTable(
        {
            req(metacell_types())
            req(cell_type_colors())
            req(group())
            DT::datatable(
                tibble(metacell = group()) %>%
                    left_join(metacell_types() %>% select(metacell, cell_type), by = "metacell"),
                escape = FALSE,
                rownames = FALSE,
                colnames = "",
                filter = "none",
                options = metacell_table_options(
                    length(group()), "Please select metacells",
                    columnDefs = list(list(visible = FALSE, targets = c(1)))
                )
            ) %>%
                DT::formatStyle(
                    "metacell", "cell_type",
                    backgroundColor = DT::styleEqual(
                        cell_type_colors()$cell_type,
                        col2hex(cell_type_colors()$color)
                    )
                )
        },
        server = FALSE
    )

    observeEvent(input$add_metacell_to_group, {
        if (is.null(group())) {
            group(input$metacell)
        } else {
            group(unique(c(group(), input$metacell)))
        }
    })

    observeEvent(input$reset_group, {
        group(NULL)
    })

    observeEvent(input$remove_group_metacells, {
        rows <- input$group_table_rows_selected
        req(rows)
        req(length(rows) > 0)

        group(group()[-rows])
    })

    observeEvent(input$paste_group_metacells, {
        req(clipboard_has_metacells(globals))
        group(unique(c(group(), globals$clipboard)))
    })

    observeEvent(plotly::event_data("plotly_selected", source = "proj_mc_plot_proj_tab"), {
        el <- plotly::event_data("plotly_selected", source = "proj_mc_plot_proj_tab")

        selected_metacells <- unique(plotly_event_ids(el))
        req(input$mode == "Group")


        if (is.null(group())) {
            group(selected_metacells)
        } else {
            group(unique(c(group(), selected_metacells)))
        }
    })

    observeEvent(plotly::event_data("plotly_selected", source = "obs_proj_plot"), {
        el <- plotly::event_data("plotly_selected", source = "obs_proj_plot")

        selected_metacells <- unique(plotly_event_ids(el))
        req(input$mode == "Group")


        if (is.null(group())) {
            group(selected_metacells)
        } else {
            group(unique(c(group(), selected_metacells)))
        }
    })
}
