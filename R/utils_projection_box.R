projection_box <- function(ns,
                           id,
                           ...,
                           color_choices = c("Cell type", "Gene", "Gene module", "Metadata"),
                           title = "2D Projection",
                           height = NULL,
                           plotly_height = "400px",
                           additional_elements = NULL,
                           collapsed_accordion = TRUE,
                           legend_orientation = "Automatic",
                           show_legend = TRUE,
                           help = FALSE) {
    generic_box(
        id = ns(id),
        title = if (help) title_with_help(title, ns, "gene_projection") else title,
        status = "primary",
        solidHeader = TRUE,
        collapsible = TRUE,
        closable = FALSE,
        width = 12,
        height = height,
        sidebar = plot_box_sidebar(
            startOpen = FALSE,
            id = ns(glue("{id}_sidebar")),
            uiOutput(ns("graph_select_ui")),
            uiOutput(ns("proj_stat_ui")),
            uiOutput(ns("set_range_ui")),
            uiOutput(ns("expr_range_ui")),
            uiOutput(ns("enrich_range_ui")),
            uiOutput(ns("point_size_ui")),
            uiOutput(ns("stroke_ui")),
            uiOutput(ns("edge_distance_ui")),
            legend_orientation_selector(ns, legend_orientation)
        ),
        projection_legend_css(),
        # room for the legend's scrollbar (see projection_legend_css())
        div(
            style = "padding-right: 12px;",
            shinycssloaders::withSpinner(
                plotly::plotlyOutput(ns("plot_gene_proj_2d"), height = plotly_height)
            )
        ),
        additional_elements,
        shinydashboardPlus::accordion(
            id = ns("proj_accordion"),
            shinydashboardPlus::accordionItem(
                title = "Modify colors",
                collapsed = collapsed_accordion,
                shinyWidgets::prettyRadioButtons(
                    ns("color_proj"),
                    label = "Color by:",
                    choices = color_choices,
                    inline = TRUE,
                    status = "danger",
                    fill = TRUE
                ),
                ...,
                shinyWidgets::virtualSelectInput(
                    ns("color_proj_gene"),
                    "Gene:",
                    choices = c(),
                    multiple = FALSE,
                    search = TRUE,
                    dropboxWrapper = "body",
                    markSearchResults = TRUE,
                    searchByStartsWith = TRUE
                ),
                shinyWidgets::virtualSelectInput(
                    ns("color_proj_metadata"),
                    "Metadata:",
                    choices = c(),
                    multiple = FALSE,
                    search = TRUE,
                    dropboxWrapper = "body"
                ),
                shinyWidgets::virtualSelectInput(
                    ns("color_proj_gene_module"),
                    "Gene module:",
                    choices = c(),
                    multiple = FALSE,
                    search = TRUE,
                    dropboxWrapper = "body"
                ),
                shinyWidgets::prettyRadioButtons(
                    ns("scatter_axis_proj"),
                    label = "Axis:",
                    choices = c("x", "y"),
                    inline = TRUE,
                    status = "danger",
                    fill = TRUE
                ),
                checkboxInput(ns("show_legend_projection"), "Show legend", value = show_legend)
            )
        )
    )
}

# The legend of a 2D projection: a column right of the plot, or rows below it, which show many cell types
# (e.g. 47) at once. "Automatic": the browser chooses by the size of the plot (inst/app/www/legend_orientation.js).
legend_orientation_selector <- function(ns, selected = "Automatic") {
    div(
        title = "Automatic: vertical, or horizontal when there are too many cell types for the height of the plot and a legend below it leaves enough room for the plot. Vertical: right of the plot, with a scroll bar when it is higher than the plot. Horizontal: below the plot, in several columns, so that all the cell types are shown at once when there are many of them.",
        style = "cursor: help;",
        shinyWidgets::prettyRadioButtons(
            ns("legend_orientation"),
            label = "Legend orientation:",
            choices = c("Automatic", "Vertical", "Horizontal"),
            selected = selected,
            inline = TRUE,
            status = "danger",
            fill = TRUE
        )
    )
}

# The title of a horizontal legend is above it: plotly doesn't count a title on the left in the width of the
# rows, and the last names of the rows were cut.
set_legend_orientation <- function(fig, orientation) {
    fig$x$autoLegend <- if (orientation == "Automatic") TRUE
    legend <- if (orientation == "Horizontal") list(orientation = "h", title = list(side = "top")) else list(orientation = "v")
    plotly::layout(fig, legend = legend)
}

# When the legend of a 2D projection is taller than the plot (e.g. 40 cell types), plotly draws a
# scrollbar right of the legend, which is outside of the plot's width (plotly doesn't count it in
# the margin it makes for the legend) and was hidden: the legend was cut with no sign that it
# scrolls. Let it be drawn outside the plot, in a padding right of it. (Applies to the projections
# of all the tabs, e.g. also those of Diff. Expression and Atlas.)
projection_legend_css <- function() {
    htmltools::singleton(tags$head(tags$style(HTML(
        ".js-plotly-plot[id$='plot_gene_proj_2d'] .main-svg, .js-plotly-plot[id$='plot_mc_proj_2d'] .main-svg { overflow: visible; }"
    ))))
}

# The sidebar (settings) of a box with a plot. It covers only the right part of the plot, so that the
# effect of its inputs (point size, stroke, edge length...) can be seen while changing them: ~30% of
# the box, at least 220 px for its inputs (all of a box narrower than that) and at most 320 px.
# boxSidebar() sets its width as a percent of the box, and its open and closed positions as
# transforms that depend on that percent, so they are set here instead, anchored to the right.
plot_box_sidebar <- function(...) {
    sidebar <- shinydashboardPlus::boxSidebar(..., width = 30)
    sidebar[[2]] <- htmltools::tagAppendAttributes(sidebar[[2]], class = "mcview-plot-sidebar")
    sidebar[[2]] <- htmltools::tagAppendChild(sidebar[[2]], plot_box_sidebar_css())
    sidebar
}

plot_box_sidebar_css <- function() {
    htmltools::singleton(tags$head(tags$style(HTML(paste(
        ".direct-chat-contacts.mcview-plot-sidebar { width: min(100%, max(220px, min(30%, 320px))) !important; left: auto; right: 0; transform: translate(calc(100% + 10px), 0) !important; }",
        ".direct-chat-contacts-open .direct-chat-contacts.mcview-plot-sidebar { transform: translate(0, 0) !important; }",
        ".mcview-plot-sidebar .contacts-list > li { padding-right: 15px; }",
        sep = "\n"
    )))))
}

projection_selectors <- function(ns, dataset, output, input, gene_modules, globals, session, weight = 1, atlas = FALSE) {
    observe({
        update_gene_select(session, "color_proj_gene", dataset(), selected = default_gene1, atlas = atlas)

        shinyWidgets::updateVirtualSelect(
            session = session,
            inputId = "color_proj_metadata",
            # the clipboard has metacells of the query, not of the atlas
            choices = c(if (!atlas) "Clipboard", dataset_metadata_fields(dataset(), atlas = atlas)),
            selected = dataset_metadata_fields(dataset(), atlas = atlas)[1]
        )
    })

    # A separate observer: an edit of the gene modules used to also set the gene and the metadata field of
    # the projection back to their defaults, in every tab. The chosen module is kept while it exists.
    observe({
        modules <- levels(gene_modules()$module)
        current <- isolate(input$color_proj_gene_module)
        shinyWidgets::updateVirtualSelect(
            session = session,
            inputId = "color_proj_gene_module",
            choices = modules,
            selected = if (length(current) == 1 && current %in% modules) current else modules[1]
        )
    })

    picker_options <- shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE)

    observe({
        req(input$color_proj)
        shinyjs::toggle(id = "color_proj_gene", condition = input$color_proj == "Gene")
        shinyjs::toggle(id = "color_proj_metadata", condition = input$color_proj == "Metadata")
        shinyjs::toggle(id = "color_proj_gene_module", condition = input$color_proj == "Gene module")
        shinyjs::toggle(id = "scatter_axis_proj", condition = input$color_proj == "Scatter Axis")
    })


    output$proj_stat_ui <- renderUI({
        req(input$color_proj == "Gene" || input$color_proj == "Gene A" || input$color_proj == "Gene B" || input$color_proj == "Gene module")
        selectInput(ns("proj_stat"), label = "Statistic", choices = c("Expression" = "expression", "Enrichment" = "enrichment"), selected = "Expression", multiple = FALSE, selectize = FALSE)
    })

    output$graph_select_ui <- renderUI({
        choices <- c("metacell")
        graphs <- get_mc_data(dataset(), "metacell_graphs")
        if (!is.null(graphs)) {
            choices <- c(choices, names(graphs))
        }
        selectInput(ns("graph_name"), label = "Graph", choices = choices, selected = "metacell", multiple = FALSE, selectize = FALSE)
    })

    # Expression range
    output$set_range_ui <- renderUI({
        req(input$color_proj == "Gene" || input$color_proj == "Gene A" || input$color_proj == "Gene B" || input$color_proj == "Gene module")
        req(input$proj_stat == "expression")
        checkboxInput(ns("set_range"), "Manual range", value = FALSE)
    })

    output$expr_range_ui <- renderUI({
        req(input$color_proj == "Gene" || input$color_proj == "Gene A" || input$color_proj == "Gene B" || input$color_proj == "Gene module")
        req(input$proj_stat == "expression")
        req(input$set_range)
        shinyWidgets::numericRangeInput(ns("expr_range"), "Expression range", c(-18, -5), width = "80%", separator = " to ")
    })

    # Enrichment range
    output$enrich_range_ui <- renderUI({
        req(input$color_proj == "Gene" || input$color_proj == "Gene A" || input$color_proj == "Gene B" || input$color_proj == "Gene module")
        req(input$proj_stat == "enrichment")
        shinyWidgets::numericRangeInput(ns("lfp"), "Enrichment range", c(-3, 3), width = "80%", separator = " to ")
    })

    # Point size selectors
    output$point_size_ui <- renderUI({
        req(globals$screen_height)
        req(globals$screen_width)
        req(dataset())
        numericInput(ns("point_size"), label = "Point size", value = initial_proj_point_size(dataset(), globals$screen_width, globals$screen_height, weight = weight, atlas = atlas), min = 0.1, max = 3, step = 0.1)
    })

    output$stroke_ui <- renderUI({
        numericInput(ns("stroke"), label = "Stroke width", value = initial_proj_stroke(dataset()), min = 0, max = 3, step = 0.01)
    })

    # Minimal edge length selector. (graph_name() changes only when the graph does, so that the
    # graph selector's initialization doesn't render the slider a second time)
    graph_name <- reactiveVal("metacell")
    observe(graph_name(input$graph_name %||% "metacell"))
    output$edge_distance_ui <- renderUI({
        graph <- graph_name()
        if (graph == "metacell") {
            sliderInput(ns("min_edge_size"), label = "Min edge length", min = 0, max = 0.3, value = min_edge_length(dataset()), step = 0.001)
        } else {
            graph <- get_mc_data(dataset(), "metacell_graphs")[[graph]]
            sliderInput(ns("min_edge_size"), label = "Min weight", min = min(graph$weight, na.rm = TRUE), max = max(graph$weight, na.rm = TRUE), value = median(graph$weight), step = (max(graph$weight, na.rm = TRUE) - min(graph$weight, na.rm = TRUE)) / 50)
        }
    })
}
