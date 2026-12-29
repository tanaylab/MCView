# The parts of the previous look (that of MCView 0.2.72) that differ from the new one, see is_new_look(). The function
# without "previous_" is the one of the new look, and calls the one here in a session or page with the previous look.
# To drop the previous look, delete this file, the calls, and inst/app/www/mcview.css.

previous_mod_about_ui <- function(id) {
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
                            includeRMarkdown(project_about_file(project))
                        ),
                        column(
                            width = 6,
                            p("The 2D projection of the metacells: each point is a metacell, in the color of its cell type. The 2D layout is only a rough map: distances in it can mislead, so check similarity in the genes themselves. The Manifold tab has the interactive plot, with the names of the cell types."),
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

plot_gg_over_mc <- function(dataset, g1, g2, metacell_types = get_mc_data(dataset, "metacell_types"), cell_type_colors = get_mc_data(dataset, "cell_type_colors"), plot_text = TRUE, point_size = initial_scatters_point_size(dataset), stroke = initial_scatters_stroke(dataset)) {
    egc_g1 <- get_gene_egc(g1, dataset) + egc_epsilon
    egc_g2 <- get_gene_egc(g2, dataset) + egc_epsilon

    egc_g1 <- egc_g1[metacell_types$metacell]
    egc_g2 <- egc_g2[metacell_types$metacell]

    df <- metacell_types %>%
        mutate(
            !!g1 := egc_g1,
            !!g2 := egc_g2
        ) %>%
        mutate(
            `Top genes` = glue("{top1_gene} ({round(top1_lfp, digits=2)}), {top2_gene} ({round(top2_lfp, digits=2)})")
        ) %>%
        mutate(cell_type = factor(cell_type, levels = natural_sort_cell_types(as.character(cell_type_colors$cell_type)))) %>%
        mutate(cell_type = forcats::fct_na_value_to_level(cell_type, "(Missing)")) %>%
        rename(
            `Cell type` = cell_type
        )

    if (has_name(df, "mc_age")) {
        df <- df %>% rename(`Age` = mc_age)
    }

    xylims <- expr_breaks

    xmax <- min(c(1:length(xylims))[xylims >= max(egc_g1) - 1e-10])
    xmin <- max(c(1:length(xylims))[xylims <= min(egc_g1) + 1e-10])
    ymax <- min(c(1:length(xylims))[xylims >= max(egc_g2) - 1e-10])
    ymin <- max(c(1:length(xylims))[xylims <= min(egc_g2) + 1e-10])

    col_to_ct <- get_cell_type_colors(dataset, cell_type_colors)

    df <- df %>%
        mutate(
            expr_text1 = expr_number(!!sym(g1)),
            expr_text2 = expr_number(!!sym(g2)),
            Metacell = paste(
                glue("{metacell}"),
                glue("{g1} expression: {expr_text1}"),
                glue("{g2} expression: {expr_text2}"),
                glue("Cell type: {`Cell type`}"),
                glue("Top genes: {`Top genes`}"),
                ifelse(has_name(df, "Age"), glue("Metacell age (E[t]): {round(Age, digits=2)}"), ""),
                sep = "\n"
            )
        )

    # fewer breaks than xylims, with horizontal labels: rotated labels at every break ran into each
    # other and into the axis title
    x_breaks <- thin_log_breaks(xylims[xmin:xmax])
    y_breaks <- thin_log_breaks(xylims[ymin:ymax])

    p <- ggplot(data = df, aes(x = !!sym(g1), y = !!sym(g2), fill = `Cell type`, label = metacell, customdata = metacell, tooltip_text = Metacell)) +
        geom_point(size = point_size, shape = 21, stroke = stroke) +
        scale_x_continuous(limits = c(xylims[xmin], xylims[xmax]), trans = "log2", breaks = x_breaks, labels = expr_number(x_breaks)) +
        scale_y_continuous(limits = c(xylims[ymin], xylims[ymax]), trans = "log2", breaks = y_breaks, labels = expr_number(y_breaks)) +
        scale_fill_manual(values = col_to_ct) +
        xlab(glue("{g1} Expression")) +
        ylab(glue("{g2} Expression"))

    if (plot_text) {
        p <- p + geom_text(size = 1, color = "black")
    }

    return(p)
}

previous_mod_atlas_ui <- function(id) {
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

previous_mod_atlas_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        list(
            shinyWidgets::prettyRadioButtons(
                ns("color_proj"),
                label = "Color by:",
                choices = c("Cell type", "Gene", "Gene module", "Metadata", "Query metacell", "Query cell type"),
                inline = FALSE,
                status = "danger",
                fill = TRUE
            ),
            div(id = ns("gene_selector"), shinyWidgets::virtualSelectInput(ns("color_proj_gene"), "Gene:", choices = c(), multiple = FALSE, search = TRUE, dropboxWrapper = "body", markSearchResults = TRUE, searchByStartsWith = TRUE)),
            div(id = ns("metadata_selector"), shinyWidgets::virtualSelectInput(ns("color_proj_metadata"), "Metadata:", choices = c(), multiple = FALSE, search = TRUE, dropboxWrapper = "body")),
            # starts hidden, so that the picker of all the query metacells is built only when coloring
            # by "Query metacell" shows it
            shinyjs::hidden(uiOutput(ns("metacell_selector"))),
            uiOutput(ns("cell_type_selector")),
            div(id = ns("proj_gene_module_selector"), shinyWidgets::virtualSelectInput(ns("color_proj_gene_module"), "Gene module:", choices = c(), multiple = FALSE, search = TRUE, dropboxWrapper = "body")),
            shinyWidgets::prettyRadioButtons(
                ns("color_by_scale"),
                label = "Color scale:",
                choices = c("Cell type", "Discrete", "Continuous"),
                inline = FALSE,
                status = "danger",
                fill = TRUE
            ),
            sliderInput(ns("query_threshold"), "Threshold", 0, 1, 0.1),
            uiOutput(ns("top_correlated_select_color_proj"))
        )
    )
}

previous_mod_cell_type_ui <- function(id) {
    ns <- NS(id)
    tagList(
        fluidRow(
            generic_column(
                width = 12,
                generic_box(
                    id = ns("boxplot_box"),
                    title = title_with_help("Cell types", ns, "cell_type"),
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    height = "70vh",
                    sidebar = plot_box_sidebar(
                        startOpen = FALSE,
                        id = ns("cell_type_sidebar"),
                        shinyWidgets::switchInput(ns("custom_ylim"), "Custom Y limits", value = FALSE, onLabel = "Yes", offLabel = "No", onStatus = "success", offStatus = "danger", size = "mini"),
                        conditionalPanel(
                            condition = paste0("input['", ns("custom_ylim"), "'] == true"),
                            fluidRow(
                                column(6, numericInput(ns("ylim_min"), "Y min:", value = NULL, step = 0.1)),
                                column(6, numericInput(ns("ylim_max"), "Y max:", value = NULL, step = 0.1))
                            ),
                            uiOutput(ns("ylim_warning"))
                        )
                    ),
                    # (scrolls when the plot needs more height: see cell_type_plot_min_height())
                    div(
                        style = "height: 70vh; overflow-y: auto; overflow-x: hidden;",
                        shinycssloaders::withSpinner(
                            plotly::plotlyOutput(ns("cell_type_boxplot"), height = "70vh")
                        )
                    )
                )
            )
        ),
        fluidRow(
            generic_column(
                width = 12,
                generic_box(
                    title = "Advanced Options",
                    status = "info",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    collapsed = TRUE,
                    closable = FALSE,
                    width = 12,
                    fluidRow(
                        column(
                            3,
                            shinyWidgets::prettyRadioButtons(
                                ns("plot_type"),
                                label = "Plot type:",
                                choices = c("Boxplot" = "boxplot", "Violin plot" = "violin", "Sina plot" = "sina"),
                                selected = "sina",
                                inline = FALSE,
                                status = "primary",
                                fill = TRUE
                            )
                        ),
                        column(
                            3,
                            shinyWidgets::prettyRadioButtons(
                                ns("facet_by"),
                                label = "Facet by:",
                                choices = c("None" = "none", "Cell type" = "cell_type", "Categorical metadata" = "metadata"),
                                selected = "none",
                                inline = FALSE,
                                status = "warning",
                                fill = TRUE
                            )
                        ),
                        column(
                            2,
                            uiOutput(ns("facet_metadata_selector"))
                        ),
                        column(
                            2,
                            shinyWidgets::switchInput(
                                ns("coord_flip"),
                                "Flip coordinates",
                                value = FALSE,
                                onLabel = "Yes",
                                offLabel = "No",
                                onStatus = "info",
                                offStatus = "secondary",
                                labelWidth = "100",
                                size = "mini"
                            ),
                            br(),
                            div(
                                title = "For metadata. The expression of genes is on a log scale also without it, unless \"Custom Y limits\" is on.",
                                style = "cursor: help;",
                                shinyWidgets::switchInput(
                                    ns("log_scale"),
                                    "Log scale Y-axis",
                                    value = FALSE,
                                    onLabel = "Yes",
                                    offLabel = "No",
                                    onStatus = "success",
                                    offStatus = "secondary",
                                    labelWidth = "100",
                                    size = "mini"
                                )
                            )
                        ),
                        column(
                            2,
                            div(
                                style = "margin-top: 20px; font-size: 12px; color: #666;",
                                strong("Plot Controls:"), br(),
                                "• Plot type affects visualization", br(),
                                "• Faceting splits into panels", br(),
                                "• Flip coords for long labels", br(),
                                "• Y limits in the settings (gears) of the plot"
                            )
                        )
                    )
                )
            )
        )
    )
}

previous_mod_cell_type_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        list(
            previous_axis_selector("boxplot_axis", "Gene", ns, choices = c("Metadata", "Gene", "Gene module"), orientation = "vertical", wrap_in_box = FALSE),
            shinyWidgets::prettyRadioButtons(
                ns("x_axis_type"),
                label = "X axis:",
                choices = c("Cell types" = "cell_types", "Categorical metadata" = "metadata"),
                selected = "cell_types",
                inline = TRUE,
                status = "info",
                fill = TRUE
            ),
            uiOutput(ns("x_axis_metadata_selector")),
            uiOutput(ns("x_axis_categories_selector")),
            uiOutput(ns("cell_type_selector_ui")),
            uiOutput(ns("confusion_color_by_selector")),
            shinyWidgets::switchInput(ns("show_correlations"), "Show correlations", value = FALSE, onLabel = "Yes", offLabel = "No", onStatus = "success", offStatus = "danger", size = "mini"),
            uiOutput(ns("top_correlated_select_boxplot_axis"))
        )
    )
}

previous_mod_manifold_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        list(
            uiOutput(ns("top_correlated_select_color_proj")),
            div(
                title = "Recalculate the 2D projection using current gene selection and parameters. This may take a few minutes depending on dataset size.",
                style = "cursor: help;",
                shinyWidgets::actionGroupButtons(ns("recompute"), labels = "Recompute 2D projection", size = "sm")
            ),
            div(
                title = "Reset the projection to the default layout that was computed when the dataset was created",
                style = "cursor: help;",
                shinyWidgets::actionGroupButtons(ns("reset"), labels = "Restore default", size = "sm")
            ),
            tags$hr(),
            # the gene choices are set by the server (see update_gene_select)
            div(
                title = "Choose genes for the calculation of a new 2D projection. To see the expression of a gene, choose \"Color by: Gene\" below the plot.",
                style = "cursor: help;",
                shinyWidgets::virtualSelectInput(ns("genes_to_add"),
                    label = "Add anchor genes",
                    choices = NULL,
                    selected = c(),
                    multiple = TRUE,
                    showSelectedOptionsFirst = TRUE,
                    search = TRUE,
                    markSearchResults = TRUE,
                    searchByStartsWith = TRUE,
                    disableSelectAll = TRUE
                )
            ),
            shinyWidgets::actionGroupButtons(ns("add_genes"), labels = "Add genes", size = "sm"),
            div(
                title = "List of genes currently used as anchors for the 2D projection. The projection is calculated from these genes and the genes that are correlated with them. Select genes to highlight or remove them.",
                style = "cursor: help;",
                selectInput(
                    ns("selected_anchor_genes"),
                    "Anchor Genes",
                    choices = NULL,
                    selected = NULL,
                    multiple = TRUE,
                    size = 15,
                    selectize = FALSE
                )
            ),
            div(
                title = "Remove the selected anchor genes from the projection calculation. You'll need to recompute the projection afterward.",
                style = "cursor: help;",
                shinyWidgets::actionGroupButtons(ns("remove_genes"), labels = "Remove selected genes", size = "sm")
            ),
            uiOutput(ns("add_gene_modules_ui")),
            tags$hr(),
            div(
                title = "Download the current list of anchor genes as a text file for later use",
                style = "cursor: help; display: inline-block;",
                downloadButton(ns("download_genes"), "Save genes", align = "center", style = "margin: 5px 5px 5px 15px; ")
            ),
            div(
                title = "Load a list of anchor genes from a file (CSV/TSV format, one gene per line) to replace the current selection",
                style = "cursor: help;",
                fileInput(ns("load_genes"),
                    label = NULL,
                    buttonLabel = "Load genes",
                    multiple = FALSE,
                    accept =
                        c(
                            "text/csv",
                            "text/comma-separated-values,text/plain",
                            "text/tab-separated-values",
                            ".csv",
                            ".tsv"
                        )
                )
            ),
            tags$hr(),
            div(
                title = "The number of genes, the most correlated with each anchor gene, that are averaged with it when the projection is calculated.",
                style = "cursor: help;",
                numericInput(ns("genes_per_anchor"), "Genes per anchor", value = 30, min = 1, max = 100, step = 1)
            ),
            div(
                title = "UMAP parameter: number of neighbors to consider for each point. Lower values give more weight to small groups of metacells, higher values to the broad structure. Distances between groups can mislead with any value.",
                style = "cursor: help;",
                numericInput(ns("n_neighbors"), "Number of neighbors", value = 10, min = 1, max = 100, step = 1)
            ),
            div(
                title = "UMAP parameter: how close points can be drawn to each other. Lower values draw tighter groups: this is how the plot looks, and not a sign that the groups are more separate.",
                style = "cursor: help;",
                numericInput(ns("min_dist"), "Minimum distance", value = 0.96, min = 0, max = 1, step = 0.01)
            ),
            div(
                title = "UMAP parameter: number of training iterations. More iterations take longer. Too few may stop before the layout is stable.",
                style = "cursor: help;",
                numericInput(ns("n_epoch"), "Number of epochs", value = 500, min = 1, max = 10000, step = 1)
            ),
            div(
                title = "Minimum log expression level for genes to be included in projection calculation. Filters out very low-expressed genes.",
                style = "cursor: help;",
                numericInput(ns("min_log_expr"), "Minimum log expression", value = -14, min = -50, max = 0, step = 0.1)
            ),
            div(
                title = "Random seed for reproducible results. Use the same seed to get identical projections across runs.",
                style = "cursor: help;",
                numericInput(ns("random_seed"), "Random seed", value = 60427, min = 1, max = 99999, step = 1)
            ),
            tags$hr(),
            div(
                title = "Download the current 2D projection coordinates as a CSV file for backup or sharing",
                style = "cursor: help; display: inline-block;",
                downloadButton(ns("download_projection"), "Download 2D layout", align = "center", style = "margin: 5px 5px 5px 15px; ")
            ),
            div(
                title = "Load a previously saved 2D projection layout from a CSV file to replace the current projection",
                style = "cursor: help;",
                fileInput(ns("load_projection"),
                    label = NULL,
                    buttonLabel = "Load 2D layout",
                    multiple = FALSE,
                    accept =
                        c(
                            "text/csv",
                            "text/comma-separated-values,text/plain",
                            "text/tab-separated-values",
                            ".csv",
                            ".tsv"
                        )
                )
            ),
            tags$hr(),
            div(
                title = "Download the current graph structure as a CSV file for backup or analysis",
                style = "cursor: help; display: inline-block;",
                downloadButton(ns("download_graph"), "Download graph", align = "center", style = "margin: 5px 5px 5px 15px; ")
            ),
            div(
                title = "Load a previously saved graph structure from a CSV file to replace the current graph",
                style = "cursor: help;",
                fileInput(ns("load_graph"),
                    label = NULL,
                    buttonLabel = "Load graph",
                    multiple = FALSE,
                    accept =
                        c(
                            "text/csv",
                            "text/comma-separated-values,text/plain",
                            "text/tab-separated-values",
                            ".csv",
                            ".tsv"
                        )
                )
            )
        )
    )
}

previous_mod_mc_mc_ui <- function(id) {
    ns <- NS(id)
    tagList(
        fluidRow(
            generic_column(
                width = 5,
                generic_box(
                    title = "Diff. Expression",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    sidebar = plot_box_sidebar(
                        startOpen = FALSE,
                        id = ns("mc_mc_sidebar"),
                        div(
                            title = "Hide lateral genes (genes that were not used to decide which cells are similar, e.g. cell cycle genes) from the differential expression analysis",
                            style = "cursor: help;",
                            checkboxInput(ns("hide_lateral"), "Hide lateral genes", value = FALSE)
                        ),
                        div(
                            title = "Hide noisy genes (genes that were marked, when the metacells were computed, as ones that can vary a lot within a metacell) from the differential expression analysis",
                            style = "cursor: help;",
                            checkboxInput(ns("hide_noisy"), "Hide noisy genes", value = FALSE)
                        )
                    ),
                    uiOutput(ns("metadata_note")),
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_mc_mc_gene_scatter"))
                    ),
                    div(
                        title = "Toggle display of the differential expression results table showing detailed statistics for each gene",
                        style = "cursor: help;",
                        shinyWidgets::prettySwitch(inputId = ns("show_diff_expr_table"), value = FALSE, label = "Show table")
                    ),
                    DT::DTOutput(ns("diff_expr_table"))
                )
            ),
            generic_column(
                width = 7,
                generic_box(
                    id = ns("metacell_projection"),
                    title = "2D Projection",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    sidebar = plot_box_sidebar(
                        startOpen = FALSE,
                        id = ns("gene_projection_sidebar"),
                        uiOutput(ns("projection_color_selectors")),
                        uiOutput(ns("point_size_ui")),
                        uiOutput(ns("stroke_ui")),
                        uiOutput(ns("edge_distance_ui")),
                        legend_orientation_selector(ns)
                    ),
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_mc_proj_2d"))
                    ),
                    uiOutput(ns("projection_selectors"))
                )
            ),
        ),
        fluidRow(
            column(
                width = 3,
                uiOutput(ns("groupA_box"))
            ),
            column(
                width = 3,
                uiOutput(ns("groupB_box"))
            )
        )
    )
}

previous_mod_mc_mc_sidebar_ui <- function(id) {
    ns <- NS(id)
    metadata <- project_has_metadata()
    tagList(
        list(
            div(
                id = ns("sidebar_select"),
                div(
                    title = glue("Choose comparison mode: 'MCs' compares individual metacells, 'Types' compares cell types, 'Groups' allows custom selection of multiple metacells for comparison{if (metadata) \", 'Metadata' compares the metacells of two categories of a metadata field\" else \"\"}"),
                    style = "cursor: help;",
                    shinyWidgets::radioGroupButtons(
                        inputId = ns("mode"),
                        label = "Compare:",
                        choices = c(
                            "MCs",
                            "Types",
                            "Groups",
                            if (metadata) "Metadata"
                        ),
                        selected = "Types",
                        justified = !metadata # (four buttons of the same width are too narrow for "Metadata")
                    )
                ),
                uiOutput(ns("metadata_select")),
                uiOutput(ns("metacell1_select")),
                uiOutput(ns("metacell2_select")),
                div(
                    title = "Swap the two selected items (metacells, cell types, or groups) to reverse the comparison direction",
                    style = "cursor: help;",
                    shinyWidgets::actionGroupButtons(ns("switch_metacells"), labels = c("Switch"), size = "sm")
                ),
                div(
                    title = "Filter analysis to include only metacells currently in the clipboard (copied from other views or selections)",
                    style = "cursor: help;",
                    checkboxInput(ns("filter_by_clipboard"), "Filter by clipboard", value = FALSE)
                )
            )
        )
    )
}

previous_mod_query_ui <- function(id) {
    ns <- NS(id)
    tagList(
        fluidRow(
            generic_column(
                width = 7,
                previous_projection_box(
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
                    title = "Diff. Expression",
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
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_mc_mc_gene_scatter"))
                    ),
                    shinyWidgets::prettySwitch(inputId = ns("show_diff_expr_table"), value = FALSE, label = "Show table"),
                    DT::DTOutput(ns("diff_expr_table"))
                )
            )
        ),
        fluidRow(
            generic_column(
                width = 7,
                generic_box(
                    id = ns("metacell_projection"),
                    title = span("Type Projections", uiOutput(ns("types_zoom"), inline = TRUE)),
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    type_predictions_plot(ns),
                    div(style = "display: flex; gap: 20px; margin-top: 10px;", type_predictions_controls(ns))
                )
            ),
            generic_column(
                width = 5,
                generic_box(
                    id = ns("scatter_box"),
                    title = "Gene Observed / Projected",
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
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_gene_gene_mc"))
                    ),
                    shinydashboardPlus::accordion(
                        id = ns("gene_gene_accordion"),
                        shinydashboardPlus::accordionItem(
                            title = "Select Gene and colors",
                            previous_axis_selector("axis", "Gene", ns, choices = c("Gene")),
                            previous_axis_selector("color_by", "Metadata", ns, choices = c("Metadata", "Gene")),
                        )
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

previous_mod_query_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        list(
            div(
                id = ns("sidebar_select"),
                shinyWidgets::radioGroupButtons(
                    inputId = ns("mode"),
                    label = "Compare:",
                    choices = c(
                        "MC",
                        "Type",
                        "Group"
                    ),
                    selected = "Type",
                    justified = TRUE
                ),
                uiOutput(ns("diff_select"))
            ),
            uiOutput(ns("top_correlated_select_axis"))
        )
    )
}

previous_mod_samples_ui <- function(id) {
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
                                previous_axis_selector("x_axis", "Metadata", ns, choices = c("Metadata", "Gene", "Cell type"))
                            ),
                            div(
                                title = "Choose what to display on the Y-axis: metadata variables, gene expression, or cell type proportions",
                                style = "cursor: help;",
                                previous_axis_selector("y_axis", "Metadata", ns, choices = c("Metadata", "Gene", "Cell type"))
                            ),
                            div(
                                title = "Choose how to color points: by metadata variables, gene expression, or cell types",
                                style = "cursor: help;",
                                previous_axis_selector("color_by", "Metadata", ns, choices = c("Metadata", "Gene", "Cell type"))
                            )
                        )
                    )
                ),
                uiOutput(ns("diff_expr_box"))
            ),
            generic_column(
                width = 7,
                previous_projection_box(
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

previous_projection_box <- function(ns,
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

previous_scatter_box <- function(ns, id, title = "Gene/Gene", x_selected = "Gene", y_selected = "Gene", color_selected = "Metadata", show_legend = TRUE, collapsed_accordion = TRUE, help = FALSE) {
    generic_box(
        id = ns(id),
        title = if (help) title_with_help(title, ns, "gene_gene") else title,
        status = "primary",
        solidHeader = TRUE,
        collapsible = TRUE,
        closable = FALSE,
        width = 12,
        sidebar = plot_box_sidebar(
            startOpen = FALSE,
            id = ns("gene_gene_sidebar"),
            uiOutput(ns("gene_gene_log_labels_ui")),
            uiOutput(ns("gene_gene_xyline_ui")),
            uiOutput(ns("gene_gene_fixed_limits_ui")),
            uiOutput(ns("use_atlas_limits_ui")),
            uiOutput(ns("gene_gene_point_size_ui")),
            uiOutput(ns("gene_gene_stroke_ui")),
            checkboxInput(ns("show_correlation"), "Show correlation", value = TRUE),
            shinyWidgets::radioGroupButtons(
                inputId = ns("correlation_type"),
                label = "Correlation type:",
                choices = c("Pearson" = "pearson", "Spearman" = "spearman"),
                selected = "pearson",
                justified = TRUE
            ),
            checkboxInput(ns("filter_by_clipboard_scatter"), "Filter by clipboard", value = FALSE)
        ),
        shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("plot_gene_gene_mc"))
        ),
        shinydashboardPlus::accordion(
            id = ns("gene_gene_accordion"),
            shinydashboardPlus::accordionItem(
                title = "Select axes",
                collapsed = collapsed_accordion,
                previous_axis_selector("x_axis", x_selected, ns),
                previous_axis_selector("y_axis", y_selected, ns),
                previous_axis_selector("color_by", color_selected, ns),
                uiOutput(ns("use_corrected_ui")),
                checkboxInput(ns("show_legend_scatter"), "Show legend", value = show_legend)
            )
        )
    )
}

previous_axis_selector <- function(axis, selected, ns, choices = c("Metadata", "Gene", "Gene module"), orientation = "horizontal", wrap_in_box = TRUE) {
    radio_buttons <- shinyWidgets::prettyRadioButtons(
        ns(glue("{axis}_type")),
        label = "",
        choices = choices,
        inline = TRUE,
        status = "danger",
        fill = TRUE,
        selected = selected
    )
    if (wrap_in_box) {
        select_input <- shinyWidgets::virtualSelectInput(
            ns(glue("{axis}_var")),
            "",
            choices = c(),
            multiple = FALSE,
            search = TRUE,
            dropboxWrapper = "body",
            markSearchResults = TRUE,
            searchByStartsWith = TRUE
        )
    } else {
        select_input <- shinyWidgets::virtualSelectInput(
            ns(glue("{axis}_var")),
            "",
            choices = c(),
            multiple = FALSE,
            search = TRUE,
            markSearchResults = TRUE,
            searchByStartsWith = TRUE
        )
    }
    if (orientation == "horizontal") {
        return(fluidRow(
            column(
                width = 7,
                select_input
            ),
            column(
                width = 5,
                radio_buttons
            )
        ))
    } else {
        return(fluidRow(
            column(
                width = 12,
                select_input
            ),
            column(
                width = 12,
                radio_buttons
            )
        ))
    }
}

previous_diff_expr_box <- function(ns,
                          id,
                          title = "Differential expression",
                          choices = c("MCs", "Types"),
                          selected = "Types",
                          ...) {
    generic_box(
        id = ns(id),
        title = title,
        status = "primary",
        solidHeader = TRUE,
        collapsible = TRUE,
        closable = FALSE,
        width = 12,
        sidebar = shinydashboardPlus::boxSidebar(
            startOpen = FALSE,
            width = 80,
            id = ns("mc_mc_sidebar"),
            checkboxInput(ns("hide_lateral"), "Hide lateral genes", value = FALSE),
            checkboxInput(ns("hide_noisy"), "Hide noisy genes", value = FALSE),
            shinyWidgets::radioGroupButtons(
                inputId = ns("mode"),
                label = "Compare:",
                choices = choices,
                selected = selected,
                justified = TRUE
            ),
            uiOutput(ns("metacell1_select")),
            uiOutput(ns("metacell2_select")),
            shinyWidgets::actionGroupButtons(ns("switch_metacells"), labels = c("Switch"), size = "sm"),
            checkboxInput(ns("filter_by_clipboard"), "Filter by clipboard", value = FALSE)
        ),
        ...,
        shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("plot_mc_mc_gene_scatter"))
        ),
        shinyWidgets::prettySwitch(inputId = ns("show_diff_expr_table"), value = FALSE, label = "Show table"),
        DT::DTOutput(ns("diff_expr_table"))
    )
}

previous_heatmap_sidebar <- function(id, ..., show_fitted_filter = FALSE) {
    ns <- NS(id)
    show_only_fitted_ui <- NULL
    if (config$light_version) {
        max_gene_num_ui <- NULL
        remove_genes_ui <- NULL
        add_genes_ui <- NULL
        update_genes_ui <- NULL
        load_genes_ui <- NULL
        use_de_genes_ui <- NULL
        include_lateral_ui <- NULL
        include_noisy_ui <- NULL
        highlight_genes_ui <- NULL
        include_metadata_ui <- NULL
    } else {
        max_gene_num_ui <- div(
            title = "Maximum number of genes to display in the heatmap. More genes provide more detail but may make the plot harder to read. Click 'Update genes' after changing this value.",
            style = "cursor: help;",
            numericInput(ns("max_gene_num"), "Maximal number of genes", value = 100)
        )
        highlight_genes_ui <- div(
            title = "Highlight selected genes in the heatmap with a special color, or clear all highlights",
            style = "cursor: help;",
            shinyWidgets::actionGroupButtons(
                inputIds = c(ns("highlight_genes"), ns("clear_highlights")),
                labels = c("Highlight selected genes", "Clear highlights"),
                status = c("primary", "default"),
                size = "sm"
            )
        )
        remove_genes_ui <- div(
            title = "Remove the currently selected genes from the heatmap display",
            style = "cursor: help;",
            shinyWidgets::actionGroupButtons(ns("remove_genes"), labels = "Remove selected genes", size = "sm")
        )
        # the gene choices are set by the server
        add_genes_ui <- tagList(
            div(
                title = "Search and select additional genes to add to the current heatmap display",
                style = "cursor: help;",
                shinyWidgets::virtualSelectInput(ns("genes_to_add"),
                    label = "Add genes",
                    choices = NULL,
                    selected = c(),
                    multiple = TRUE,
                    showSelectedOptionsFirst = TRUE,
                    search = TRUE,
                    markSearchResults = TRUE,
                    searchByStartsWith = TRUE,
                    disableSelectAll = TRUE
                )
            ),
            div(
                title = "Add the selected genes to the heatmap display",
                style = "cursor: help; display: inline-block;",
                shinyWidgets::actionGroupButtons(ns("add_genes"), labels = "Add genes", size = "sm")
            )
        )
        update_genes_ui <- div(
            title = "Recalculate which genes to display based on current filters and settings",
            style = "cursor: help;",
            shinyWidgets::actionGroupButtons(ns("update_genes"), labels = "Update genes", size = "sm")
        )
        use_de_genes_ui <- div(
            title = "Use genes from the current differential expression tab (if available)",
            style = "cursor: help;",
            shinyWidgets::actionGroupButtons(ns("use_de_genes"), labels = "Use DE genes", size = "sm")
        )
        include_lateral_ui <- div(
            title = "Include lateral genes (genes that were not used to decide which cells are similar, e.g. cell cycle genes) in the gene selection. Click 'Update genes' after changing this setting.",
            style = "cursor: help;",
            shinyWidgets::awesomeCheckbox(
                inputId = ns("include_lateral"),
                label = "Include lateral",
                value = TRUE
            )
        )
        include_noisy_ui <- div(
            title = "Include noisy genes (genes that were marked, when the metacells were computed, as ones that can vary a lot within a metacell) in the gene selection. Click 'Update genes' after changing this setting.",
            style = "cursor: help;",
            shinyWidgets::awesomeCheckbox(
                inputId = ns("include_noisy"),
                label = "Include noisy",
                value = TRUE
            )
        )
        if (show_fitted_filter) {
            show_only_fitted_ui <- div(
                title = "Show only fitted genes in the gene selection. Click 'Update genes' after changing this setting.",
                style = "cursor: help;",
                shinyWidgets::awesomeCheckbox(
                    inputId = ns("show_only_fitted"),
                    label = "Show only fitted",
                    value = FALSE
                )
            )
        }
        load_genes_ui <- div(
            title = "Load a list of genes from a file (CSV/TSV format, one gene per line) to replace the current gene selection",
            style = "cursor: help;",
            fileInput(ns("load_genes"), label = NULL, buttonLabel = "Load genes", multiple = FALSE, accept = c(
                "text/csv",
                "text/comma-separated-values,text/plain",
                "text/tab-separated-values",
                ".csv",
                ".tsv"
            ))
        )
        include_metadata_ui <- div(
            title = "Include metadata annotations in the downloaded matrix file",
            style = "cursor: help;",
            shinyWidgets::awesomeCheckbox(
                inputId = ns("include_metadata"),
                label = "Include metadata",
                value = FALSE
            )
        )
    }

    list(
        uiOutput(ns("apply_heatmap_changes_ui")),
        tags$hr(),
        uiOutput(ns("reset_zoom_ui")),
        div(
            title = "Choose what happens when you drag to select an area on the heatmap: 'Zoom' will zoom into the selected region, 'Select' will copy the selected metacells to clipboard for further analysis.",
            style = "cursor: help;",
            shinyWidgets::radioGroupButtons(
                inputId = ns("brush_action"),
                label = "Brush action:",
                choices = c("Zoom", "Select"),
                selected = "Zoom",
                size = "sm",
                justified = TRUE
            )
        ),
        uiOutput(ns("mat_value_ui")),
        uiOutput(ns("copy_metacells_ui")),
        tags$hr(),
        uiOutput(ns("cell_type_list")),
        uiOutput(ns("metadata_list")),
        div(
            title = "When enabled, metacells are grouped by cell type first, then ordered by other criteria. When disabled, ordering is based solely on the selected metadata variable or by hierarchical clustering.",
            style = "cursor: help;",
            checkboxInput(ns("force_cell_type"), "Force cell type", value = TRUE)
        ),
        div(
            title = "Choose how to order cell types within the heatmap. 'Hierarchical-Clustering' uses expression similarity, 'Colors table' uses the cell type color order, or select a metadata variable.",
            style = "cursor: help;",
            shinyWidgets::virtualSelectInput(ns("metadata_order_cell_type_var"), "Order cell types by", choices = NULL, selected = NULL, multiple = FALSE, search = TRUE)
        ),
        div(
            title = "Choose how to order metacells within the heatmap. 'Hierarchical-Clustering' puts metacells with similar expression of the heatmap's genes next to each other, or select a metadata variable to order by its values, which are then shown below the heatmap. Metacells of the same category are ordered by the clustering. With 'Force cell type', this is the order within each cell type.",
            style = "cursor: help;",
            shinyWidgets::virtualSelectInput(ns("metadata_order_var"), "Order by", choices = NULL, selected = NULL, multiple = FALSE, search = TRUE)
        ),
        div(
            title = "Filter the heatmap by categorical metadata variables like treatment, condition, batch, etc. Enable this option, select a categorical field, choose values to include, then click 'Update Heatmap'.",
            style = "cursor: help;",
            checkboxInput(ns("enable_categorical_filter"), "Enable categorical filtering", value = FALSE)
        ),
        uiOutput(ns("categorical_filter_ui")),
        tags$hr(),
        ...,
        highlight_genes_ui,
        div(
            title = "List of genes currently displayed in the heatmap. Select genes here to highlight them or remove them from the display.",
            style = "cursor: help;",
            selectInput(
                ns("selected_marker_genes"),
                "Genes",
                choices = NULL,
                selected = NULL,
                multiple = TRUE,
                size = 30,
                selectize = FALSE
            )
        ),
        remove_genes_ui,
        update_genes_ui,
        max_gene_num_ui,
        add_genes_ui,
        use_de_genes_ui,
        show_only_fitted_ui,
        include_lateral_ui,
        include_noisy_ui,
        tags$hr(),
        load_genes_ui,
        div(
            title = "Download the current list of genes as a text file for later use",
            style = "cursor: help; display: inline-block;",
            downloadButton(ns("download_genes"), "Save genes", align = "center", style = "margin: 5px 5px 5px 15px; ")
        ),
        uiOutput(ns("copy_genes_button")),
        tags$hr(),
        include_metadata_ui,
        div(
            title = "Download the heatmap matrix data as a CSV file. Use 'Include metadata' checkbox above to include annotations.",
            style = "cursor: help; display: inline-block;",
            downloadButton(ns("download_matrix"), "Download matrix", align = "center", style = "margin: 5px 5px 5px 15px; ")
        )
    )
}

# About: the expression of two genes, which needs the expression matrix. That takes seconds to read for a large project (the
# app usually opens on this tab, before it is read), so it is drawn after the 2D projection is shown.
previous_about_scatter_plot <- function(output, session, dataset, metacell_types, cell_type_colors, globals) {
    projection_shown <- reactiveVal(FALSE)
    observe({
        req(session$clientData[[paste0("output_", session$ns("about_2d_plot"), "_width")]] > 0)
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
    ) %>% bindCache(req(projection_shown()), req_plot_size(), dataset(), metacell_types(), cell_type_colors(), globals$expr_percent, sizePolicy = plot_size_policy)
}

# Cell types: checkboxes, where the new look has pickers
previous_cell_type_checkboxes <- function(ns, on_x_axis, cell_types, selected) {
    if (!on_x_axis) {
        return(div(
            title = "Filter the analysis to include only specific cell types when using metadata on X-axis. This controls which cell types contribute to each metadata category.",
            style = "cursor: help;",
            checkboxGroupInput(ns("cell_type_filter"),
                "Filter by cell types:",
                choices = cell_types,
                selected = selected
            )
        ))
    }
    tagList(
        div(
            title = "Select which cell types to include in the analysis. Deselecting cell types will exclude them from the visualization.",
            style = "cursor: help;",
            checkboxGroupInput(ns("boxplot_cell_types"),
                "Cell types:",
                choices = cell_types,
                selected = selected
            )
        ),
        div(
            style = "margin-top: 5px;",
            div(
                title = "Select all available cell types",
                style = "cursor: help; display: inline-block;",
                actionButton(ns("select_all_cell_types"), "Select All", size = "xs", style = "margin-right: 5px;")
            ),
            div(
                title = "Deselect all cell types",
                style = "cursor: help; display: inline-block;",
                actionButton(ns("clear_all_cell_types"), "Clear All", size = "xs")
            )
        )
    )
}

previous_category_checkboxes <- function(ns, categories) {
    tagList(
        div(
            title = "Select which specific categories from the metadata variable to include in the plot. Useful for comparing specific subsets.",
            style = "cursor: help;",
            checkboxGroupInput(ns("x_axis_categories"),
                "Select categories to plot:",
                choices = as.character(categories),
                selected = as.character(categories)
            )
        ),
        div(
            style = "margin-bottom: 5px;",
            div(
                title = "Select all available categories",
                style = "cursor: help; display: inline-block;",
                actionButton(ns("select_all_categories"), "Select All", size = "xs", style = "margin-right: 5px;")
            ),
            div(
                title = "Deselect all categories",
                style = "cursor: help; display: inline-block;",
                actionButton(ns("clear_all_categories"), "Clear All", size = "xs")
            )
        )
    )
}

previous_confusion_color_by <- function(ns) {
    div(
        title = "Choose normalization for the confusion matrix: 'X axis' shows proportions within each X category, 'Y axis' shows proportions within each Y category.",
        style = "cursor: help;",
        shinyWidgets::prettyRadioButtons(
            ns("confusion_color_by"),
            label = "Normalize by:",
            choices = c("X axis", "Y Axis"),
            inline = TRUE,
            status = "danger",
            fill = TRUE
        )
    )
}

# The "Select All" and "Clear All" buttons of the checkboxes
previous_select_all_observers <- function(input, session, dataset, metacell_types, cell_type_colors) {
    observeEvent(input$select_all_cell_types, {
        req(metacell_types())
        cell_types <- cell_types_in_order(cell_type_colors(), metacell_types()$cell_type)
        updateCheckboxGroupInput(session, "boxplot_cell_types", selected = as.character(cell_types))
    })

    observeEvent(input$clear_all_cell_types, {
        updateCheckboxGroupInput(session, "boxplot_cell_types", selected = character(0))
    })

    observeEvent(input$select_all_categories, {
        req(input$x_axis_metadata_var)
        metadata <- get_mc_data(dataset(), "metadata")
        req(metadata)
        req(input$x_axis_metadata_var %in% colnames(metadata))

        categories <- unique(metadata[[input$x_axis_metadata_var]])
        categories <- categories[!is.na(categories)]
        updateCheckboxGroupInput(session, "x_axis_categories", selected = as.character(categories))
    })

    observeEvent(input$clear_all_categories, {
        updateCheckboxGroupInput(session, "x_axis_categories", selected = character(0))
    })
}

# Heatmaps: the controls of the zoom and of the selected metacells in the sidebar
previous_heatmap_sidebar_reactives <- function(input, output, ns, metacell_filter, selected_metacells, copy_metacells) {
    output$reset_zoom_ui <- renderUI({
        div(
            title = "Reset the heatmap zoom to show all metacells and genes",
            style = "cursor: help;",
            shinyWidgets::actionGroupButtons(ns("reset_zoom"), labels = "Reset zoom", size = "sm")
        )
    })

    output$copy_metacells_ui <- renderUI({
        div(
            title = "Copy all currently visible metacells to the clipboard for use in other tabs",
            style = "cursor: help;",
            shinyWidgets::actionGroupButtons(ns("copy_metacells"), labels = "Copy metacells", size = "sm")
        )
    })

    observe({
        shinyjs::toggle(
            id = "reset_zoom_ui",
            condition = !is.null(metacell_filter()) && length(metacell_filter()) > 0
        )
        shinyjs::toggle(
            id = "copy_metacells_ui",
            condition = !is.null(selected_metacells()) &&
                length(selected_metacells()) > 0 &&
                !is.null(input$brush_action) &&
                input$brush_action == "Select"
        )
    })

    observeEvent(input$reset_zoom, metacell_filter(NULL))
    observeEvent(input$copy_metacells, copy_metacells())
}

previous_mat_value_input <- function(ns) {
    div(
        title = "'Global' shows enrichment calculated from all metacells in dataset. 'Local' recalculates enrichment using only visible metacells (useful when zoomed or filtered).",
        style = "cursor: help;",
        shinyWidgets::radioGroupButtons(
            inputId = ns("mat_value"),
            label = "Enrichment type:",
            choices = c("Global", "Local"),
            selected = "Global",
            size = "sm",
            justified = TRUE
        )
    )
}

previous_atlas_gene_gene_axes <- function(ns) {
    shinydashboardPlus::accordion(
        id = ns("gene_gene_atlas_accordion"),
        shinydashboardPlus::accordionItem(
            title = "Select axes",
            div(
                title = "Choose what to display on the X-axis for the atlas comparison plot",
                style = "cursor: help;",
                previous_axis_selector("atlas_x_axis", "Gene", ns)
            ),
            div(
                title = "Choose what to display on the Y-axis for the atlas comparison plot",
                style = "cursor: help;",
                previous_axis_selector("atlas_y_axis", "Gene", ns)
            ),
            div(
                title = "Choose how to color points in the atlas comparison plot",
                style = "cursor: help;",
                previous_axis_selector("atlas_color_by", "Metadata", ns)
            )
        )
    )
}
