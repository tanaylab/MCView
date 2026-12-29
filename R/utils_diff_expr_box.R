# What a differential expression plot compares: metacells, cell types or groups of metacells, and which ones
comparison_controls <- function(ns, choices = c("MCs", "Types", "Groups"), selected = "Types") {
    plot_controls(
        div(
            class = "mcv-control",
            title = paste0(
                "'MCs' compares individual metacells, 'Types' compares cell types, and 'Groups' compares groups of metacells that you select",
                if ("Metadata" %in% choices) ". 'Metadata' compares the metacells of two categories of a metadata field, e.g. of two conditions"
            ),
            comparison_mode(ns, choices, selected)
        ),
        if ("Metadata" %in% choices) uiOutput(ns("metadata_select"), class = "mcv-comparison"),
        div(
            class = "mcv-comparison",
            uiOutput(ns("metacell1_select")),
            actionButton(ns("switch_metacells"), "Switch", title = "Swap A and B"),
            uiOutput(ns("metacell2_select"))
        )
    )
}

comparison_mode <- function(ns, choices, selected) {
    shinyWidgets::radioGroupButtons(inputId = ns("mode"), label = "Compare", choices = choices, selected = selected)
}

diff_expr_box <- function(ns,
                          id,
                          title = "Differential expression",
                          choices = c("MCs", "Types"),
                          selected = "Types",
                          ...) {
    if (!is_new_look()) {
        return(previous_diff_expr_box(ns, id, title, choices, selected, ...))
    }
    generic_box(
        id = ns(id),
        title = title,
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
            checkboxInput(ns("filter_by_clipboard"), "Filter by clipboard", value = FALSE)
        ),
        comparison_controls(ns, choices, selected),
        ...,
        shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("plot_mc_mc_gene_scatter"))
        ),
        checkboxInput(ns("show_diff_expr_table"), "Show table", value = FALSE),
        DT::DTOutput(ns("diff_expr_table"))
    )
}

diff_expr_outputs <- function(input, output, session, dataset, metacell_types, cell_type_colors, gene_modules, globals, ns, source_suffix, dragmode = NULL, plotly_buttons = c("select2d", "lasso2d", "hoverClosestCartesian", "hoverCompareCartesian", "toggleSpikelines"), groupA = NULL, groupB = NULL) {
    metacell_names <- metacell_names_reactive(dataset)
    metacell_colors <- metacell_colors_reactive(dataset, metacell_names, metacell_types, cell_type_colors)

    metacell_selectors(input, output, session, dataset, ns, metacell_names, metacell_colors, metacell_types, cell_type_colors)
    group_selectors(input, output, session, dataset, ns, groupA, groupB, metacell_types, cell_type_colors, globals)

    mc_mc_gene_scatter_df <- mc_mc_gene_scatter_df_reactive(dataset, input, output, session, metacell_types, cell_type_colors, globals)

    diff_expr_switch_metacells(dataset, input, output, session)
    warn_empty_clipboard_filter(input, globals)

    output$plot_mc_mc_gene_scatter <- render_mc_mc_gene_plotly(input, output, session, ns, dataset, globals, gene_modules, mc_mc_gene_scatter_df, metacell_names, cell_type_colors, source_suffix = source_suffix, dragmode = dragmode, plotly_buttons = plotly_buttons)

    output$diff_expr_table <- render_mc_mc_gene_diff_table(input, output, session, ns, dataset, mc_mc_gene_scatter_df)
}
