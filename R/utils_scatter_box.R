scatter_box <- function(ns, id, title = "Gene/Gene", x_selected = "Gene", y_selected = "Gene", color_selected = "Metadata", show_legend = TRUE, collapsed_accordion = TRUE, help = FALSE) {
    if (!is_new_look()) {
        return(previous_scatter_box(ns, id, title, x_selected, y_selected, color_selected, show_legend, collapsed_accordion, help))
    }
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
            checkboxInput(ns("show_legend_scatter"), "Show legend", value = show_legend),
            checkboxInput(ns("filter_by_clipboard_scatter"), "Filter by clipboard", value = FALSE)
        ),
        plot_controls(
            axis_selector("x_axis", "X axis", x_selected, ns),
            actionButton(ns("swap_axes"), NULL, icon = icon("right-left"), class = "mcv-swap", title = "Swap the X and Y axes", `aria-label` = "Swap the X and Y axes"),
            axis_selector("y_axis", "Y axis", y_selected, ns),
            axis_selector("color_by", "Color", color_selected, ns)
        ),
        uiOutput(ns("use_corrected_ui")),
        shinycssloaders::withSpinner(
            plotly::plotlyOutput(ns("plot_gene_gene_mc"))
        ),
        p(class = "mcv-legend-note", "The legend doesn't fit here: put the mouse on a point to see what its color is, or drag the corner of the box to enlarge it.")
    )
}

scatter_box_outputs <- function(input, output, session, dataset, metacell_types, cell_type_colors, gene_modules, globals, ns, plotly_source, plotly_buttons = c("select2d", "lasso2d", "hoverClosestCartesian", "hoverCompareCartesian", "toggleSpikelines"), dragmode = NULL, atlas = FALSE, selected_cell_types = NULL) {
    if (!is.null(selected_cell_types)) {
        observe({
            if (is.null(selected_cell_types())) {
                selected_cell_types(all_cell_types(cell_type_colors()))
            }
        })

        observeEvent(input$apply_cell_types, {
            if (length(input$selected_cell_types) == 0) {
                showNotification("Select at least one cell type.", type = "warning")
            }
            req(input$selected_cell_types)
            selected_cell_types(input$selected_cell_types)
            showNotification("Cell type selection updated", type = "message")
        })

        if (is_new_look()) shown_cell_types(input, output, session, metacell_types, cell_type_colors, selected_cell_types)
    }

    observeEvent(input$swap_axes, {
        axis <- function(axis) list(type = req(input[[glue("{axis}_type")]]), var = req(input[[glue("{axis}_var")]]))
        x <- axis("x_axis")
        y <- axis("y_axis")
        select_axis_gene(session, input, "x_axis", y$var, y$type)
        select_axis_gene(session, input, "y_axis", x$var, x$type)
        if (identical(x$type, y$type)) {
            # the selectors send their new values one after the other, which draws the plots twice: send both at once
            set_value <- function(axis, value) sprintf("Shiny.setInputValue(%s, %s);", jsonlite::toJSON(ns(glue("{axis}_var")), auto_unbox = TRUE), jsonlite::toJSON(value, auto_unbox = TRUE))
            shinyjs::runjs(paste(set_value("x_axis", y$var), set_value("y_axis", x$var)))
        }
    })

    observeEvent(input$filter_by_clipboard_scatter, {
        if (input$filter_by_clipboard_scatter && length(globals$clipboard) == 0) {
            showNotification("The clipboard is empty: all the metacells are shown.", type = "warning")
        }
    })

    output$cell_type_list <- cell_type_selector(dataset, ns, id = "selected_cell_types", label = "Cell types", selected = "all", cell_type_colors = cell_type_colors, metacell_types = metacell_types, apply_button = TRUE)

    render_axis_select_ui("x_axis", "X axis", "x_axis_select", md_choices = dataset_metadata_fields_numeric(dataset()), md_selected = dataset_metadata_fields_numeric(dataset())[1], selected_gene = default_gene1, input = input, output = output, ns = ns, dataset = dataset, gene_modules = gene_modules, session = session, atlas = atlas)

    render_axis_select_ui("y_axis", "Y axis", "y_axis_select", md_choices = dataset_metadata_fields_numeric(dataset()), md_selected = dataset_metadata_fields_numeric(dataset())[2], selected_gene = default_gene2, input = input, output = output, ns = ns, dataset = dataset, gene_modules = gene_modules, session = session, atlas = atlas)

    render_axis_select_ui("color_by", "Color", "color_by_select", md_choices = c("Cell type", "Clipboard", dataset_metadata_fields(dataset())), md_selected = "Cell type", selected_gene = default_gene1, input = input, output = output, ns = ns, dataset = dataset, gene_modules = gene_modules, session = session, atlas = atlas)

    output$use_atlas_limits_ui <- renderUI({
        req(has_atlas(dataset()))
        checkboxInput(ns("use_atlas_limits"), label = "Use atlas limits", value = FALSE)
    })

    output$use_corrected_ui <- renderUI({
        req(has_corrected(dataset()))
        checkboxInput(ns("use_corrected"), label = "Use corrected", value = FALSE)
    })

    observe({
        req(dataset())
        req(input$color_by_var)
        categorical <- is.null(input$color_by_type) || (input$color_by_type == "Metadata" && (!is_numeric_field(get_mc_data(dataset(), "metadata"), input$color_by_var) || input$color_by_var == "Clipboard"))
        if (categorical && !is.null(input$color_by_type)) {
            # (no legend with too many categories, see below)
            n_categories <- scatter_legend_categories(
                input$color_by_type, input$color_by_var, metacell_types(),
                scatter_metadata(dataset(), metacell_types(), globals$clipboard),
                scatter_metacell_filter(input, globals, metacell_types(), selected_cell_types)
            )
            categorical <- is_new_look() || n_categories <= scatter_max_legend_categories
        }
        shinyjs::toggle(id = "show_legend_scatter", condition = categorical)
    })

    # We use this reactive in order to invalidate the cache only when needed
    clipboard_changed <- clipboard_changed_scatter_reactive(input, globals)

    output$plot_gene_gene_mc <- plotly::renderPlotly({
        validate_axis_has_choices(input$x_axis_type, "X axis", dataset_metadata_fields_numeric(dataset()), gene_modules(), "numeric metadata")
        validate_axis_has_choices(input$y_axis_type, "Y axis", dataset_metadata_fields_numeric(dataset()), gene_modules(), "numeric metadata")
        validate_axis_has_choices(input$color_by_type, "color", "Cell type", gene_modules())
        req(input$x_axis_var)
        req(input$y_axis_var)
        req(input$color_by_var)
        req(input$x_axis_type)
        req(input$y_axis_type)
        req(input$color_by_type)
        req(input$gene_gene_point_size)
        req(input$gene_gene_stroke)
        req(!is.null(input$gene_gene_fixed_limits))
        req(axis_vars_ok(dataset(), input, "metadata", gene_modules, atlas = atlas))

        color_var <- input$color_by_var
        if (input$color_by_var == "Cell type") {
            color_var <- NULL
        }

        x_limits <- NULL
        y_limits <- NULL
        if (!is.null(input$use_atlas_limits) && input$use_atlas_limits) {
            req(has_atlas(dataset()))
            if (input$x_axis_type == "Gene") {
                egc_x <- get_gene_egc(input$x_axis_var, dataset(), atlas = TRUE) + egc_epsilon
                x_limits <- c(min(egc_x), max(egc_x))
            }

            if (input$y_axis_type == "Gene") {
                egc_y <- get_gene_egc(input$y_axis_var, dataset(), atlas = TRUE) + egc_epsilon
                y_limits <- c(min(egc_y), max(egc_y))
            }
        }

        metadata <- scatter_metadata(dataset(), metacell_types(), globals$clipboard)
        metacell_filter <- scatter_metacell_filter(input, globals, metacell_types(), selected_cell_types)
        validate(need(is.null(metacell_filter) || length(metacell_filter) > 0, "No metacells to show: none is of the chosen cell types."))

        fig <- plot_mc_scatter(
            dataset(),
            input$x_axis_var,
            input$y_axis_var,
            color_var,
            gene_modules = gene_modules(),
            metadata = metadata,
            x_type = input$x_axis_type,
            y_type = input$y_axis_type,
            color_type = input$color_by_type,
            metacell_types = metacell_types(),
            cell_type_colors = cell_type_colors(),
            point_size = input$gene_gene_point_size,
            stroke = input$gene_gene_stroke,
            plot_text = FALSE,
            x_limits = x_limits,
            y_limits = y_limits,
            fixed_limits = input$gene_gene_fixed_limits,
            xyline = input$gene_gene_xyline %||% FALSE,
            metacell_filter = metacell_filter,
            show_correlation = input$show_correlation,
            correlation_type = input$correlation_type,
            corrected = input$use_corrected %||% FALSE,
            log_labels = input$log_labels %||% FALSE,
            source = plotly_source
        ) %>%
            sanitize_for_WebGL() %>%
            plotly::toWebGL() %>%
            sanitize_plotly_buttons(buttons = plotly_buttons) %>%
            sanitize_plotly_download(globals)

        if (!is.null(dragmode)) {
            fig <- fig %>%
                plotly::layout(dragmode = dragmode)
        }

        # (small enough for the correlation not to reach the buttons of the plot)
        if (is_new_look()) fig$x$layout$title$font$size <- 15

        fig <- keep_zoom(fig, dataset(), atlas, input$x_axis_type, input$x_axis_var, input$y_axis_type, input$y_axis_var, input$use_atlas_limits, input$gene_gene_fixed_limits, input$use_corrected)

        # The legend is below the plot: on its right it took ~40% of the plot's width with long cell
        # type names, and most of it in a narrow box. With many categories (e.g. 40 cell types) it
        # would take most of the plot's height instead, so there is no legend (nor a "Show legend"
        # checkbox in the settings, see above): the hover text of the points has their cell type / value.
        n_categories <- scatter_legend_categories(input$color_by_type, input$color_by_var, metacell_types(), metadata, metacell_filter)
        many_categories <- n_categories > scatter_max_legend_categories
        if (is.null(input$show_legend_scatter) || !input$show_legend_scatter || (many_categories && !is_new_look())) {
            fig <- plotly::hide_legend(fig)
        } else if (many_categories) {
            # in the new look the page shows the legend when the plot is large enough for it (see legend_orientation.js)
            fig <- plotly::layout(fig, legend = list(itemsizing = "constant", tracegroupgap = 0))
            fig$x$autoLegend <- "optional"
        } else {
            fig <- fig %>% plotly::layout(legend = scatter_legend_below)
        }

        if (input$color_by_type %in% c("Gene", "Gene module") || (input$color_by_type == "Metadata" && is_numeric_field(metadata, input$color_by_var))) {
            # This ugly hack is due to https://github.com/ropensci/plotly/issues/1234
            # We need to remove the legend generated by scale_color_identity
            fig$x$data <- fig$x$data %>% purrr::map(~ {
                .x$showlegend <- FALSE
                .x
            })
        }

        return(fig)
    }) %>% bindCache(plotly_source, dataset(), input$x_axis_var, input$x_axis_type, input$y_axis_var, input$y_axis_type, input$color_by_type, input$color_by_var, metacell_types(), cell_type_colors(), if ("Gene module" %in% c(input$x_axis_type, input$y_axis_type, input$color_by_type)) gene_modules(), input$gene_gene_point_size, input$gene_gene_stroke, input$use_atlas_limits, input$gene_gene_fixed_limits, input$gene_gene_xyline, dragmode, plotly_buttons, clipboard_changed(), input$show_legend_scatter, selected_cell_types(), input$show_correlation, input$log_labels, input$correlation_type, input$use_corrected, globals$plotly_format, globals$plotly_width, globals$plotly_height, globals$plotly_scale, globals$expr_percent, is_new_look())
}

# The gene/gene scatter shows no legend for a coloring with more categories than this, unless there is room for it in the
# new look
scatter_max_legend_categories <- 10

# The legend of the gene/gene scatter: a row (or rows) below the plot, under the x axis title
scatter_legend_below <- list(orientation = "h", x = 0, xanchor = "left", y = -0.25, yanchor = "top", itemsizing = "constant")

# The metadata the gene/gene scatter can be colored by, with the clipboard
scatter_metadata <- function(dataset, metacell_types, clipboard) {
    metadata <- get_mc_data(dataset, "metadata")
    if (is.null(metadata)) {
        metadata <- metacell_types %>% select(metacell)
    }
    metadata %>%
        mutate(Clipboard = ifelse(metacell %in% clipboard, "selected", "not selected"))
}

# The metacells shown in the gene/gene scatter (NULL: all of them)
scatter_metacell_filter <- function(input, globals, metacell_types, selected_cell_types = NULL) {
    if (!is.null(input$filter_by_clipboard_scatter) && input$filter_by_clipboard_scatter && length(globals$clipboard) > 0) {
        return(globals$clipboard)
    }
    if (!is.null(selected_cell_types) && length(selected_cell_types()) > 0) {
        return(metacell_types %>%
            filter(cell_type_or_missing(cell_type) %in% selected_cell_types()) %>%
            pull(metacell))
    }
    NULL
}

# The number of entries in the legend of the gene/gene scatter: the cell types or values of a
# categorical metadata field of the metacells it shows (0 for a continuous coloring)
scatter_legend_categories <- function(color_type, color_var, metacell_types, metadata, metacell_filter = NULL) {
    if (is.null(color_type) || color_type != "Metadata" || is.null(color_var)) {
        return(0)
    }
    metacells <- metacell_types$metacell
    if (!is.null(metacell_filter)) {
        metacells <- metacells[metacells %in% metacell_filter]
    }
    if (color_var == "Cell type") {
        return(dplyr::n_distinct(metacell_types$cell_type[metacell_types$metacell %in% metacells]))
    }
    if (is.null(metadata) || !has_name(metadata, color_var) || is_numeric_field(metadata, color_var)) {
        return(0)
    }
    dplyr::n_distinct(metadata[[color_var]][metadata$metacell %in% metacells])
}

# An axis (or the color) of a plot: what kind of value it shows, and which one
axis_selector <- function(axis, label, selected, ns, choices = c("Gene", "Gene module", "Metadata")) {
    plot_control(
        ns(glue("{axis}_type")), label, choices,
        selected = selected,
        shinyWidgets::virtualSelectInput(
            ns(glue("{axis}_var")),
            label,
            choices = c(),
            multiple = FALSE,
            search = TRUE,
            dropboxWrapper = "body",
            markSearchResults = TRUE,
            searchByStartsWith = TRUE
        )
    )
}

# Say why a plot is empty when the dataset has nothing to show on an axis (or as its color)
validate_axis_has_choices <- function(type, axis, metadata_fields, gene_modules, metadata_name = "metadata") {
    if (identical(type, "Metadata")) {
        validate(need(length(metadata_fields) > 0, glue("This dataset has no {metadata_name}. Choose another option for the {axis}.")))
    } else if (identical(type, "Gene module")) {
        validate(need(length(levels(gene_modules$module)) > 0, glue("This dataset has no gene modules (they can be created in the \"Gene modules\" tab). Choose another option for the {axis}.")))
    }
}

axis_vars_ok <- function(dataset, input, md_id, gene_modules, axes = c("x_axis", "y_axis", "color_by"), atlas = FALSE) {
    metadata <- get_mc_data(dataset, md_id, atlas = atlas)
    genes <- gene_names(dataset, atlas = atlas)
    vars_ok <- purrr::map_lgl(axes, function(v) {
        type <- input[[glue("{v}_type")]]
        var <- input[[glue("{v}_var")]]
        if (type == "Metadata" && (var %in% c(colnames(metadata), "None", "Cell type", "Clipboard"))) {
            return(TRUE)
        } else if (type == "Metadata" && atlas && var %in% paste0(colnames(metadata), "_atlas")) {
            return(TRUE)
        } else if (type == "Gene" && var %in% genes) {
            return(TRUE)
        } else if (type == "Gene module" && var %in% levels(gene_modules()$module)) {
            return(TRUE)
        } else if (type == "Cell type") {
            return(TRUE)
        } else {
            return(FALSE)
        }
    })
    return(all(vars_ok))
}

scatter_selectors <- function(ns, dataset, input, output, session, prefix = "gene_gene", plot_id = "plot_gene_gene_mc", atlas = FALSE) {
    output[[glue("{prefix}_log_labels_ui")]] <- renderUI({
        checkboxInput(ns("log_labels"), "Log2", value = default_scatters_log_labels(dataset()))
    })

    output[[glue("{prefix}_point_size_ui")]] <- point_size_input(input, session, dataset, glue("{prefix}_point_size"), plot_id, function(width, height) {
        initial_scatters_point_size(dataset(), width, height, atlas = atlas)
    })

    output[[glue("{prefix}_stroke_ui")]] <- renderUI({
        numericInput(ns(glue("{prefix}_stroke")), label = "Stroke width", value = initial_scatters_stroke(dataset()), min = 0, max = 3, step = 0.01)
    })

    output[[glue("{prefix}_fixed_limits_ui")]] <- renderUI({
        checkboxInput(ns(glue("{prefix}_fixed_limits")), label = "X axis limits = Y axis limits", value = FALSE)
    })

    output[[glue("{prefix}_xyline_ui")]] <- renderUI({
        checkboxInput(ns(glue("{prefix}_xyline")), label = "Show X = Y line", value = FALSE)
    })
}

render_axis_select_ui <- function(axis, title, output_id, md_choices, md_selected, selected_gene, ns, input, output, dataset, gene_modules, session, cell_types = NULL, cell_type_selected = NULL, atlas = FALSE) {
    # the callers compute these from dataset(): evaluate them on every update, so that they follow a
    # dataset switch (an argument is evaluated only once)
    md_choices <- rlang::enquo(md_choices)
    md_selected <- rlang::enquo(md_selected)
    cell_types <- rlang::enquo(cell_types)
    observe({
        req(input[[glue("{axis}_type")]])
        # what was chosen for the axis from elsewhere, e.g. from a list of correlated genes (see select_axis_gene())
        chosen <- session$userData$axis_genes[[session$ns(axis)]]
        session$userData$axis_genes[[session$ns(axis)]] <- NULL
        if (input[[glue("{axis}_type")]] == "Metadata") {
            shinyWidgets::updateVirtualSelect(
                session = session,
                inputId = glue("{axis}_var"),
                # (NULL would leave the previous choices, e.g. the genes)
                choices = rlang::eval_tidy(md_choices) %||% character(0),
                selected = chosen %||% rlang::eval_tidy(md_selected),
                label = title
            )
        } else if (input[[glue("{axis}_type")]] == "Gene") {
            update_gene_select(session, glue("{axis}_var"), dataset(), selected = chosen %||% selected_gene, label = title, atlas = atlas)
        } else if (input[[glue("{axis}_type")]] == "Gene module") {
            # keep the chosen module when the modules are edited
            modules <- levels(gene_modules()$module)
            current <- chosen %||% isolate(input[[glue("{axis}_var")]])
            shinyWidgets::updateVirtualSelect(
                session = session,
                inputId = glue("{axis}_var"),
                choices = modules,
                selected = if (length(current) == 1 && current %in% modules) current else modules[1],
                label = title
            )
        } else if (input[[glue("{axis}_type")]] == "Cell type") {
            types <- rlang::eval_tidy(cell_types)
            req(types)
            shinyWidgets::updateVirtualSelect(
                session = session,
                inputId = glue("{axis}_var"),
                choices = types,
                selected = keep_selected(isolate(input[[glue("{axis}_var")]]), types, cell_type_selected %||% types[1]),
                label = title
            )
        }
    })
}
