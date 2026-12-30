#' @importFrom rclipboard rclipboardSetup rclipButton
heatmap_box <- function(id,
                        title = "Heatmap",
                        fold_change_range = c(-3, 3),
                        midpoint = 0,
                        low_color = "blue",
                        mid_color = "white",
                        high_color = "red",
                        highlight_color = if (is_new_look()) "#b45309" else "#fba236", # (on white, 5:1 in the new look)
                        gene_select_label = "Select on double-click (gene)",
                        gene_select_choices = c("X axis", "Y axis"),
                        legend_width = 2,
                        height = heatmap_height(),
                        find_gene = TRUE,
                        note = NULL) { # what the values are, beside the controls (in the new look)
    ns <- NS(id)
    tagList(
        # Setup clipboard functionality
        rclipboard::rclipboardSetup(),
        div(
            generic_box(
                id = ns("heatmap_box"),
                title = span(
                    title,
                    actionButton(
                        ns("show_help"),
                        icon = icon("question-circle"),
                        label = "",
                        class = "btn-link",
                        style = "padding: 0 0 0 0; color: inherit; font-size: 16px; background: transparent; border: none;"
                    ),
                    uiOutput(ns("shown_metacells"), inline = TRUE),
                    uiOutput(ns("brushed_metacells"), inline = TRUE)
                ),
                status = "primary",
                solidHeader = TRUE,
                collapsible = TRUE,
                closable = FALSE,
                width = 12,
                height = height,
                sidebar = plot_box_sidebar(
                    startOpen = FALSE,
                    id = ns("heatmap_sidebar"),
                    div(
                        title = "Show only metacells that are currently in the clipboard (copied from other views or selections)",
                        style = "cursor: help;",
                        checkboxInput(ns("filter_by_clipboard"), "Filter by clipboard", value = FALSE)
                    ),
                    div(
                        title = "Set the range of fold-change values displayed in the heatmap. Values outside this range will be clipped to the min/max colors.",
                        style = "cursor: help;",
                        shinyWidgets::numericRangeInput(ns("lfp_range"), "Fold change range", fold_change_range, width = "80%", separator = " to ")
                    ),
                    div(
                        title = "The fold-change value that corresponds to the neutral (mid) color. Usually 0 for log fold-change data.",
                        style = "cursor: help;",
                        numericInput(ns("midpoint"), "Midpoint", midpoint)
                    ),
                    div(
                        title = "Color for low/negative fold-change values",
                        style = "cursor: help;",
                        colourpicker::colourInput(ns("low_color"), "Low color", low_color)
                    ),
                    div(
                        title = "Color for high/positive fold-change values",
                        style = "cursor: help;",
                        colourpicker::colourInput(ns("high_color"), "High color", high_color)
                    ),
                    div(
                        title = "Color for neutral fold-change values (around the midpoint)",
                        style = "cursor: help;",
                        colourpicker::colourInput(ns("mid_color"), "Mid color", mid_color)
                    ),
                    div(
                        title = "Show or hide the color legend and cell type legend to the right of the heatmap",
                        style = "cursor: help;",
                        checkboxInput(ns("plot_legend"), "Show legend", value = TRUE)
                    ),
                    div(
                        title = "Show cell type color legend in the legend panel",
                        style = "cursor: help;",
                        checkboxInput(ns("plot_cell_type_legend"), "Show cell type legend", value = TRUE)
                    ),
                    div(
                        title = "Show gene category legend (lateral, noisy, highlighted genes) in the legend panel",
                        style = "cursor: help;",
                        checkboxInput(ns("plot_genes_legend"), "Show genes legend", value = config$show_heatmap_genes_legend %||% TRUE)
                    ),
                    div(
                        title = "Color used to highlight selected genes in the heatmap",
                        style = "cursor: help;",
                        colourpicker::colourInput(ns("highlight_color"), "Gene highlight color", highlight_color)
                    ),
                    div(
                        title = "Width of the legend panel (in grid units from 1-11). Larger values make the legend wider and the heatmap narrower.",
                        style = "cursor: help;",
                        numericInput(ns("legend_width"), "Legend width", min = 1, max = 11, step = 1, value = legend_width)
                    ),
                    div(
                        title = "Choose which axis (X or Y) will receive the gene when you double-click on a gene in the heatmap. This allows you to quickly set up gene-gene comparisons.",
                        style = "cursor: help;",
                        shinyWidgets::prettyRadioButtons(
                            inputId = ns("gene_select"),
                            label = gene_select_label,
                            choices = gene_select_choices,
                            inline = TRUE,
                            status = "danger",
                            fill = TRUE
                        )
                    ),
                    div(
                        title = "Choose which slot (A or B) will receive the metacell when you double-click on a metacell in the heatmap. This allows you to quickly set up metacell comparisons.",
                        style = "cursor: help;",
                        shinyWidgets::prettyRadioButtons(
                            inputId = ns("metacell_select"),
                            label = "Select on double-click (metacell)",
                            choices = c("Metacell A", "Metacell B"),
                            inline = TRUE,
                            status = "danger",
                            fill = TRUE
                        )
                    )
                ),
                if (is_new_look()) {
                    plot_controls(
                        div(
                            class = "mcv-control",
                            title = "What dragging over the heatmap does: 'Zoom' shows only these metacells, and 'Select' selects them, to copy them to the clipboard.",
                            shinyWidgets::radioGroupButtons(ns("brush_action"), "Drag to", choices = c("Zoom", "Select"), selected = "Zoom")
                        ),
                        if (find_gene) {
                            div(
                                class = "mcv-control",
                                title = "Marks the row of a gene. A gene that is not in the heatmap can be added to it.",
                                div(class = "mcv-find-gene", shinyWidgets::virtualSelectInput(ns("find_gene"), "Find a gene", choices = c(), multiple = FALSE, autoSelectFirstOption = FALSE, search = TRUE, markSearchResults = TRUE, searchByStartsWith = TRUE, placeholder = "Choose a gene", dropboxWrapper = "body"))
                            )
                        },
                        uiOutput(ns("mat_value_ui"), class = "mcv-control"),
                        if (!is.null(note)) p(class = "mcv-heatmap-note", note)
                    )
                },
                uiOutput(ns("plotting_area"))
            )
        )
    )
}

heatmap_sidebar <- function(id, ..., show_fitted_filter = FALSE) {
    if (!is_new_look()) {
        return(previous_heatmap_sidebar(id, ..., show_fitted_filter = show_fitted_filter))
    }
    ns <- NS(id)
    show_only_fitted_ui <- NULL
    if (config$light_version) {
        remove_genes_ui <- NULL
        add_genes_ui <- NULL
        load_genes_ui <- NULL
        highlight_genes_ui <- NULL
        include_metadata_ui <- NULL
        choose_genes_ui <- tagList(...)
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
            checkboxInput(ns("include_lateral"), "Include lateral", value = TRUE)
        )
        include_noisy_ui <- div(
            title = "Include noisy genes (genes that were marked, when the metacells were computed, as ones that can vary a lot within a metacell) in the gene selection. Click 'Update genes' after changing this setting.",
            style = "cursor: help;",
            checkboxInput(ns("include_noisy"), "Include noisy", value = TRUE)
        )
        if (show_fitted_filter) {
            show_only_fitted_ui <- div(
                title = "Show only fitted genes in the gene selection. Click 'Update genes' after changing this setting.",
                style = "cursor: help;",
                checkboxInput(ns("show_only_fitted"), "Show only fitted", value = FALSE)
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
            checkboxInput(ns("include_metadata"), "Include metadata", value = FALSE)
        )
        choose_genes_ui <- sidebar_section(
            "Update genes",
            ...,
            show_only_fitted_ui,
            include_lateral_ui,
            include_noisy_ui,
            max_gene_num_ui,
            update_genes_ui,
            use_de_genes_ui
        )
    }

    list(
        uiOutput(ns("apply_heatmap_changes_ui")),
        uiOutput(ns("cell_type_list")),
        uiOutput(ns("metadata_list")),
        sidebar_section(
            "Order",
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
            )
        ),
        sidebar_section(
            "Filter by metadata",
            div(
                title = "Filter the heatmap by categorical metadata variables like treatment, condition, batch, etc. Enable this option, select a categorical field, choose values to include, then click 'Update Heatmap'.",
                style = "cursor: help;",
                checkboxInput(ns("enable_categorical_filter"), "Enable categorical filtering", value = FALSE)
            ),
            uiOutput(ns("categorical_filter_ui"))
        ),
        sidebar_section(
            "Genes in the heatmap",
            add_genes_ui,
            div(
                title = "List of genes currently displayed in the heatmap. Select genes here to highlight them or remove them from the display.",
                style = "cursor: help;",
                selectInput(
                    ns("selected_marker_genes"),
                    "Genes",
                    choices = NULL,
                    selected = NULL,
                    multiple = TRUE,
                    size = 15,
                    selectize = FALSE
                )
            ),
            highlight_genes_ui,
            remove_genes_ui
        ),
        choose_genes_ui,
        sidebar_section(
            "Save and load",
            load_genes_ui,
            div(
                title = "Download the current list of genes as a text file for later use",
                downloadButton(ns("download_genes"), "Save genes")
            ),
            uiOutput(ns("copy_genes_button")),
            include_metadata_ui,
            div(
                title = "Download the heatmap matrix data as a CSV file. Use 'Include metadata' checkbox above to include annotations.",
                downloadButton(ns("download_matrix"), "Download matrix")
            )
        )
    )
}

heatmap_matrix_reactives <- function(ns, input, output, session, dataset, metacell_types, cell_type_colors, globals, markers, lfp_range, mode, metacell_filter, mat) {
    # separate observers, so that changing the markers or the checkboxes below doesn't reset
    # the order inputs (which recomputes the heatmap)
    observe({
        choices <- markers()
        if (!is.null(choices)) {
            names(choices) <- gene_label(choices, dataset())
            updateSelectInput(session, "selected_marker_genes", choices = choices)
        }
    })

    observe({
        # (the columns of the Outliers heatmap are cells, which have no metadata)
        categorical_fields <- if (mode != "Outliers") dataset_metadata_fields_categorical(dataset())
        shinyWidgets::updateVirtualSelect(session = session, inputId = "metadata_order_var", choices = c("Hierarchical-Clustering", dataset_metadata_fields_numeric(dataset()), categorical_fields), selected = "Hierarchical-Clustering")
        shinyWidgets::updateVirtualSelect(session = session, inputId = "metadata_order_cell_type_var", choices = c("Hierarchical-Clustering", "Colors table", dataset_metadata_fields_numeric(dataset())), selected = "Hierarchical-Clustering")
    })

    observe({
        shinyjs::toggle(id = "metadata_order_cell_type_var", condition = input$force_cell_type)
        shinyjs::toggle(id = "categorical_filter_ui", condition = input$enable_categorical_filter)
    })

    output$categorical_filter_ui <- renderUI({
        categorical_fields <- dataset_metadata_fields_categorical(dataset())
        if (length(categorical_fields) == 0) {
            return(p("No filterable categorical metadata fields available",
                style = "color: #6c757d; font-style: italic;"
            ))
        }

        tagList(
            shinyWidgets::virtualSelectInput(
                ns("categorical_filter_field"),
                "Filter by categorical variable:",
                choices = categorical_fields,
                selected = categorical_fields[1],
                multiple = FALSE,
                search = TRUE
            ),
            uiOutput(ns("categorical_filter_values_ui"))
        )
    })

    output$categorical_filter_values_ui <- renderUI({
        req(input$categorical_filter_field)

        metadata <- get_mc_data(dataset(), "metadata")
        req(metadata)
        req(input$categorical_filter_field %in% colnames(metadata))

        unique_values <- unique(metadata[[input$categorical_filter_field]])
        # Remove NULL, NA, and empty strings
        unique_values <- unique_values[!is.na(unique_values) & !is.null(unique_values) & unique_values != ""]
        unique_values <- sort(unique_values)

        shinyWidgets::virtualSelectInput(
            ns("categorical_filter_values"),
            "Select values to include:",
            choices = unique_values,
            selected = unique_values,
            multiple = TRUE,
            search = TRUE
        )
    })

    observe({
        if (is.null(markers())) {
            if (config$light_version) {
                max_gene_num <- 100
            } else {
                req(input$max_gene_num)
                max_gene_num <- input$max_gene_num
            }

            initial_markers <- choose_markers(get_marker_genes(dataset(), mode = mode), max_gene_num, dataset = dataset())
            markers(initial_markers)
        }

        lfp_range(input$lfp_range)
    })

    observeEvent(input$load_genes, {
        req(input$load_genes)
        req(input$load_genes$datapath)
        req(input$load_genes$datapath != "")
        new_markers <- utils::read.csv(input$load_genes$datapath, header = FALSE, stringsAsFactors = FALSE)[, 1]
        new_markers <- new_markers[new_markers %in% gene_names(dataset())]
        if (length(new_markers) == 0) {
            showNotification("No valid genes were loaded", type = "warning")
        } else {
            markers(new_markers)
            showNotification(glue("Loaded {length(new_markers)} genes"), type = "message")
        }
    })

    use_de_genes <- function() {
        if (!is.null(globals$significant_genes) && length(globals$significant_genes) > 0) {
            markers(globals$significant_genes)
            showNotification(glue("Updated markers with {length(globals$significant_genes)} significant genes from current Diff. Expression comparison"), type = "message")
        } else {
            showNotification("No significant genes available in the current Diff. Expression comparison.", type = "warning")
        }
    }

    # The comparison is computed by the Diff. Expression tab's server, which starts when that tab is first opened.
    # If it hasn't started, start it and use its genes once they are computed (only shortly after the click, so
    # that the markers don't change long after it).
    de_genes_requested_at <- reactiveVal(NULL)
    observeEvent(input$use_de_genes, {
        if (is.null(globals$significant_genes) && is.function(globals$load_tab)) {
            de_genes_requested_at(Sys.time())
            showNotification("Computing the Diff. Expression comparison...", type = "message")
            globals$load_tab("mc_mc")
        } else {
            use_de_genes()
        }
    })
    observeEvent(globals$significant_genes, {
        req(de_genes_requested_at())
        requested_at <- de_genes_requested_at()
        de_genes_requested_at(NULL)
        req(difftime(Sys.time(), requested_at, units = "secs") < 60)
        use_de_genes()
    })

    observeEvent(input$update_genes, {
        req(metacell_types())
        req(cell_type_colors())
        req(is.null(input$selected_cell_types) || all(input$selected_cell_types %in% c(cell_type_colors()$cell_type, "(Missing)")))

        if (mode == "Markers" && isTRUE(input$mat_value == "Local")) {
            mc_egc <- get_marker_candidates_egc(dataset(), metacells = colnames(mat()))
            markers_df <- calc_marker_genes(mc_egc, genes_per_metacell = 20)
        } else {
            if (!is.null(input$selected_cell_types)) {
                markers_df <- metacell_types() %>%
                    filter(cell_type %in% input$selected_cell_types)
            } else {
                markers_df <- metacell_types()
            }

            if (!is.null(input$use_markers) && input$use_markers) {
                new_markers_df <- get_marker_genes(dataset(), mode = "Markers")
            } else {
                new_markers_df <- get_marker_genes(dataset(), mode = mode)
            }

            if (has_name(new_markers_df, "metacell") && mode != "Outliers") {
                markers_df <- markers_df %>%
                    select(metacell) %>%
                    inner_join(new_markers_df, by = "metacell")
            } else {
                markers_df <- new_markers_df
            }

            if (!is.null(input$filter_by_clipboard) && input$filter_by_clipboard) {
                if (!is.null(globals$clipboard) && length(globals$clipboard) > 0) {
                    markers_df <- markers_df %>%
                        filter(metacell %in% globals$clipboard)
                }
            }
        }

        # the genes that make up metacells with too few markers have no fold
        if (has_name(markers_df, "fp")) {
            markers_df <- markers_df %>% filter(!is.na(fp))
        }

        req(input$max_gene_num)
        if (!is.null(input$include_lateral) && !input$include_lateral) {
            lateral_genes <- get_mc_data(dataset(), "lateral_genes")
            markers_df <- markers_df %>%
                filter(!(gene %in% lateral_genes))
        }
        if (!is.null(input$include_noisy) && !input$include_noisy) {
            noisy_genes <- get_mc_data(dataset(), "noisy_genes")
            markers_df <- markers_df %>%
                filter(!(gene %in% noisy_genes))
        }
        if (!is.null(input$show_only_fitted) && input$show_only_fitted) {
            gene_metadata <- get_mc_data(dataset(), "gene_metadata")

            if (!is.null(gene_metadata)) {
                fitted_genes <- gene_metadata %>%
                    filter(fitted_gene) %>%
                    pull(gene) %>%
                    unique()
                markers_df <- markers_df %>%
                    filter(gene %in% fitted_genes)
            }
        }

        if (nrow(markers_df) == 0) {
            showNotification("No marker genes were found for the chosen metacells", type = "warning")
            return()
        }
        new_markers <- choose_markers(markers_df, input$max_gene_num, dataset = dataset())

        # If we did not choose all the cell types
        if (!is.null(input$selected_cell_types) && length(input$selected_cell_types) != nrow(cell_type_colors())) {
            # TODO: add also genes that are distictive for the specific cell type (although not variable within it)
        }

        markers(new_markers)
    })

    observeEvent(input$remove_genes, {
        req(markers())
        req(genes_are_selected(input$selected_marker_genes))
        new_markers <- markers()[!(markers() %in% input$selected_marker_genes)]
        markers(new_markers)
        shinyWidgets::updateVirtualSelect(session = session, inputId = "genes_to_add", selected = c())
    })

    # choices of the "Add genes" picker of heatmap_sidebar (which the light version doesn't have)
    observe({
        req(!config$light_version)
        if (mode %in% c("Inner", "Outliers", "Stdev")) {
            if (mode == "Inner") {
                mc_fp <- get_mc_data(dataset(), "inner_fold_mat")
            } else if (mode == "Stdev") {
                mc_fp <- get_mc_data(dataset(), "inner_stdev_mat")
            } else {
                mc_fp <- get_mc_data(dataset(), "deviant_fold_mat")
            }
            req(mc_fp)
            gene_choices <- genes_with_folds(mc_fp)
            req(markers)
            gene_choices <- gene_choices[!(gene_choices %in% markers())]
            shinyWidgets::updateVirtualSelect(session = session, inputId = "genes_to_add", choices = gene_choices, selected = character(0))
        } else {
            update_gene_select(session, "genes_to_add", dataset(), plain_names = TRUE)
        }
    })

    observeEvent(input$add_genes, {
        if (length(input$genes_to_add) == 0) {
            showNotification("Please choose the genes to add first, in the box above the button", type = "warning")
            req(FALSE)
        }
        new_markers <- sort(unique(c(markers(), input$genes_to_add)))
        markers(new_markers)
        shinyWidgets::updateVirtualSelect(session = session, inputId = "genes_to_add", selected = character(0))
    })
}


# Whether genes are selected in the "Genes" list, telling the user when none are
genes_are_selected <- function(genes) {
    if (length(genes) == 0) {
        showNotification("Please select genes in the \"Genes\" list first", type = "warning")
        return(FALSE)
    }
    TRUE
}

# Whether the choices of the sidebar (a list like params) differ from params, the ones the heatmap was drawn with.
# A NULL choice is one that this heatmap doesn't have, or that wasn't initialized.
# Cell types that no metacell has (cell_types: the types of the metacells) don't matter.
heatmap_changes_pending <- function(choices, params, cell_types) {
    differ <- function(x, y) !setequal(as.character(x), as.character(y))
    pending <- !is.null(choices$selected_cell_types) && differ(intersect(choices$selected_cell_types, cell_types), intersect(params$selected_cell_types, cell_types))
    pending <- pending || differ(choices$selected_md, params$selected_md)
    pending <- pending || !identical(choices$force_cell_type %||% TRUE, params$force_cell_type %||% TRUE)
    for (order in c("metadata_order_cell_type_var", "metadata_order_var")) {
        pending <- pending || (isTruthy(choices[[order]]) && differ(choices[[order]], params[[order]]))
    }
    pending <- pending || isTRUE(choices$enable_categorical_filter) != isTRUE(params$enable_categorical_filter)
    if (isTRUE(choices$enable_categorical_filter)) {
        pending <- pending || differ(choices$categorical_filter_field, params$categorical_filter_field) ||
            differ(choices$categorical_filter_values, params$categorical_filter_values)
    }
    pending
}

# As high as the window leaves with the header, the title and the controls above it, so that the names of the genes, the
# heatmap and the bar of the cell types below it are seen together
heatmap_height <- function() {
    if (is_new_look()) "calc(max(480px, 100vh - 217px))" else "80vh"
}

# "Find a gene", above the heatmap: highlights the row of a gene, and offers to add a gene that is not in the heatmap
find_gene_reactives <- function(input, session, dataset, markers, highlighted_genes, can_add) {
    observe(update_gene_select(session, "find_gene", dataset(), plain_names = TRUE))
    observeEvent(input$find_gene, ignoreNULL = FALSE, ignoreInit = TRUE, {
        gene <- input$find_gene
        removeNotification(session$ns("gene_not_shown"))
        if (!isTruthy(gene)) {
            highlighted_genes(NULL)
        } else if (gene %in% markers()) {
            highlighted_genes(gene)
        } else {
            highlighted_genes(NULL)
            showNotification(
                glue("{gene} is not in the heatmap."),
                action = if (can_add) actionLink(session$ns("add_found_gene"), "Add it"),
                id = session$ns("gene_not_shown"), type = "warning", duration = 10
            )
        }
    })
    observeEvent(input$add_found_gene, {
        gene <- req(input$find_gene)
        removeNotification(session$ns("gene_not_shown"))
        markers(sort(unique(c(markers(), gene))))
        highlighted_genes(gene)
    })
}

heatmap_reactives <- function(id, dataset, metacell_types, gene_modules, cell_type_colors, globals, markers, lfp_range, mode, genes = NULL, highlighted_genes = NULL, height = heatmap_height()) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns
            metacell_filter <- reactiveVal()
            selected_metacells <- reactiveVal()

            # This input is NULL until it is initialized. Treat that as its default, so
            # that its initialization doesn't recompute the heatmap.
            mat_value <- reactiveVal("Global")
            observe(mat_value(input$mat_value %||% "Global"))

            # Applied parameters for batched heatmap updates
            applied_params <- reactiveVal()

            genes <- genes %||% reactiveVal()
            highlighted_genes <- highlighted_genes %||% reactiveVal()

            observeEvent(input$show_help, {
                showModal(create_heatmap_help_modal(mode))
            })


            # Only Local enrichment depends on the zoom. In Global mode the zoom is applied when plotting
            # (filter_heatmap_by_metacell), so zooming reuses the cached matrix and keeps its column order.
            # A plain function and not a reactive, so that mat() does not depend on the zoom at all in Global mode.
            zoom_metacells <- function() {
                if (mat_value() == "Local") metacell_filter()
            }

            # Only what the matrix depends on, so that it and the heatmap are not computed again (to the same result)
            # when something else changes: the gene modules matter only for the gene modules heatmap, and the
            # metadata to show (selected_md) only adds annotation bars.
            gene_modules_key <- function() {
                if (mode == "Gene modules") gene_modules()
            }
            mat_params <- function() {
                applied_params()[c("selected_cell_types", "force_cell_type", "metadata_order_cell_type_var", "metadata_order_var", "enable_categorical_filter", "categorical_filter_field", "categorical_filter_values")]
            }

            # The metadata fields of the annotation bars: the chosen ones, and the one that orders the metacells
            shown_metadata <- function() {
                order_field <- if (mode != "Outliers") intersect(applied_params()$metadata_order_var, dataset_metadata_fields(dataset()))
                union(applied_params()$selected_md, order_field)
            }

            # A clustering of many metacells is computed in a background process: until it is done mat() stops with a
            # "clustering_running" condition, which leaves the heatmap as being recalculated. This one is then invalidated: it
            # is in the keys of the cached mat() and heatmap, which react only to them, and doesn't change the keys.
            n_clustered <- reactiveVal(0)
            clustering_message <- reactiveVal(NULL) # shown over the heatmap while it waits (see mcview.css)
            output$clustering_message <- renderText(clustering_message())
            clustering_done <- function() {
                n_clustered()
                NULL
            }
            on_clustered <- function() {
                if (!session$isClosed()) {
                    clustering_message(NULL)
                    n_clustered(isolate(n_clustered()) + 1)
                }
            }
            # mat() for an action of the user, telling when the heatmap is not ready
            ready_mat <- function() {
                tryCatch(mat(), clustering_running = function(e) {
                    showNotification("The heatmap is still being computed, please try again when it is shown", type = "warning")
                    stop(e)
                })
            }

            mat <- reactive({
                req(markers())
                req(dataset())
                req(metacell_types())
                req(applied_params())
                req(is.null(applied_params()$selected_cell_types) || all(applied_params()$selected_cell_types %in% c(cell_type_colors()$cell_type, "(Missing)")))

                # the metacells of the clipboard and categorical filters
                filtered_metacells <- NULL
                if (isTRUE(input$filter_by_clipboard) && length(globals$clipboard) > 0) {
                    filtered_metacells <- globals$clipboard
                }
                field <- applied_params()$categorical_filter_field
                values <- applied_params()$categorical_filter_values
                if (isTRUE(applied_params()$enable_categorical_filter) && !is.null(field) && length(values) > 0) {
                    metadata <- get_mc_data(dataset(), "metadata")
                    if (!is.null(metadata) && field %in% colnames(metadata)) {
                        # without the metacells that have a missing or empty value
                        field_values <- metadata[[field]]
                        field_metacells <- metadata$metacell[!is.na(field_values) & field_values != "" & field_values %in% values]
                        filtered_metacells <- intersect(filtered_metacells %||% field_metacells, field_metacells)
                    }
                }

                # Local enrichment is relative to the shown metacells only
                local_metacells <- NULL
                if (mat_value() == "Local") {
                    local_metacells <- zoom_metacells()
                    if (!is.null(filtered_metacells)) {
                        local_metacells <- intersect(local_metacells %||% filtered_metacells, filtered_metacells)
                        if (!any(local_metacells %in% metacell_types()$metacell)) {
                            return(matrix(numeric(0), nrow = length(markers()), ncol = 0, dimnames = list(markers(), NULL)))
                        }
                    }
                }

                m <- tryCatch(get_marker_matrix(
                    dataset(),
                    markers(),
                    applied_params()$selected_cell_types,
                    metacell_types(),
                    cell_type_colors(),
                    gene_modules(),
                    force_cell_type = applied_params()$force_cell_type %||% TRUE,
                    mode = mode,
                    notify_var_genes = TRUE,
                    metadata_order = applied_params()$metadata_order_var %||% "Hierarchical-Clustering",
                    cell_type_metadata_order = applied_params()$metadata_order_cell_type_var,
                    recalc = mat_value() == "Local",
                    metacells = local_metacells,
                    on_clustered = on_clustered
                ), clustering_running = function(e) {
                    clustering_message(glue("Clustering {scales::comma(e$n_metacells)} {if (mode == 'Outliers') 'cells' else 'metacells'}..."))
                    stop(e)
                })

                if (!is.null(filtered_metacells)) {
                    m <- m[, intersect(colnames(m), filtered_metacells), drop = FALSE]
                }

                # Add genes to the matrix if exists
                if (!is.null(genes) && length(genes()) > 0 && !is.null(input$show_genes) && input$show_genes) {
                    m <- add_genes_to_marker_matrix(m, genes(), dataset())
                }

                return(m)
            }) %>% bindCache(id, dataset(), metacell_types(), cell_type_colors(), markers(), gene_modules_key(), mat_params(), genes(), input$show_genes, clipboard_changed(), mode, zoom_metacells(), mat_value(), clustering_done())

            output$download_matrix <- downloadHandler(
                filename = function() {
                    paste("markers_matrix-", Sys.Date(), ".csv", sep = "")
                },
                content = function(file) {
                    m <- ready_mat()
                    m <- m[rev(seq_len(nrow(m))), , drop = FALSE]
                    if (length(metacell_filter()) > 0) {
                        m <- m[, intersect(colnames(m), metacell_filter()), drop = FALSE]
                    }
                    if (input$include_metadata) {
                        metadata <- get_markers_metadata(dataset, shown_metadata(), metacell_types, globals)
                        ct_m <- metacell_types() %>%
                            select(metacell, cell_type) %>%
                            deframe()
                        ct_m <- ct_m[colnames(m)]
                        m <- rbind(m, `Cell type` = ct_m)
                        if (!is.null(metadata)) {
                            metadata_m <- metadata %>%
                                as.data.frame() %>%
                                column_to_rownames("metacell") %>%
                                t()
                            m <- rbind(m, metadata_m[, match(colnames(m), colnames(metadata_m)), drop = FALSE])
                        }
                    }
                    fwrite(
                        m %>%
                            as.data.frame() %>%
                            rownames_to_column("gene"),
                        file,
                        row.names = FALSE
                    )
                }
            )

            output$download_genes <- downloadHandler(
                filename = function() {
                    paste("markers-", Sys.Date(), ".csv", sep = "")
                },
                content = function(file) {
                    fwrite(
                        data.frame(gene = markers()),
                        file,
                        row.names = FALSE,
                        col.names = FALSE
                    )
                }
            )

            # Render copy genes button using utility function
            output$copy_genes_button <- clipboard_copy_button_ui(
                ns, "copy_genes_to_clipboard", markers,
                label = "Copy genes to clipboard",
                style = "margin: 5px 5px 5px 15px;",
                tooltip = "Copy all genes to system clipboard"
            )

            # Handle copy functionality using utility function
            clipboard_copy_button_server(
                input, "copy_genes_to_clipboard", markers,
                message_template = "Copied {count} genes to clipboard"
            )


            heatmap_matrix_reactives(ns, input, output, session, dataset, metacell_types, cell_type_colors, globals, markers, lfp_range, mode, metacell_filter, ready_mat)

            output$cell_type_list <- renderUI({
                div(
                    title = "Select which cell types to show in the heatmap. Only metacells from selected cell types will be displayed. Click 'Update Heatmap' to apply changes.",
                    style = "cursor: help;",
                    cell_type_selector(dataset, ns, id = "selected_cell_types", label = "Cell types", selected = "all", cell_type_colors = cell_type_colors, metacell_types = metacell_types)
                )
            })

            output$metadata_list <- renderUI({
                selected <- default_heatmap_metadata(dataset(), mode)
                div(
                    title = "Select which metadata fields to display as annotations in the heatmap. Selected metadata will appear as colored bars below the heatmap.",
                    style = "cursor: help;",
                    metadata_selector(dataset, ns, id = "selected_md", label = "Metadata", metadata_id = "metadata", selected = selected, additional_fields = "Clipboard")
                )
            })

            # A dataset switch starts the heatmap over, as when the tab is first opened on that dataset. Otherwise the
            # applied cell types are those of the previous dataset, and mat() waits forever for them to all be in
            # cell_type_colors(); so are the zoom and the genes. The gene modules heatmap gets its "markers" (the shown
            # modules) from its picker. Runs before the outputs, so that they don't compute the old parameters.
            observeEvent(dataset(), ignoreInit = TRUE, priority = 1, {
                applied_params(NULL)
                known_cell_types(NULL)
                metacell_filter(NULL)
                selected_metacells(NULL)
                if (mode != "Gene modules") {
                    markers(NULL)
                }
            })

            # The cell types that metacells have, "(Missing)" included: metacells without a cell type are shown
            present_cell_types <- function() {
                types <- all_cell_types(cell_type_colors())
                types[types %in% metacell_types()$cell_type]
            }

            # Initialize applied_params with default values
            observe({
                req(cell_type_colors())
                if (is.null(applied_params())) {
                    all_types <- present_cell_types()
                    applied_params(list(
                        selected_cell_types = all_types,
                        selected_md = default_heatmap_metadata(dataset(), mode),
                        force_cell_type = TRUE,
                        metadata_order_cell_type_var = "Hierarchical-Clustering",
                        metadata_order_var = "Hierarchical-Clustering",
                        enable_categorical_filter = FALSE,
                        categorical_filter_field = NULL,
                        categorical_filter_values = NULL
                    ))
                }
            })

            # Follow annotation edits: a cell type that was renamed, merged or deleted no longer exists, and the
            # heatmap was not drawn until the next "Update Heatmap". Drop such types from the applied ones and add
            # the types that were created since, so that their metacells stay in the heatmap.
            known_cell_types <- reactiveVal(NULL)
            observe({
                req(cell_type_colors())
                req(metacell_types())
                current <- present_cell_types()
                known <- isolate(known_cell_types())
                known_cell_types(current)
                params <- isolate(applied_params())
                if (is.null(params) || is.null(known) || is.null(params$selected_cell_types)) {
                    return()
                }
                applied <- as.character(params$selected_cell_types)
                updated <- c(applied[applied %in% c(current, "(Missing)")], setdiff(current, known))
                if (!identical(updated, applied)) {
                    params$selected_cell_types <- updated
                    applied_params(params)
                }
            })

            # Dynamic UI for apply button
            output$apply_heatmap_changes_ui <- renderUI({
                tagList(
                    actionButton(
                        ns("apply_heatmap_changes"),
                        if (is_new_look()) "Update Heatmap" else "🔄 Update Heatmap",
                        class = if (!is_new_look()) "btn-primary", # (in the new look it stands out when there are changes to apply)
                        style = "font-weight: bold; margin-bottom: 5px; width: 85%;",
                        title = "Click to apply all filtering and display changes from the sidebar."
                    ),
                    shinyjs::hidden(div(id = ns("pending_changes"), style = "margin-left: 15px;", "The choices below are not applied yet"))
                )
            })

            sidebar_params <- reactive({
                selected_md <- input$selected_md
                # NULL both when no field is chosen and before the selector is shown
                if (is.null(selected_md) && !("selected_md" %in% isolate(names(input)))) {
                    selected_md <- default_heatmap_metadata(dataset(), mode)
                }
                list(
                    selected_cell_types = input$selected_cell_types,
                    selected_md = selected_md,
                    force_cell_type = input$force_cell_type %||% TRUE,
                    metadata_order_cell_type_var = input$metadata_order_cell_type_var,
                    metadata_order_var = if (isTruthy(input$metadata_order_var)) input$metadata_order_var else "Hierarchical-Clustering",
                    enable_categorical_filter = input$enable_categorical_filter,
                    categorical_filter_field = input$categorical_filter_field,
                    categorical_filter_values = input$categorical_filter_values
                )
            })

            observe({
                req(applied_params())
                pending <- heatmap_changes_pending(sidebar_params(), applied_params(), metacell_types()$cell_type)
                shinyjs::toggleClass(id = "apply_heatmap_changes", class = if (is_new_look()) "btn-primary btn-warning" else "btn-warning", condition = pending)
                shinyjs::toggle(id = "pending_changes", condition = pending)
            })

            # Observer for apply changes button
            observeEvent(input$apply_heatmap_changes, {
                applied_params(sidebar_params())
                showNotification(glue("Applied changes - updating heatmap..."), type = "message")
            })

            # Why some of the metacells are not shown
            shown_filters <- function() {
                params <- applied_params()
                c(
                    if (!all(metacell_types()$cell_type %in% params$selected_cell_types)) "cell types",
                    if (isTRUE(params$enable_categorical_filter)) params$categorical_filter_field,
                    if (isTRUE(input$filter_by_clipboard) && length(globals$clipboard) > 0) "clipboard",
                    if (length(metacell_filter()) > 0) "zoom"
                )
            }

            # In the title of the box: how many metacells are shown when some are not, and why
            output$shown_metacells <- renderUI({
                req(applied_params())
                zoomed <- length(metacell_filter()) > 0
                reset_zoom <- if (zoomed) actionLink(ns("reset_zoom_title"), "Reset zoom", class = "heatmap-title-link")
                if (mode == "Outliers") { # its columns are cells
                    return(if (is_new_look()) reset_zoom)
                }
                filters <- shown_filters()
                req(length(filters) > 0) # before mat(), which a cached plot doesn't need
                metacells <- colnames(mat())
                if (zoomed) {
                    metacells <- intersect(metacells, metacell_filter())
                }
                req(length(metacells) < nrow(metacell_types()))
                span(
                    style = "font-size: 14px; margin-left: 10px;",
                    glue("{n} of {total} metacells ({filters})", n = scales::comma(length(metacells)), total = scales::comma(nrow(metacell_types())), filters = paste(filters, collapse = ", ")),
                    reset_zoom
                )
            })

            # Next to it: the metacells that were selected with the brush, until they are copied
            output$brushed_metacells <- renderUI({
                req(length(selected_metacells()) > 0, isTRUE(input$brush_action == "Select"))
                span(
                    style = "font-size: 14px; margin-left: 10px;",
                    glue("{n} metacells selected", n = scales::comma(length(selected_metacells()))),
                    actionLink(ns("copy_metacells_title"), "Copy metacells", class = "heatmap-title-link", title = "Copy the selected metacells to the clipboard for use in other tabs")
                )
            })

            warn_empty_clipboard_filter(input, globals)

            output$mat_value_ui <- renderUI({
                if (!is_new_look()) {
                    return(previous_mat_value_input(ns))
                }
                req(mode == "Markers") # the others don't calculate the values from the shown metacells
                div(
                    title = "'Global' shows enrichment calculated from all metacells in dataset. 'Local' recalculates enrichment using only visible metacells (useful when zoomed or filtered).",
                    shinyWidgets::radioGroupButtons(ns("mat_value"), "Enrichment type", choices = c("Global", "Local"), selected = "Global")
                )
            })

            observe({
                shinyjs::toggle(
                    id = "mat_value_ui",
                    condition = (!is.null(metacell_filter()) && length(metacell_filter()) > 0) ||
                        (
                            !is.null(input$selected_cell_types) &&
                                length(input$selected_cell_types) < nrow(cell_type_colors())
                        ) ||
                        isTRUE(applied_params()$enable_categorical_filter) ||
                        (
                            !is.null(input$filter_by_clipboard) &&
                                input$filter_by_clipboard &&
                                !is.null(globals$clipboard) &&
                                length(globals$clipboard) > 0
                        )
                )
            })

            observeEvent(input$reset_zoom_title, metacell_filter(NULL))

            copy_metacells <- function() {
                globals$clipboard <- selected_metacells()
                showNotification(glue("Copied {length(selected_metacells())} metacells to clipboard"))
                selected_metacells(character(0))
            }
            observeEvent(input$copy_metacells_title, copy_metacells())
            if (!is_new_look()) previous_heatmap_sidebar_reactives(input, output, ns, metacell_filter, selected_metacells, copy_metacells)

            # (the rows of the heatmap of the gene modules are modules, and of the other ones genes that have folds)
            if (is_new_look() && mode != "Gene modules") find_gene_reactives(input, session, dataset, markers, highlighted_genes, can_add = mode == "Markers")

            observeEvent(input$highlight_genes, {
                req(genes_are_selected(input$selected_marker_genes))
                highlighted_genes(input$selected_marker_genes)

                showNotification(
                    glue::glue("Highlighted {length(input$selected_marker_genes)} gene(s)"),
                    type = "message"
                )
            })

            observeEvent(input$clear_highlights, {
                highlighted_genes(NULL)
                showNotification("Cleared gene highlights", type = "message")
            })

            output$plotting_area <- renderUI({
                heatmap <- plotOutput(
                    ns("heatmap"),
                    height = height,
                    dblclick = dblclickOpts(ns("heatmap_dblclick"), clip = TRUE),
                    # (clip: the new look also shows the cell type of the bar below the heatmap, see controls.js)
                    hover = hoverOpts(ns("heatmap_hover"), delay = 250, delayType = "debounce", clip = !is_new_look(), nullOutside = !is_new_look()),
                    brush = brushOpts(
                        id = ns("heatmap_brush"),
                        direction = "x",
                        resetOnNew = TRUE,
                        delay = 1000
                    )
                )
                # the hover text is placed relative to the plot
                heatmap <- div(style = "position: relative;", heatmap, uiOutput(ns("hover_info"), style = "pointer-events: none"))

                # (withSpinner() doesn't find a height that is calculated, and adds 400px above the plot)
                spinner_height <- if (is_new_look()) "0px"

                if (!is.null(input$plot_legend) && input$plot_legend) {
                    req(input$legend_width)
                    # The legend gets its share of the row, but at least 180px (150px without the padding, or 30% of
                    # a narrower row), so that the cell type names stay readable in narrow windows. The heatmap takes
                    # the rest of the row.
                    legend_column <- column(
                        width = input$legend_width,
                        style = glue("flex: 0 0 auto; width: max({round(100 * input$legend_width / 12, 4)}%, min(180px, 30%));"),
                        plotOutput(ns("markers_legend"), height = height)
                    )
                    heatmap_column <- column(
                        width = 12 - input$legend_width,
                        style = "flex: 1 1 0; min-width: 0;",
                        heatmap
                    )
                    plots <- shinycssloaders::withSpinner(
                        fluidRow(style = "display: flex;", heatmap_column, legend_column),
                        proxy.height = spinner_height
                    )
                } else {
                    plots <- shinycssloaders::withSpinner(
                        heatmap,
                        proxy.height = spinner_height
                    )
                }
                div(
                    class = "heatmap-area",
                    plots,
                    div(class = "heatmap-message", icon("spinner", class = "fa-spin"), textOutput(ns("clustering_message"), inline = TRUE))
                )
            })

            legend_metadata <- reactive({
                req(applied_params())
                metadata_legend_colors(dataset(), shown_metadata())
            })

            # The cell types in the legend: in the new look only those that are chosen
            legend_cell_types <- function() {
                types <- unique(metacell_types()$cell_type)
                if (is_new_look()) types <- types[types %in% (applied_params()$selected_cell_types %||% types)]
                types
            }

            # The genes legend above the cell types legend, laid out to fit the plot (see heatmap_legend_grob()).
            # The legend is drawn at the proportions of the output rather than at a size of plot_size_policy, so that its text
            # keeps its size and it fills the height of the heatmap. It has twice the pixels of the output (and res), as the
            # letters of such small text are uneven otherwise.
            output$markers_legend <- renderPlot(
                {
                    req(cell_type_colors())
                    req(input$plot_legend)
                    colors <- NULL
                    if (isTRUE(input$plot_cell_type_legend)) {
                        colors <- cell_type_colors() %>% filter(cell_type %in% legend_cell_types())
                    }
                    gene_colors <- NULL
                    if (isTRUE(input$plot_genes_legend)) {
                        gene_colors <- heatmap_gene_label_colors(mode, input$highlight_color)
                    }
                    if (is_new_look()) {
                        return(cowplot::ggdraw(heatmap_legend(colors$cell_type, colors$color, gene_colors, metadata = legend_metadata())))
                    }
                    size <- grDevices::dev.size("in")
                    cowplot::ggdraw(heatmap_legend_grob(colors$cell_type, colors$color, gene_colors, width = size[1], height = size[2], metadata = legend_metadata()))
                },
                res = 2 * 96
            ) %>% bindCache(req_plot_size(), id, dataset(), cell_type_colors(), legend_cell_types(), input$plot_legend, input$plot_cell_type_legend, input$plot_genes_legend, input$highlight_color, legend_metadata(), is_new_look(), sizePolicy = function(dims) pmax(2 * round(dims), 1))

            # We use this reactive in order to invalidate the cache only when input$filter_by_clipboard is TRUE
            clipboard_changed <- reactive({
                if ((!is.null(input$filter_by_clipboard) && input$filter_by_clipboard) || (!is.null(applied_params()) && !is.null(applied_params()$selected_md) && "Clipboard" %in% applied_params()$selected_md)) {
                    return(c(input$filter_by_clipboard, globals$clipboard))
                } else {
                    return(FALSE)
                }
            })

            output$heatmap <- renderPlot(
                {
                    req(dataset())
                    req(lfp_range())
                    req(metacell_types())
                    req(cell_type_colors())
                    req(input$midpoint)
                    req(input$low_color)
                    req(input$high_color)
                    req(input$mid_color)
                    req(input$midpoint > lfp_range()[1])
                    req(input$midpoint < lfp_range()[2])

                    m <- mat()
                    m <- filter_heatmap_by_metacell(m, metacell_filter())
                    # (all that the message depends on is in the key of the cache)
                    validate(need(ncol(m) > 0, no_metacells_message(metacell_types(), cell_type_colors(), shown_filters())))
                    metadata <- get_markers_metadata(dataset, shown_metadata(), metacell_types, globals)

                    req(nrow(m) > 0)
                    gene_colors <- get_gene_colors(
                        rownames(m),
                        lateral_genes = get_mc_data(dataset(), "lateral_genes"),
                        disjoined_genes = get_mc_data(dataset(), "disjoined_genes_no_atlas"),
                        noisy_genes = get_mc_data(dataset(), "noisy_genes")
                    )

                    if (!is.null(genes) && length(genes()) > 0 && !is.null(input$show_genes) && input$show_genes) {
                        gene_colors[!(names(gene_colors) %in% genes())] <- "#012901"
                    }

                    if (!is.null(highlighted_genes) && length(highlighted_genes()) > 0) {
                        valid_genes <- highlighted_genes()[highlighted_genes() %in% names(gene_colors)]

                        if (length(valid_genes) > 0) {
                            gene_colors[valid_genes] <- input$highlight_color
                        }
                    }


                    res <- plot_markers_mat(
                        m,
                        metacell_types(),
                        cell_type_colors(),
                        dataset(),
                        min_lfp = lfp_range()[1],
                        max_lfp = lfp_range()[2],
                        plot_legend = FALSE,
                        high_color = input$high_color,
                        low_color = input$low_color,
                        mid_color = input$mid_color,
                        midpoint = input$midpoint,
                        metadata = metadata,
                        gene_colors = gene_colors,
                        col_names = ncol(m) <= 100,
                        top_cell_type_bar = ncol(m) <= 100,
                        # half of the names at each side, also when there is less than 10 px for each of the names
                        interleave = nrow(m) > 80 || (is_new_look() && 0.8 * 96 * grDevices::dev.size("in")[2] / nrow(m) < 10),
                        vertial_gridlines = mode %in% c("Inner", "Proj", "Stdev"),
                        marked_genes = if (is_new_look() && mode != "Gene modules") intersect(highlighted_genes(), rownames(m)),
                        separate_gtable = TRUE,
                        values_title = heatmap_values_title(mode)
                    )

                    # we are returning the gtable and ggplot object separatly in order to allow shiny to infer positions correctly.
                    return(structure(list(p = res$p, build = res$build, gtable = res$gtable), class = "gt_custom"))
                },
                res = 96
            ) %>% bindCache(req_plot_size(), id, dataset(), metacell_types(), cell_type_colors(), gene_modules_key(), lfp_range(), metacell_filter(), applied_params(), markers(), clipboard_changed(), input$high_color, input$low_color, input$mid_color, input$midpoint, genes(), input$show_genes, highlighted_genes(), input$highlight_color, mat_value(), clustering_done(), is_new_look(), sizePolicy = plot_size_policy)

            observeEvent(input$heatmap_brush, {
                brush_action <- input$brush_action %||% "Zoom"
                m <- filter_heatmap_by_metacell(ready_mat(), metacell_filter())
                range <- max(1, round(input$heatmap_brush$xmin)):min(ncol(m), round(input$heatmap_brush$xmax))
                req(all(range >= 1) && all(range <= ncol(m)))
                metacells <- colnames(m)[range]
                if (brush_action == "Zoom") {
                    metacell_filter(metacells)
                } else if (brush_action == "Select") {
                    selected_metacells(metacells)
                }
            })

            observeEvent(input$heatmap_dblclick, {
                m <- filter_heatmap_by_metacell(ready_mat(), metacell_filter())
                gene <- get_gene_by_heatmap_coord(m, input$heatmap_dblclick$y)
                metacell <- get_metacell_by_heatmap_coord(m, input$heatmap_dblclick$x)
                selected <- glue("{metacell} ({input$metacell_select})")

                if (gene %in% gene_names(dataset())) {
                    if (input$gene_select == "X axis") {
                        globals$selected_gene_x_axis <- gene
                    } else {
                        globals$selected_gene_y_axis <- gene
                    }
                    globals$selected_query_gene <- gene
                    selected <- c(glue("{gene} ({input$gene_select})"), selected)
                }

                if (input$metacell_select == "Metacell A") {
                    globals$selected_metacellA <- metacell
                } else {
                    globals$selected_metacellB <- metacell
                }

                globals$selected_query_metacell <- metacell
                showNotification(glue("Selected for the other tabs: {paste(selected, collapse = ', ')}"))
            })

            output$hover_info <- renderUI({
                req(input$heatmap_hover) # before mat(), which a cached plot doesn't need
                m <- mat()
                req(m)
                req(metacell_types())
                req(cell_type_colors())

                hover <- input$heatmap_hover
                m <- filter_heatmap_by_metacell(m, metacell_filter())
                req(hover$x)
                on_bar <- isTRUE(hover$bar) # a bar of the cell types or of metadata, and not a gene
                gene <- if (on_bar) rownames(m)[1] else get_gene_by_heatmap_coord(m, hover$y)
                metacell <- get_metacell_by_heatmap_coord(m, hover$x)
                value <- m[gene, metacell]

                req(metacell)
                req(gene)

                mcell_stats <- metacell_types() %>%
                    filter(metacell == !!metacell)

                # (the size of the plot is not a reason to show the text again)
                size <- isolate(purrr::map(c("width", "height"), ~ session$clientData[[paste0("output_", ns("heatmap"), "_", .x)]]))
                style <- hover_text_style(hover$coords_css$x, hover$coords_css$y, size[[1]], size[[2]])

                top_genes <- mcell_stats %>%
                    glue::glue_data("{top1_gene} ({round(top1_lfp, digits=2)}), {top2_gene} ({round(top2_lfp, digits=2)})")

                value <- glue("{value_name}: {round(value, digits=2)}", value_name = gsub("\n", " ", heatmap_values_title(mode)))
                cell_type <- glue("Cell type: {htmltools::htmlEscape(mcell_stats$cell_type)}")
                mc_age <- if (has_name(mcell_stats, "mc_age")) glue("Metacell age (E[t]): {round(mcell_stats$mc_age, digits=2)}")
                if (mode == "Outliers") {
                    mcell_tooltip <- c(
                        glue("Gene: {gene_name}", gene_name = gene_label(gene, dataset(), gene_modules())),
                        glue("Cell: {metacell}"),
                        value,
                        glue("Most similar metacell: {mcell_stats$most_similar_metacell}"),
                        cell_type,
                        glue("Top genes: {top_genes}"),
                        mc_age
                    )
                } else {
                    gene_prefix <- "Gene"
                    if (mode == "Gene modules" && !(gene %in% genes())) {
                        gene_prefix <- "Gene module"
                    }

                    gene_name <- gene_label(gene, dataset(), gene_modules())
                    if (mode == "Gene modules") {
                        gene_name <- htmltools::htmlEscape(gene)
                    }

                    mcell_tooltip <- c(
                        glue("{gene_prefix}: {gene_name}"),
                        glue("Metacell: {metacell}"),
                        value,
                        cell_type,
                        glue("Top genes: {top_genes}"),
                        mc_age
                    )

                    metadata <- get_markers_metadata(dataset, shown_metadata(), metacell_types, globals)
                    if (!is.null(metadata)) {
                        mc_md <- metadata %>%
                            filter(metacell == !!metacell) %>%
                            select(-metacell)
                        mcell_tooltip <- c(mcell_tooltip, purrr::map_chr(colnames(mc_md), ~
                            htmltools::htmlEscape(glue("{.x}: {format(mc_md[[.x]][1], digits = 4)}"))))
                    }
                }

                if (on_bar) {
                    # without the gene (the first line) and its value (the third)
                    mcell_tooltip <- mcell_tooltip[-c(1, 3)]
                }

                wellPanel(
                    style = style,
                    HTML(paste(mcell_tooltip, collapse = "<br/>"))
                )
            })
        }
    )
}


#' Print method for "gt_custom" class
#' we are overriding the print function, similiar to the one at shiny/render-plot.R:
#' https://github.com/rstudio/shiny/blob/main/R/render-plot.R
#' in order to provide a separate ggplot_build and gtable objects
#'
#' @param x An object of class "gt_custom"
#'
#' @export print.gt_custom
#' @export
print.gt_custom <- function(x) {
    build <- x$build %||% ggplot_build(x$p)

    grid::grid.newpage()
    grid::grid.draw(x$gtable)

    structure(list(
        build = build,
        gtable = x$gtable
    ), class = "ggplot_build_gtable")
}

# Why a heatmap has no metacells to show. filters: what was chosen (see shown_filters())
no_metacells_message <- function(metacell_types, cell_type_colors, filters) {
    if (!any(metacell_types$cell_type %in% all_cell_types(cell_type_colors))) {
        examples <- function(x) paste(utils::head(unique(as.character(x)), 3), collapse = ", ")
        return(glue(
            "No metacells to show: the cell types of the metacells ({examples(metacell_types$cell_type)}...) are not in the list of ",
            "cell types and colors ({examples(cell_type_colors$cell_type)}...). ",
            "The files metacell_types.tsv and cell_type_colors.tsv of the project don't match."
        ))
    }
    if (length(filters) == 0) {
        return("No metacells to show.")
    }
    glue("No metacells to show with the chosen {paste(filters, collapse = ' and ')}.")
}

# The place of the hover text of a plot of width x height, next to the mouse at x, y (all in pixels of the page): on the
# side with more room. Text below the plot made the page longer, and the heatmap, which was then drawn again, removed it.
hover_text_style <- function(x, y, width, height) {
    left <- x > width / 2
    above <- y > height / 2
    glue(
        "position: absolute; z-index: 100; margin: 0; padding: 10px; width: max-content; max-width: 400px; ",
        "left: {round(x + if (left) -12 else 12)}px; top: {round(y + if (above) -12 else 12)}px; ",
        "transform: translate({if (left) '-100%' else '0'}, {if (above) '-100%' else '0'});"
    )
}

filter_heatmap_by_metacell <- function(m, f) {
    if (!is.null(f) && length(f) > 0) {
        f <- f[f %in% colnames(m)]
        m <- m[, colnames(m) %in% f, drop = FALSE]
    }
    return(m)
}

get_gene_by_heatmap_coord <- function(m, coord) {
    y_coord <- round(coord)
    req(y_coord > 0 & y_coord <= nrow(m))
    return(rownames(m)[y_coord])
}

get_metacell_by_heatmap_coord <- function(m, coord) {
    x_coord <- round(coord)
    req(x_coord > 0 & x_coord <= ncol(m))
    return(colnames(m)[x_coord])
}

# The name of the option of config.yaml with the metadata fields that the heatmaps show at the start
heatmap_metadata_option <- "heatmap_metadata"

# The fields of that option (of the dataset, or of all the datasets) which the dataset has, or NULL
default_heatmap_metadata <- function(dataset, mode = "Markers") {
    fields <- config$datasets[[dataset]][[heatmap_metadata_option]] %||% config[[heatmap_metadata_option]]
    if (length(fields) == 0 || mode == "Outliers") { # the columns of the Outliers heatmap are cells, which have no metadata
        return(NULL)
    }
    fields <- unique(as.character(unlist(fields)))
    metadata <- get_mc_data(dataset, "metadata")
    unknown <- setdiff(fields, c("Clipboard", colnames(metadata)[-1])) # the choices of metadata_selector()
    if (length(unknown) > 0) {
        cli_inform(
            c("!" = "{.field {heatmap_metadata_option}} in config.yaml: dataset {.field {dataset}} has no metadata field{?s} {.val {unknown}}. {?It is/They are} ignored."),
            .frequency = "once", .frequency_id = paste(c("heatmap_metadata", dataset, unknown), collapse = " ")
        )
    }
    fields <- setdiff(fields, unknown)
    if (length(fields) > 0) fields
}

get_markers_metadata <- function(dataset, selected_md, metacell_types, globals) {
    if (length(selected_md) > 0) {
        metadata <- get_mc_data(dataset(), "metadata")
        if (is.null(metadata)) {
            metadata <- metacell_types() %>% select(metacell)
        }
        metadata <- metadata %>%
            mutate(Clipboard = ifelse(metacell %in% globals$clipboard, "selected", "not selected")) %>%
            select(metacell, one_of(selected_md))
    } else {
        metadata <- NULL
    }
    return(metadata)
}
