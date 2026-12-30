#' mc_mc UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_mc_mc_ui <- function(id) {
    if (!is_new_look()) {
        return(previous_mod_mc_mc_ui(id))
    }
    ns <- NS(id)
    tagList(
        fluidRow(
            generic_column(
                width = 6,
                generic_box(
                    title = title_with_help("Diff. Expression", ns, "diff_expr"),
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
                        ),
                        div(
                            title = "Filter analysis to include only metacells currently in the clipboard (copied from other views or selections)",
                            style = "cursor: help;",
                            checkboxInput(ns("filter_by_clipboard"), "Filter by clipboard", value = FALSE)
                        )
                    ),
                    comparison_controls(ns, c("MCs", "Types", "Groups", if (project_has_metadata()) "Metadata")),
                    uiOutput(ns("groups_note")),
                    uiOutput(ns("metadata_note")),
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_mc_mc_gene_scatter"))
                    ),
                    uiOutput(ns("gene_links"), class = "mcv-links"),
                    div(
                        title = "Toggle display of the differential expression results table showing detailed statistics for each gene",
                        style = "cursor: help;",
                        checkboxInput(ns("show_diff_expr_table"), "Show table", value = FALSE)
                    ),
                    DT::DTOutput(ns("diff_expr_table"))
                )
            ),
            generic_column(
                width = 6,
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
                        uiOutput(ns("point_size_ui")),
                        uiOutput(ns("stroke_ui")),
                        uiOutput(ns("edge_distance_ui")),
                        legend_orientation_selector(ns)
                    ),
                    plot_controls(
                        uiOutput(ns("projection_selectors"), class = "mcv-control"),
                        uiOutput(ns("projection_color_selectors"), class = "mcv-control")
                    ),
                    shinycssloaders::withSpinner(
                        plotly::plotlyOutput(ns("plot_mc_proj_2d"))
                    )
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


# (the new look has these controls in the box of the plot)
mod_mc_mc_sidebar_ui <- function(id) {
    if (!is_new_look()) previous_mod_mc_mc_sidebar_ui(id)
}

#' mc_mc Server Function
#'
#' @noRd
mod_mc_mc_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns

            help_observers(input, "diff_expr")

            groupA <- reactiveVal()
            groupB <- reactiveVal()
            # the groups hold metacells of a dataset
            observeEvent(dataset(), ignoreInit = TRUE, {
                groupA(NULL)
                groupB(NULL)
            })

            metacell_names <- metacell_names_reactive(dataset)
            metacell_colors <- metacell_colors_reactive(dataset, metacell_names, metacell_types, cell_type_colors)

            projection_selectors(ns, dataset, output, input, gene_modules, globals, session, weight = 0.6, plot_id = "plot_mc_proj_2d")
            group_selectors(input, output, session, dataset, ns, groupA, groupB, metacell_types, cell_type_colors, globals)
            metacell_selectors(input, output, session, dataset, ns, metacell_names, metacell_colors, metacell_types, cell_type_colors, groupA, groupB)

            metadata_groups <- metadata_comparison(input, output, session, dataset, metacell_types, cell_type_colors, globals)

            mc_mc_gene_scatter_df <- mc_mc_gene_scatter_df_reactive(dataset, input, output, session, metacell_types, cell_type_colors, globals, groupA, groupB, metadata_groups)

            diff_expr_switch_metacells(dataset, input, output, session, groupA, groupB)
            compared_type <- comparison_observer(input, output, session, metacell_types, globals, groupA, groupB)
            warn_empty_clipboard_filter(input, globals)
            mod_mc_mc_globals_observers(input, session, globals)

            output$projection_color_selectors <- renderUI({
                req(input$mode)
                if (input$mode == "MCs") {
                    color_choices <- c("Cell type")
                } else if (input$mode == "Types") {
                    color_choices <- c("Cell type")
                } else if (input$mode %in% c("Groups", "Metadata")) {
                    color_choices <- c("Cell type", "Selected")
                } else {
                    req(FALSE)
                }

                colors <- choice_buttons(ns("color_proj"), "Color by", color_choices)
                if (is_new_look() && length(color_choices) == 1) shinyjs::hidden(colors) else colors
            })

            output$projection_selectors <- renderUI({
                req(input$mode)
                if (input$mode == "MCs") {
                    choices <- c("Metacell A", "Metacell B")
                    label <- "Select on click"
                } else if (input$mode == "Types") {
                    choices <- c("Cell type A", "Cell type B")
                    label <- "Select on click"
                } else if (input$mode == "Groups") {
                    choices <- c("Group A", "Group B")
                    label <- "Select"
                } else if (input$mode == "Metadata") {
                    choices <- c("Category A", "Category B")
                    label <- "Select on click"
                } else {
                    req(FALSE)
                }

                selected <- NULL
                if (input$mode == "MCs" && isTRUE(session$userData$select_metacell_b)) {
                    selected <- "Metacell B"
                    session$userData$select_metacell_b <- NULL
                }
                choice_buttons(ns("proj_select_main"), label, choices, selected = selected)
            })

            # Differential expression
            output$plot_mc_mc_gene_scatter <- render_mc_mc_gene_plotly(input, output, session, ns, dataset, globals, gene_modules, mc_mc_gene_scatter_df, metacell_names, cell_type_colors)

            highest_other <- reactive({
                req(compared_type())
                types <- metacell_types()
                if (isTRUE(input$filter_by_clipboard) && length(globals$clipboard) > 0) {
                    types <- types %>% filter(metacell %in% globals$clipboard)
                }
                calc_highest_other_type(dataset(), compared_type(), types)
            })
            output$diff_expr_table <- render_mc_mc_gene_diff_table(input, output, session, ns, dataset, mc_mc_gene_scatter_df, compared_type = compared_type, highest_other = highest_other)

            if (is_new_look()) clicked_gene_links(input, output, session, dataset, mc_mc_gene_scatter_df)

            # Projection plots
            # The drag mode of the projection (select in the Groups mode), for its cache key: render_2d_plotly()
            # draws with a copy that an observer of priority 0 sets, which the cached plot doesn't depend on.
            # Set after it, so that the key changes only once the plot would be drawn with the new drag mode.
            proj_group_mode <- reactiveVal(FALSE)
            observe(proj_group_mode(isTRUE(input$mode %in% c("Groups", "Group"))), priority = -1)

            # (what "Selected" shows)
            compared_a <- function() if (isTRUE(input$mode == "Metadata")) metadata_groups()$a else groupA()
            compared_b <- function() if (isTRUE(input$mode == "Metadata")) metadata_groups()$b else groupB()

            output$plot_mc_proj_2d <- render_2d_plotly(input, output, session, dataset, metacell_types, cell_type_colors, gene_modules, globals, groupA = compared_a, groupB = compared_b, source = "proj_mc_plot", notify_render = is_new_look()) %>%
                bindCache(
                    "proj_mc_plot", # the projections of other tabs have the same code, other sources and buttons
                    dataset(),
                    input$color_proj,
                    metacell_types(),
                    cell_type_colors(),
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
                    # the groups, shown when coloring by "Selected" in the Groups and Metadata modes
                    if (isTRUE(input$color_proj == "Selected")) list(input$mode, compared_a(), compared_b(), if (isTRUE(input$mode == "Metadata")) metadata_group_names(input)),
                    proj_group_mode(),
                    is_new_look(),
                    globals$mc2d,
                    globals$plotly_format,
                    globals$plotly_width,
                    globals$plotly_height,
                    globals$plotly_scale
                )

            if (is_new_look()) mark_compared_metacells(input, session, dataset, globals)

            diff_expr_auto_update_globals(mc_mc_gene_scatter_df, globals, input, dataset)

            # metacell click observers
            # the pickers have metacells only in the MCs mode: in the Types mode a metacell would clear them
            purrr::walk(
                c("proj_manifold_plot", "md_md_plot", "gene_gene_plot", "proj_metadata_plot", "proj_mc_plot_gene_tab", "gene_time_mc_plot1", "gene_time_mc_plot2"),
                ~ metacell_click_observer(.x, session, enabled = function() isTRUE(input$mode == "MCs"))
            )

            # Output priorities
            # the comparison needs the two pickers, also when another tab started this module (globals$load_tab)
            # while the tab is hidden
            outputOptions(output, "metacell1_select", suspendWhenHidden = FALSE)
            outputOptions(output, "metacell2_select", suspendWhenHidden = FALSE)
            outputOptions(output, "plot_mc_proj_2d", priority = 6)
            outputOptions(output, "plot_mc_mc_gene_scatter", priority = 5)
        }
    )
}

# "A" and "B" at the compared metacells in the 2D projection, in the colors of the axes of the comparison. Without drawing
# the projection again, and again each time it is drawn.
mark_compared_metacells <- function(input, session, dataset, globals) {
    proxy <- plotly::plotlyProxy("plot_mc_proj_2d", session)
    observe({
        req(input$plot_mc_proj_2d_rendered)
        marks <- list()
        if (isTRUE(input$mode == "MCs")) {
            marks <- compared_metacell_marks(globals$mc2d %||% get_mc_data(dataset(), "mc2d"), input$metacell1, input$metacell2)
        }
        plotly::plotlyProxyInvoke(proxy, "relayout", list(annotations = marks))
    })
}

compared_metacell_marks <- function(mc2d, a, b) {
    mark <- function(metacell, label, color, side) {
        i <- match(metacell %||% NA, mc2d$mc_id)
        if (is.na(i)) {
            return(NULL)
        }
        list(
            x = mc2d$mc_x[[i]], y = mc2d$mc_y[[i]], text = paste0("<b>", label, "</b>"),
            ax = side * 22, ay = -22, arrowhead = 0, arrowwidth = 1.5, arrowcolor = color,
            font = list(size = 13, color = "white"), bgcolor = color, borderpad = 2
        )
    }
    purrr::compact(list(mark(a, "A", "darkred", -1), mark(b, "B", "darkblue", 1)))
}

# Show the comparison that was chosen in another tab (globals$compare_types() and globals$compare_metacell()): two cell
# types, the metacells of a cell type (group A) and all the others (group B), or a metacell and one to choose here. Returns a reactive: the type
# that is compared to all the others, or NULL.
comparison_observer <- function(input, output, session, metacell_types, globals, groupA, groupB) {
    type_groups <- reactiveVal()

    observeEvent(globals$comparison, {
        type <- globals$comparison$type
        other <- globals$comparison$other
        metacell <- globals$comparison$metacell
        globals$comparison <- NULL
        if (!is.null(metacell)) {
            # the next click in the 2D projection chooses the other one
            if (isTRUE(input$mode == "MCs")) {
                updateSelectInput(session, "metacell1", selected = metacell)
                shinyWidgets::updatePrettyRadioButtons(session, "proj_select_main", selected = "Metacell B")
            } else {
                session$userData$chosen_types[session$ns("metacell1")] <- list(metacell)
                session$userData$select_metacell_b <- TRUE # (when its buttons are rendered)
            }
            shinyWidgets::updateRadioGroupButtons(session, "mode", selected = "MCs")
            shinyWidgets::updatePrettySwitch(session, "show_diff_expr_table", value = TRUE)
            showNotification(glue("Metacell A: {metacell}. Click a metacell in the 2D projection to choose metacell B."), duration = 10)
            return()
        }
        select_types <- function() {
            updateSelectInput(session, "metacell1", selected = type)
            updateSelectInput(session, "metacell2", selected = other)
        }
        if (is.null(other)) {
            of_type <- metacell_types()$cell_type %in% type
            groupA(metacell_types()$metacell[of_type])
            groupB(metacell_types()$metacell[!of_type])
            type_groups(list(type = type, a = groupA(), b = groupB()))
        } else if (isTRUE(input$mode == "Types") && !is.null(input$metacell1)) {
            select_types()
        } else {
            # the pickers are rendered with them, or were just rendered without them, when this is the start of the tab
            session$userData$chosen_types[c(session$ns("metacell1"), session$ns("metacell2"))] <- list(type, other)
            session$onFlushed(select_types)
        }
        shinyWidgets::updateRadioGroupButtons(session, "mode", selected = if (is.null(other)) "Groups" else "Types")
        # the list of the genes that differ
        shinyWidgets::updatePrettySwitch(session, "show_diff_expr_table", value = TRUE)
    })

    # The pickers have the chosen types until they report them: they can be rendered more than once before that
    observe({
        for (id in c("metacell1", "metacell2")) {
            if (identical(input[[id]], chosen_type(session, id))) session$userData$chosen_types[[session$ns(id)]] <- NULL
        }
    })

    # until the user changes the groups
    compared_type <- reactive({
        if (isTRUE(input$mode == "Groups") && !is.null(type_groups()) &&
            identical(type_groups()$a, groupA()) && identical(type_groups()$b, groupB())) {
            type_groups()$type
        }
    })

    output$groups_note <- renderUI({
        if (is_new_look() && is.null(compared_type())) {
            n <- c(length(groupA()), length(groupB()))
            req(input$mode == "Groups", sum(n) > 0)
            return(p(
                class = "mcv-groups-note",
                glue("Metacells: {scales::comma(n[1])} in group A, {scales::comma(n[2])} in group B"),
                if (n[1] > 0) actionLink(session$ns("clear_groupA"), "Clear A"),
                if (n[2] > 0) actionLink(session$ns("clear_groupB"), "Clear B"), br(),
                "To see them in the 2D projection, choose \"Color by: Selected\". Their lists are below."
            ))
        }
        req(compared_type())
        groups <- type_groups()
        p(
            class = "mcv-groups-note",
            strong("Group A: "), glue("{groups$type} ({scales::comma(length(groups$a))} metacells)"), br(),
            strong("Group B: "), glue("all the others ({scales::comma(length(groups$b))} metacells)")
        )
    })

    compared_type
}

# The cell type (or metacell) that comparison_observer() chose for a picker that is rendered now
chosen_type <- function(session, id) {
    session$userData$chosen_types[[session$ns(id)]]
}

mod_mc_mc_globals_observers <- function(input, session, globals, notification_suffix = " in \"Diff. Expr\" tab") {
    observe({
        req(input$mode == "MCs")
        req(globals$selected_metacellA)
        req(input$metacell1)
        shinyWidgets::updatePickerInput(session, "metacell1", selected = globals$selected_metacellA)
        showNotification(glue("Selected {globals$selected_metacellA}{notification_suffix}"))
        globals$selected_metacellA <- NULL
    })

    observe({
        req(input$mode == "MCs")
        req(globals$selected_metacellB)
        req(input$metacell2)
        shinyWidgets::updatePickerInput(session, "metacell2", selected = globals$selected_metacellB)
        showNotification(glue("Selected {globals$selected_metacellB}{notification_suffix}"))
        globals$selected_metacellB <- NULL
    })
}

# The pickers are rendered again when the annotation changes (their colors and the list of cell types):
# keep what the user chose, when it is still one of the choices
keep_selected <- function(current, choices, default) {
    if (length(current) == 1 && !is.na(current) && current %in% choices) current else default
}

# Whether there are metacells to paste from the clipboard, telling the user when there aren't
clipboard_has_metacells <- function(globals) {
    if (length(globals$clipboard) == 0) {
        showNotification("The clipboard is empty: add metacells to it first (with the \"Clipboard\" button at the top, or by copying the metacells selected in another tab)", type = "warning")
        return(FALSE)
    }
    TRUE
}

# The choices of a metacell picker, with "(dissimilar)" after the metacells that the projection on an atlas
# marks as dissimilar. Matched by metacell: the metadata can be in another order, or miss metacells.
metacell_choices_with_similarity <- function(metacells, md) {
    choices <- metacells
    if (!is.null(md) && has_name(md, "similar")) {
        dissimilar <- md$similar[match(metacells, as.character(md$metacell))] %in% "dissimilar"
        names(choices) <- ifelse(dissimilar, paste0(metacells, " (dissimilar)"), metacells)
    }
    choices
}

# A searchable select of the metacells, each shown in the color of its cell type.
# A virtual select builds only the options in view (a picker builds DOM nodes for every metacell), and the
# options are sent as columns, with a short class per color instead of an inline style per option.
# `choices` as returned by metacell_choices_with_similarity() (the names, when given, are the labels).
# Its value is set with updateSelectInput / updatePickerInput / updateVirtualSelect(selected = ...) alike.
metacell_select_input <- function(input_id, label, choices, colors, selected = NULL, multiple = FALSE) {
    hex <- col2hex(colors)
    palette <- unique(hex)
    # the colors are scoped by a class of the dropbox (the list), set by additionalDropboxClasses
    dropbox_class <- paste0(gsub("[^A-Za-z0-9_-]", "_", input_id), "-dropbox")
    css <- paste0(".", dropbox_class, " .c", seq_along(palette), " {color: ", palette, ";}", collapse = "\n")
    df <- data.frame(
        label = names(choices) %||% choices,
        value = unname(choices),
        cls = paste0("c", match(hex, palette))
    )
    vs_choices <- shinyWidgets::prepare_choices(df, label = label, value = value, classNames = cls)
    # the labels are the values (no "(dissimilar)"): send them once
    same_labels <- identical(df$label, df$value)
    if (same_labels) {
        vs_choices$choices$label <- NULL
    }
    tagList(
        tags$style(HTML(css)),
        shinyWidgets::virtualSelectInput(
            input_id,
            label,
            choices = vs_choices,
            selected = selected,
            multiple = multiple,
            search = TRUE,
            # (in the sidebar of the previous look the list stays there: moved to <body>, it is under the sidebar)
            dropboxWrapper = if (is_new_look()) "body",
            additionalDropboxClasses = dropbox_class,
            labelKey = if (same_labels) "value" else "label"
        )
    )
}

metacell_selectors <- function(input, output, session, dataset, ns, metacell_names, metacell_colors, metacell_types, cell_type_colors, groupA, groupB) {
    output$metacell1_select <- renderUI({
        req(dataset())
        req(input$mode)
        if (input$mode == "MCs") {
            req(metacell_colors())
            req(metacell_names())
            # add 'similar' annotation
            choices <- metacell_choices_with_similarity(metacell_names(), get_mc_data(dataset(), "metadata"))
            metacell_select_input(ns("metacell1"), "Metacell A",
                choices = choices,
                colors = metacell_colors(),
                selected = keep_selected(chosen_type(session, "metacell1") %||% isolate(input$metacell1), metacell_names(), link_value(session, "metacell1", metacell_names(), config$selected_mc1 %||% metacell_names()[1]))
            )
        } else if (input$mode == "Types") {
            req(cell_type_colors())
            req(metacell_types())
            types_df <- cell_type_colors() %>% filter(cell_type %in% metacell_types()$cell_type)
            cell_types_hex <- col2hex(types_df$color)
            cell_types <- types_df$cell_type
            shinyWidgets::pickerInput(ns("metacell1"), "Cell type A",
                choices = cell_types,
                selected = keep_selected(chosen_type(session, "metacell1") %||% isolate(input$metacell1), cell_types, link_value(session, "metacell1", cell_types, cell_types[1])),
                multiple = FALSE,
                options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE, container = if (is_new_look()) "body"),
                choicesOpt = list(
                    style = paste0("color: ", cell_types_hex, ";")
                )
            )
        } else if (input$mode == "Groups") {
            req(metacell_colors())
            req(metacell_names())
            tagList(
                metacell_select_input(ns("metacell"), "Metacell",
                    choices = metacell_names(),
                    colors = metacell_colors(),
                    selected = keep_selected(isolate(input$metacell), metacell_names(), config$selected_mc1 %||% metacell_names()[1])
                ),
                shinyWidgets::actionGroupButtons(
                    c(ns("add_metacell_to_groupA"), ns("add_metacell_to_groupB")),
                    labels = c("Add to group A", "Add to group B"),
                    size = "sm"
                )
            )
        } else if (input$mode == "Metadata") {
            category_picker(input, session, dataset(), "metacell1", "Category A")
        }
    })

    output$metacell2_select <- renderUI({
        req(dataset())
        req(input$mode)
        if (input$mode == "MCs") {
            req(metacell_colors())
            req(metacell_names())
            metacell_select_input(ns("metacell2"), "Metacell B",
                choices = metacell_names(),
                colors = metacell_colors(),
                selected = keep_selected(isolate(input$metacell2), metacell_names(), link_value(session, "metacell2", metacell_names(), config$selected_mc2 %||% metacell_names()[2]))
            )
        } else if (input$mode == "Types") {
            req(cell_type_colors())
            types_df <- cell_type_colors() %>% filter(cell_type %in% metacell_types()$cell_type)
            cell_types_hex <- col2hex(types_df$color)
            cell_types <- types_df$cell_type
            shinyWidgets::pickerInput(ns("metacell2"), "Cell type B",
                choices = cell_types,
                selected = keep_selected(chosen_type(session, "metacell2") %||% isolate(input$metacell2), cell_types, link_value(session, "metacell2", cell_types, cell_types[2])),
                options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE, container = if (is_new_look()) "body"),
                choicesOpt = list(
                    style = paste0("color: ", cell_types_hex, ";")
                )
            )
        } else if (input$mode == "Metadata") {
            category_picker(input, session, dataset(), "metacell2", "Category B")
        }
    })

    # Select metacell / cell type when clicking on it
    observeEvent(plotly::event_data("plotly_click", source = "proj_mc_plot"), {
        el <- plotly::event_data("plotly_click", source = "proj_mc_plot")
        metacell <- plotly_event_ids(el)
        req(input$proj_select_main)

        if (input$mode == "MCs") {
            if (input$proj_select_main == "Metacell A") {
                updateSelectInput(session, "metacell1", selected = metacell)
                showNotification(glue("Selected Metacell A: #{metacell}"))
            } else {
                updateSelectInput(session, "metacell2", selected = metacell)
                showNotification(glue("Selected Metacell B: #{metacell}"))
            }
        } else if (input$mode == "Types") {
            cell_type <- metacell_types() %>%
                filter(metacell == !!metacell) %>%
                slice(1) %>%
                pull(cell_type)
            # (not one of the choices of the pickers, which it would clear)
            if (!isTRUE(cell_type %in% cell_type_colors()$cell_type)) {
                showNotification(glue("Metacell {metacell} has no cell type. To compare it, choose \"Compare: MCs\"."), type = "warning")
                req(FALSE)
            }
            if (input$proj_select_main == "Cell type A") {
                updateSelectInput(session, "metacell1", selected = cell_type)
                showNotification(glue("Selected Cell type A: {cell_type}"))
            } else {
                updateSelectInput(session, "metacell2", selected = cell_type)
                showNotification(glue("Selected Cell type B: {cell_type}"))
            }
        } else if (input$mode == "Metadata") {
            req(input$metadata_field)
            category <- metacell_categories(dataset(), input$metadata_field, metacell)
            if (is.na(category)) {
                showNotification(glue("Metacell {metacell} has no value of {input$metadata_field}"), type = "warning")
                req(FALSE)
            }
            updateSelectInput(session, if (input$proj_select_main == "Category A") "metacell1" else "metacell2", selected = category)
            showNotification(glue("Selected {input$proj_select_main}: {category}"))
        } else if (input$mode == "Groups") {
            if (input$proj_select_main == "Group A") {
                if (is.null(groupA)) {
                    groupA(metacell)
                } else {
                    groupA(unique(c(groupA(), metacell)))
                }
            }

            if (input$proj_select_main == "Group B") {
                if (is.null(groupB)) {
                    groupB(metacell)
                } else {
                    groupB(unique(c(groupB(), metacell)))
                }
            }
        }
    })
}

# The metacells of a group that is compared, in the colors of their cell types
group_table <- function(metacells, metacell_types, cell_type_colors) {
    colors <- col2hex(cell_type_colors$color)
    table <- DT::datatable(
        tibble(metacell = metacells) %>%
            left_join(metacell_types %>% select(metacell, cell_type), by = "metacell"),
        escape = FALSE,
        rownames = FALSE,
        colnames = "",
        filter = "none",
        options = c(
            metacell_table_options(length(metacells), "Please select metacells", columnDefs = list(list(visible = FALSE, targets = c(1)))),
            if (is_new_look()) list(scrollY = "220px", scrollCollapse = TRUE)
        )
    ) %>%
        DT::formatStyle(
            "metacell", "cell_type",
            backgroundColor = DT::styleEqual(cell_type_colors$cell_type, colors)
        )
    if (is_new_look()) table <- DT::formatStyle(table, "metacell", "cell_type", color = DT::styleEqual(cell_type_colors$cell_type, text_color_on(colors)))
    table
}

group_selectors <- function(input, output, session, dataset, ns, groupA, groupB, metacell_types, cell_type_colors, globals) {
    output$groupA_box <- renderUI({
        req(input$mode == "Groups")
        generic_box(
            id = ns("groupA_box_1"),
            title = "Group A metacells",
            status = "primary",
            solidHeader = TRUE,
            collapsible = TRUE,
            closable = FALSE,
            width = 12,
            actionButton(ns("reset_groupA"), "Reset"),
            actionButton(ns("remove_groupA_metacells"), "Remove"),
            actionButton(ns("paste_groupA_metacells"), "Paste"),
            shinycssloaders::withSpinner(
                DT::dataTableOutput(ns("groupA_table"))
            )
        )
    })

    output$groupB_box <- renderUI({
        req(input$mode == "Groups")
        generic_box(
            id = ns("groupB_box_1"),
            title = "Group B metacells",
            status = "primary",
            solidHeader = TRUE,
            collapsible = TRUE,
            closable = FALSE,
            width = 12,
            actionButton(ns("reset_groupB"), "Reset"),
            actionButton(ns("remove_groupB_metacells"), "Remove"),
            actionButton(ns("paste_groupB_metacells"), "Paste"),
            shinycssloaders::withSpinner(
                DT::dataTableOutput(ns("groupB_table"))
            )
        )
    })

    output$groupA_table <- DT::renderDataTable(
        {
            req(groupA())
            group_table(groupA(), req(metacell_types()), req(cell_type_colors()))
        },
        server = FALSE
    )

    output$groupB_table <- DT::renderDataTable(
        {
            req(groupB())
            group_table(groupB(), req(metacell_types()), req(cell_type_colors()))
        },
        server = FALSE
    )

    observeEvent(input$add_metacell_to_groupA, {
        if (is.null(groupA())) {
            groupA(input$metacell)
        } else {
            groupA(unique(c(groupA(), input$metacell)))
        }
    })

    observeEvent(input$add_metacell_to_groupB, {
        if (is.null(groupB())) {
            groupB(input$metacell)
        } else {
            groupB(unique(c(groupB(), input$metacell)))
        }
    })

    observeEvent(input$remove_groupA_metacells, {
        rows <- input$groupA_table_rows_selected
        req(rows)
        req(length(rows) > 0)

        groupA(groupA()[-rows])
    })

    observeEvent(input$remove_groupB_metacells, {
        rows <- input$groupB_table_rows_selected
        req(rows)
        req(length(rows) > 0)

        groupB(groupB()[-rows])
    })

    observeEvent(input$paste_groupA_metacells, {
        req(clipboard_has_metacells(globals))
        groupA(unique(c(groupA(), globals$clipboard)))
    })

    observeEvent(input$paste_groupB_metacells, {
        req(clipboard_has_metacells(globals))
        groupB(unique(c(groupB(), globals$clipboard)))
    })

    observe({
        req(input$mode == "Groups")
        n <- length(intersect(groupA(), groupB()))
        if (n > 0) {
            showNotification(glue("Metacells that are in both group A and group B: {n}"), id = ns("groups_overlap"), type = "warning", duration = 10)
        } else {
            removeNotification(ns("groups_overlap"))
        }
    })

    # ("clear": the links of comparison_observer())
    purrr::walk(c("reset_groupA", "clear_groupA"), ~ observeEvent(input[[.x]], groupA(NULL)))
    purrr::walk(c("reset_groupB", "clear_groupB"), ~ observeEvent(input[[.x]], groupB(NULL)))

    observeEvent(plotly::event_data("plotly_selected", source = "proj_mc_plot"), {
        el <- plotly::event_data("plotly_selected", source = "proj_mc_plot")

        selected_metacells <- unique(plotly_event_ids(el))
        req(input$mode == "Groups")

        if (input$proj_select_main == "Group A") {
            if (is.null(groupA())) {
                groupA(selected_metacells)
            } else {
                groupA(unique(c(groupA(), selected_metacells)))
            }
        }

        if (input$proj_select_main == "Group B") {
            if (is.null(groupB())) {
                groupB(selected_metacells)
            } else {
                groupB(unique(c(groupB(), selected_metacells)))
            }
        }
    })
}
