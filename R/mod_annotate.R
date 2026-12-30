#' annotate UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_annotate_ui <- function(id) {
    ns <- NS(id)
    tagList(
        fluidRow(
            column(
                width = 8,
                style = previous_style("padding-right:0px;"),
                projection_box(ns, "gene_projection", color_choices = c("Cell type", "Gene", "Gene module", "Metadata", "Selected")),
                fluidRow(
                    column(
                        width = 6,
                        offset = 0,
                        style = previous_style("padding-right:0px;"),
                        scatter_box(ns, "gene_gene_box", show_legend = FALSE)
                    ),
                    column(
                        width = 6,
                        offset = 0,
                        style = previous_style("padding-left:0px;"),
                        diff_expr_box(ns, "mc_mc_box")
                    )
                )
            ),
            column(
                width = 4,
                style = previous_style("padding-right:0px; padding-left:0px;"),
                generic_box(
                    id = ns("metacell_types_box"),
                    title = "Metacell annotation",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    sidebar = shinydashboardPlus::boxSidebar(
                        startOpen = FALSE,
                        width = 50,
                        id = ns("metacell_types_box_sidebar"),
                        checkboxInput(ns("add_to_selection"), label = "Add to\ncurrent selection", value = TRUE),
                        checkboxInput(ns("reset_on_apply"), label = "Reset selection\non apply", value = TRUE)
                    ),
                    # the file input on a row of its own, as wide as the box: next to the buttons it was too
                    # narrow to show the file's name ("No fil")
                    fileInput(ns("metacell_types_fn"),
                        label = NULL,
                        buttonLabel = "Load",
                        multiple = FALSE,
                        width = "100%",
                        accept =
                            c(
                                "text/csv",
                                "text/comma-separated-values,text/plain",
                                "text/tab-separated-values",
                                ".csv",
                                ".tsv"
                            )
                    ),
                    div(
                        class = "mcv-annotate-toolbar",
                        shinyjs::disabled(actionButton(ns("undo_annotation"), "Undo", icon = icon("rotate-left"), title = "Undo the last change of the annotation or of the cell types")),
                        actionButton(ns("reset_metacell_types"), "Reset", title = "Return to the annotation of the project"),
                        actionButton(ns("paste_metacells"), "Paste", title = "Select the metacells of the clipboard"),
                        actionButton(ns("copy_metacells"), "Copy", title = "Copy the selected metacells to the clipboard"),
                        downloadButton(ns("metacell_types_download"), if (is_new_look()) "Download" else "", title = "Download the annotation of all the metacells")
                    ),
                    uiOutput(ns("project_changes")),
                    uiOutput(ns("annotation_box")),
                    uiOutput(ns("update_all_selectors")),
                    shinycssloaders::withSpinner(
                        DT::dataTableOutput(ns("mc_type_table"))
                    )
                )
            ),
            column(
                width = 4,
                style = previous_style("padding-right:0px; padding-left:0px;"),
                generic_box(
                    id = ns("cell_type_colors"),
                    title = "Cell Types",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    span(
                        actionButton(ns("add_cell_type_modal"), "Add"),
                        actionButton(ns("reset_cell_type_colors"), "Reset", title = "Return to the cell types and colors of the project"),
                        downloadButton(ns("cell_type_colors_download"), if (is_new_look()) "Download" else "", title = "Download the cell types and their colors")
                    ),
                    br(),
                    br(),
                    uiOutput(ns("annot_color_picker")),
                    shinycssloaders::withSpinner(
                        DT::dataTableOutput(ns("cell_type_table"))
                    )
                )
            )
        )
    )
}


#' annotate sidebar UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_annotate_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        uiOutput(ns("cell_type_list")),
        tags$hr(),
        show_correlations_input(ns),
        uiOutput(ns("top_correlated_select_x_axis")),
        uiOutput(ns("top_correlated_select_y_axis")),
        uiOutput(ns("top_correlated_select_color_by")),
        uiOutput(ns("top_correlated_select_color_proj"))
    )
}


#' annotate Server Function
#'
#' @noRd
mod_annotate_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns
            selected_cell_types <- reactiveVal(NULL)

            # gene selectors
            values <- reactiveValues(file_status = NULL)
            top_correlated_selectors(input, output, session, dataset, metacell_types, ns, gene_modules = gene_modules, selected_cell_types = selected_cell_types)
            scatter_selectors(ns, dataset, input, output, session)

            observeEvent(input$metacell_types_fn, {
                values$file_status <- "uploaded"
            })

            observe({
                req(input$metacell_types_fn)
                req(values$file_status)
                new_metacell_types <- tgutil::fread(input$metacell_types_fn$datapath, colClasses = c("cell_type" = "character", "metacell" = "character")) %>% as_tibble()

                # the file is read once, also when it is rejected: otherwise it would be read again (and its errors
                # shown again) whenever another value read here changes
                values$file_status <- NULL

                input_ok <- TRUE
                required_fields <- c("cell_type", "metacell")
                if (!all(required_fields %in% colnames(new_metacell_types))) {
                    showNotification(glue("Please provide a file with the following fields: cell_type, metacell"), type = "error")
                    input_ok <- FALSE
                }

                if (input_ok) {
                    new_metacell_types <- new_metacell_types %>% mutate(cell_type = replace(cell_type, !nzchar(trimws(cell_type)), NA))
                }

                metacells <- dataset_metacell_names(dataset())

                unknown_metacells <- new_metacell_types$metacell[!(new_metacell_types$metacell %in% metacells)]
                if (length(unknown_metacells) > 0) {
                    mcs <- paste(utils::head(unknown_metacells, 10), collapse = ", ")
                    more <- if (length(unknown_metacells) > 10) ", ..." else ""
                    showNotification(glue("The file was not loaded: {length(unknown_metacells)} of its metacells are not in the dataset: {mcs}{more}"), type = "error", duration = 10)
                    input_ok <- FALSE
                }

                missing_metacells <- metacells[!(metacells %in% new_metacell_types$metacell)]
                if (input_ok && length(missing_metacells) > 0) {
                    mcs <- paste(utils::head(missing_metacells, 10), collapse = ", ")
                    more <- if (length(missing_metacells) > 10) ", ..." else ""
                    showNotification(glue("{length(missing_metacells)} metacells are not in the file, their cell type is now (Missing). Press Undo to go back. The metacells: {mcs}{more}"), type = "warning", duration = 10)
                }

                if (input_ok) {
                    if (has_name(new_metacell_types, "color")) {
                        new_cell_type_colors <- file_cell_type_colors(new_metacell_types, cell_type_colors()$cell_type)
                        if (new_cell_type_colors$ambiguous) {
                            showNotification("Some cell types have more than one color in the file: their first color is used", type = "warning")
                        }
                        cell_type_colors(new_cell_type_colors$colors)
                    } else {
                        added <- add_file_cell_types(cell_type_colors(), metacell_types()$cell_type, new_metacell_types$cell_type)
                        cell_type_colors(added$colors)
                        if (length(added$new) > 0) {
                            showNotification(added$text, type = "message", duration = 10)
                        }
                    }

                    cur_metacell_types <- metacell_types()
                    new_metacell_types <- cur_metacell_types %>%
                        select(-any_of(c("cell_type"))) %>%
                        left_join(new_metacell_types %>% select(metacell, cell_type) %>% distinct(metacell, .keep_all = TRUE), by = "metacell") %>%
                        mutate(cell_type = ifelse(cell_type == "(Missing)", NA, cell_type)) %>%
                        mutate(cell_type = as.character(forcats::fct_na_value_to_level(factor(cell_type), "(Missing)")))

                    new_metacell_types <- sanitize_metacell_types(new_metacell_types, cell_type_colors(), dataset())
                    metacell_types(new_metacell_types)
                    # Reset the selected cell types to match the (possibly) new cell type list that was just loaded
                    selected_cell_types(all_cell_types(cell_type_colors()))
                }
            })

            # export metacell types file
            output$metacell_types_download <- downloadHandler(
                filename = function() {
                    paste("metacell_types-", Sys.Date(), ".csv", sep = "")
                },
                content = function(file) {
                    fwrite(
                        metacell_types() %>%
                            select(metacell, cell_type, top1_gene, top1_lfp, top2_gene, top2_lfp) %>%
                            left_join(cell_type_colors() %>% select(cell_type, color) %>% distinct(cell_type, .keep_all = TRUE), by = "cell_type"),
                        file
                    )
                    # (the file has the colors of the cell types that metacells have)
                    globals$downloaded(c("annotation", "cell_types"))
                }
            )

            # export cell type colors file
            output$cell_type_colors_download <- downloadHandler(
                filename = function() {
                    paste("cell_type_colors-", Sys.Date(), ".csv", sep = "")
                },
                content = function(file) {
                    fwrite(
                        cell_type_colors() %>%
                            select(cell_type, color),
                        file
                    )
                    globals$downloaded("cell_types")
                }
            )

            # set reactive values
            selected_metacell_types <- reactiveVal(tibble(metacell = character(), cell_type = character()))
            to_show <- reactiveVal()

            # keep the last cell type that was chosen in order for it to be defaultly selected
            last_chosen_cell_type <- reactiveVal(NULL)

            # a dataset switch starts over, as when the tab is first opened on that dataset: all of its cell types are
            # shown (scatter_box_outputs sets them when NULL) and no metacells are selected. Also when the changes of
            # a previous session are restored, which can add cell types.
            observeEvent(list(dataset(), globals$restored), ignoreInit = TRUE, {
                selected_cell_types(NULL)
                selected_metacell_types(tibble(metacell = character(), cell_type = character()))
            })

            observeEvent(input$reset_metacell_types, {
                metacell_types(get_metacell_types_data(dataset()))
                # the stored cell types can have been renamed, merged or deleted since
                cell_type_colors(add_used_cell_types(cell_type_colors(), metacell_types(), get_cell_type_data(dataset())))
                selected_metacell_types(tibble(metacell = character(), cell_type = character()))
                to_show(NULL)
                last_chosen_cell_type(NULL)
                # After resetting, make all current cell types selected by default
                selected_cell_types(all_cell_types(cell_type_colors()))
                values$file_status <- NULL
            })

            observeEvent(input$paste_metacells, {
                req(clipboard_has_metacells(globals))
                selected_metacells <- unique(globals$clipboard)

                new_selected_annot <- metacell_types() %>% filter(metacell %in% selected_metacells)
                if (!is.null(input$add_to_selection) && input$add_to_selection) {
                    selected_metacell_types(add_to_selected_metacells(selected_metacell_types(), new_selected_annot))
                } else {
                    selected_metacell_types(new_selected_annot %>% distinct(metacell, cell_type))
                }
            })

            observeEvent(input$copy_metacells, {
                selected_metacells <- selected_metacell_types()$metacell
                if (length(selected_metacells) == 0) {
                    showNotification("No metacells are selected: the clipboard was not changed", type = "warning")
                    req(FALSE)
                }
                globals$clipboard <- selected_metacells
                showNotification(glue("Copied {length(selected_metacells)} metacells to clipboard"))
            })

            observeEvent(input$reset_cell_type_colors, {
                current <- cell_type_colors()
                # the cell types that metacells have (e.g. new or renamed ones) keep their color
                cell_type_colors(add_used_cell_types(get_cell_type_data(dataset()), metacell_types(), current))
                # show the cell types that were added
                if (!is.null(selected_cell_types())) {
                    selected_cell_types(union(selected_cell_types(), setdiff(cell_type_colors()$cell_type, current$cell_type)))
                }
            })

            output$annotation_box <- renderUI({
                if (nrow(selected_metacell_types()) == 0) {
                    textOutput(ns("please_select_metacells"))
                } else {
                    list(
                        textOutput(ns("number_of_selected_metacells")),
                        actionButton(ns("reset_annotation"), "Reset Selection"),
                        actionButton(ns("create_new_cell_type"), "Create New Cell Type"),
                        shinyWidgets::radioGroupButtons(
                            inputId = ns("update_option"),
                            label = "",
                            choices = c(
                                "Change all",
                                "Change selected"
                            ),
                            justified = TRUE
                        )
                    )
                }
            })

            # A button to undo the changes of the annotation and of the cell types, up to max_undo of them. The states
            # share their unchanged columns. The low priority: after the observer that sets the annotation of a new
            # dataset, whose changes start over.
            max_undo <- 30
            undo_states <- reactiveVal(list())
            shown_state <- NULL
            undoing <- FALSE
            observe(priority = -1, {
                state <- list(dataset = dataset(), metacell_types = metacell_types(), cell_type_colors = cell_type_colors())
                req(state$metacell_types, state$cell_type_colors)
                if (!identical(state$dataset, shown_state$dataset)) {
                    undo_states(list())
                } else if (!undoing && !identical(state, shown_state)) {
                    undo_states(utils::tail(c(isolate(undo_states()), list(shown_state)), max_undo))
                }
                undoing <<- FALSE
                shown_state <<- state
            })
            observe(shinyjs::toggleState("undo_annotation", condition = length(undo_states()) > 0))

            observeEvent(input$undo_annotation, {
                req(length(undo_states()) > 0)
                state <- undo_states()[[length(undo_states())]]
                removeNotification(ns("annotation_message")) # of the change that is undone
                showNotification(glue("Undone: {changes}", changes = paste(annotation_changes(state, shown_state)$text, collapse = ", ")), type = "message")
                undo_states(utils::head(undo_states(), -1))
                undoing <<- TRUE
                # show the cell types that come back
                selected_cell_types(union(selected_cell_types(), setdiff(state$cell_type_colors$cell_type, cell_type_colors()$cell_type)))
                metacell_types(state$metacell_types)
                cell_type_colors(state$cell_type_colors)
            })

            # What differs from the annotation of the project
            changes <- reactive({
                req(metacell_types(), cell_type_colors())
                annotation_changes(project_edits(dataset()), list(metacell_types = metacell_types(), cell_type_colors = cell_type_colors()))
            })
            output$project_changes <- renderUI({
                req(length(changes()$text) > 0)
                p(
                    glue("Compared with the project: {paste(changes()$text, collapse = ', ')}."),
                    if (length(changes()$metacells) > 0) actionLink(ns("select_changed"), "Select these metacells")
                )
            })
            observeEvent(input$select_changed, {
                selected_metacell_types(metacell_types() %>% filter(metacell %in% changes()$metacells) %>% distinct(metacell, cell_type))
            })

            # The plots show the selected metacells (see inst/app/www/selected_metacells.js)
            observe({
                session$sendCustomMessage("mcview-selected-metacells", list(
                    plots = I(ns(c("plot_gene_proj_2d", "plot_gene_gene_mc"))),
                    metacells = I(as.character(selected_metacell_types()$metacell))
                ))
            })

            # The metacells of the rows to change. The rows are those of the table, which shows to_show()
            # (in the order of metacell_types()), not selected_metacell_types() (in the order of selection).
            table_metacells <- function() {
                req(input$update_option)
                rows <- if (input$update_option == "Change all") input$mc_type_table_rows_all else input$mc_type_table_rows_selected
                if (length(rows) == 0) {
                    showNotification(
                        if (input$update_option == "Change all") {
                            "No metacells to change: the table below is empty"
                        } else {
                            "\"Change selected\" changes the rows that are selected in the table below: click them first, or choose \"Change all\""
                        },
                        type = "warning"
                    )
                    req(FALSE)
                }
                req(to_show())
                to_show()$metacell[rows]
            }

            output$number_of_selected_metacells <- renderPrint(glue("Selected {nrow(selected_metacell_types())} metacells"))
            output$please_select_metacells <- renderPrint(glue("Please select metacells: drag over them or click them in the plots, or press \"Paste\" for those of the clipboard"))

            output$update_all_selectors <- renderUI({
                req(nrow(selected_metacell_types()) > 0)
                tagList(
                    shinyWidgets::pickerInput(ns("selected_cell_type_update_all"), "Cell type", choices = c("(Missing)", cell_type_colors() %>% pull(cell_type) %>% as.character() %>% unique() %>% natural_sort_cell_types()), multiple = FALSE, selected = last_chosen_cell_type(), options = list(title = "Choose a cell type", `live-search` = TRUE, `dropup-auto` = !is_new_look())),
                    actionButton(ns("update_annotation"), "Apply", class = "btn-primary", style = "margin-bottom: 15px;", title = "Give the metacells of the table below the chosen cell type")
                )
            })


            observeEvent(input$update_annotation, {
                new_metacell_types <- metacell_types()
                changed <- FALSE

                req(input$update_option)
                if (!isTruthy(input$selected_cell_type_update_all)) {
                    showNotification("Please choose a cell type", type = "warning")
                    req(FALSE)
                }
                req(selected_metacell_types())

                metacells <- table_metacells()

                new_metacell_types <- new_metacell_types %>% mutate(
                    cell_type = ifelse(metacell %in% metacells, input$selected_cell_type_update_all, cell_type)
                )
                new_selected_annot <- selected_metacell_types()
                new_selected_annot <- new_selected_annot %>% mutate(
                    cell_type = ifelse(metacell %in% metacells, input$selected_cell_type_update_all, cell_type),
                )
                selected_metacell_types(new_selected_annot)
                last_chosen_cell_type(input$selected_cell_type_update_all)
                changed <- TRUE

                if (changed) {
                    metacell_types(new_metacell_types)
                    showNotification(glue("Changed {length(metacells)} metacells to {input$selected_cell_type_update_all}"), id = ns("annotation_message"), type = "message")
                }

                req(input$reset_on_apply)
                if (input$reset_on_apply) {
                    selected_metacell_types(tibble(metacell = character(), cell_type = character()))
                    to_show(NULL)
                }
            })

            observeEvent(input$reset_annotation, {
                selected_metacell_types(tibble(metacell = character(), cell_type = character()))
                to_show(NULL)
            })

            observeEvent(input$create_new_cell_type, {
                req(selected_metacell_types())
                req(nrow(selected_metacell_types()) > 0)

                showModal({
                    suggested_color <- sample(chameleon::distinct_colors(max(1, nrow(cell_type_colors())))$name, 1)
                    modalDialog(
                        title = "Create a new cell type",
                        textInput(ns("new_cell_type_name_from_selection"), "Cell type name"),
                        colourpicker::colourInput(ns("new_cell_type_color_from_selection"), NULL, suggested_color),
                        footer = tagList(
                            modalButton("Cancel"),
                            actionButton(ns("add_cell_type_from_selection"), "Create a new cell type and add the selected metacells to it")
                        )
                    )
                })
            })

            observeEvent(input$add_cell_type_from_selection, {
                req(new_cell_type_name_ok(input$new_cell_type_name_from_selection, cell_type_colors()$cell_type))
                req(input$new_cell_type_color_from_selection)
                req(selected_metacell_types())
                req(nrow(selected_metacell_types()) > 0)

                # before adding the cell type: without rows to change, nothing is created
                metacells <- table_metacells()

                # Add the new cell type to cell_type_colors
                new_cell_type_colors <- cell_type_colors()
                new_row <- tibble(
                    cell_type = input$new_cell_type_name_from_selection,
                    color = input$new_cell_type_color_from_selection,
                    order = max(new_cell_type_colors$order) + 1
                )

                new_cell_type_colors <- bind_rows(
                    new_cell_type_colors,
                    new_row
                ) %>%
                    arrange(order) %>%
                    distinct(cell_type, .keep_all = TRUE) %>%
                    mutate(order = 1:n())

                cell_type_colors(new_cell_type_colors)

                # Update the metacell types for the selected metacells
                new_metacell_types <- metacell_types() %>% mutate(
                    cell_type = ifelse(metacell %in% metacells, input$new_cell_type_name_from_selection, cell_type)
                )

                metacell_types(new_metacell_types)

                # Update the selected metacell types
                new_selected_annot <- selected_metacell_types() %>% mutate(
                    cell_type = ifelse(metacell %in% metacells, input$new_cell_type_name_from_selection, cell_type)
                )

                selected_metacell_types(new_selected_annot)
                last_chosen_cell_type(input$new_cell_type_name_from_selection)

                # Add the new cell type to selected_cell_types for filtering
                selected_cell_types(unique(c(selected_cell_types(), input$new_cell_type_name_from_selection)))

                # Reset selection if needed
                if (!is.null(input$reset_on_apply) && input$reset_on_apply) {
                    selected_metacell_types(tibble(metacell = character(), cell_type = character()))
                    to_show(NULL)
                }

                removeModal()

                # Show a success notification
                showNotification(glue("Created new cell type '{input$new_cell_type_name_from_selection}' and assigned {length(metacells)} metacells to it"),
                    id = ns("annotation_message"), type = "message"
                )
            })


            observe({
                req(metacell_types)
                if (nrow(selected_metacell_types()) == 0) {
                    to_show(NULL)
                }

                req(nrow(selected_metacell_types()) != 0)
                to_show_new <- metacell_types() %>%
                    select(metacell, cell_type) %>%
                    filter(metacell %in% selected_metacell_types()$metacell)

                to_show(to_show_new)
            })

            output$mc_type_table <- DT::renderDataTable(
                to_show(),
                server = FALSE,
                rownames = FALSE,
                filter = "top",
                # the cell types below stay in view when many metacells are selected
                options = c(metacell_table_options(NROW(to_show()), "Please select metacells"), list(scrollY = "220px", scrollCollapse = TRUE))
            )

            output$cell_type_table <- DT::renderDataTable(
                {
                    colors <- col2hex(cell_type_colors()$color)
                    DT::datatable(cell_type_colors() %>% select(cell_type, color),
                        rownames = FALSE,
                        options = list(
                            paging = FALSE
                        )
                    ) %>%
                        DT::formatStyle(
                            "color", "cell_type",
                            backgroundColor = DT::styleEqual(cell_type_colors()$cell_type, colors),
                            color = DT::styleEqual(cell_type_colors()$cell_type, text_color_on(colors))
                        )
                },
                server = TRUE # see https://github.com/rstudio/DT/issues/598
            )

            observeEvent(input$merge_cell_types_modal, {
                rows <- input$cell_type_table_rows_selected
                req(rows)
                cell_types <- cell_type_colors()$cell_type[input$cell_type_table_rows_selected]
                default_color <- cell_type_colors()$color[input$cell_type_table_rows_selected[1]]
                showModal({
                    modalDialog(
                        title = "Merge cell types",
                        textInput(ns("new_merged_cell_type_name"), "Cell type name", value = cell_types[1]),
                        colourpicker::colourInput(ns("new_merged_cell_type_color"), NULL, default_color),
                        glue("Are you sure you want to merge the following cell types: {paste(cell_types, collapse = ', ')}?"),
                        footer = tagList(
                            modalButton("Cancel"),
                            actionButton(ns("merge_cell_types"), "OK")
                        )
                    )
                })
            })

            new_rows <- once_per_selection(input, "cell_type_table_rows_selected")
            observeEvent(input$merge_cell_types, {
                rows <- input$cell_type_table_rows_selected
                req(rows)
                cell_types <- cell_type_colors()$cell_type[input$cell_type_table_rows_selected]
                req(new_cell_type_name_ok(input$new_merged_cell_type_name, cell_type_colors()$cell_type[-rows]))
                req(input$new_merged_cell_type_color)
                req(new_rows())

                new_cell_type_colors <- cell_type_colors() %>%
                    filter(!(cell_type %in% cell_types)) %>%
                    tibble::add_row(cell_type = input$new_merged_cell_type_name, color = input$new_merged_cell_type_color, order = rows[1], .before = rows[1]) %>%
                    arrange(order) %>%
                    distinct(cell_type, .keep_all = TRUE) %>%
                    mutate(order = 1:n())

                cell_type_colors(new_cell_type_colors)

                new_metacell_types <- metacell_types() %>%
                    mutate(cell_type = ifelse(cell_type %in% cell_types, input$new_merged_cell_type_name, cell_type))
                metacell_types(new_metacell_types)

                selected_cell_types(unique(c(selected_cell_types(), input$new_merged_cell_type_name)))

                removeModal()
            })

            observeEvent(input$delete_cell_type_colors_modal, {
                req(input$cell_type_table_rows_selected)

                cell_types <- paste(cell_type_colors()$cell_type[input$cell_type_table_rows_selected], collapse = ", ")
                showModal({
                    modalDialog(
                        title = "Remove cell type(s)",
                        glue("Are you sure you want to delete the following cell types: {cell_types}?"),
                        footer = tagList(
                            modalButton("Cancel"),
                            actionButton(ns("delete_cell_type_colors"), "OK")
                        )
                    )
                })
            })

            observeEvent(input$delete_cell_type_colors, {
                rows <- input$cell_type_table_rows_selected

                if (!is.null(rows) && length(rows) > 0 && new_rows()) {
                    to_delete <- cell_type_colors()[rows, ]
                    cell_type_colors(cell_type_colors()[-rows, ] %>% mutate(order = seq_len(n())))
                    metacell_types(
                        metacell_types() %>%
                            mutate(
                                # "(Missing)" and not NA: metacells without a cell type are shown and can be annotated again
                                cell_type = ifelse(cell_type %in% to_delete$cell_type, "(Missing)", as.character(cell_type)),
                            )
                    )
                }
                removeModal()
            })

            observeEvent(input$rename_cell_type_colors_modal, {
                req(input$cell_type_table_rows_selected)
                req(length(input$cell_type_table_rows_selected) == 1)

                cell_type <- cell_type_colors()$cell_type[input$cell_type_table_rows_selected]
                showModal({
                    modalDialog(
                        title = "Rename cell type",
                        textInput(ns("new_cell_type_name"), "Cell type name", value = cell_type),
                        footer = tagList(
                            modalButton("Cancel"),
                            actionButton(ns("rename_cell_type_colors"), "OK")
                        )
                    )
                })
            })

            observeEvent(input$rename_cell_type_colors, {
                req(input$cell_type_table_rows_selected)
                req(length(input$cell_type_table_rows_selected) == 1)

                cell_type <- cell_type_colors()$cell_type[input$cell_type_table_rows_selected]
                req(new_cell_type_name_ok(input$new_cell_type_name, cell_type_colors()$cell_type[-input$cell_type_table_rows_selected]))

                new_cell_type_colors <- cell_type_colors() %>%
                    mutate(cell_type = ifelse(cell_type == !!cell_type, input$new_cell_type_name, cell_type))
                cell_type_colors(new_cell_type_colors)

                new_metacell_types <- metacell_types() %>%
                    mutate(cell_type = ifelse(cell_type == !!cell_type, input$new_cell_type_name, cell_type))
                metacell_types(new_metacell_types)

                selected_cell_types(unique(c(selected_cell_types(), input$new_cell_type_name)))

                removeModal()
            })


            observeEvent(input$add_cell_type_modal, {
                showModal({
                    suggested_color <- sample(chameleon::distinct_colors(max(1, nrow(cell_type_colors())))$name, 1)
                    modalDialog(
                        title = "Add a new cell type",
                        textInput(ns("new_cell_type_name"), "Cell type name"),
                        colourpicker::colourInput(ns("new_cell_type_color"), NULL, suggested_color),
                        footer = tagList(
                            modalButton("Cancel"),
                            actionButton(ns("add_cell_type"), "OK")
                        )
                    )
                })
            })

            observeEvent(input$add_cell_type, {
                req(new_cell_type_name_ok(input$new_cell_type_name, cell_type_colors()$cell_type))
                req(input$new_cell_type_color)

                rows <- input$cell_type_table_rows_selected
                if (!is.null(rows) && length(rows) > 0) {
                    place <- rows[1] + 1
                } else {
                    place <- 1
                }

                new_data <- cell_type_colors() %>% arrange(order)

                new_row <- tibble(cell_type = input$new_cell_type_name, color = input$new_cell_type_color, order = place)
                new_data <- bind_rows(
                    new_data %>% filter(order < place),
                    new_row,
                    new_data %>% filter(order >= place) %>% mutate(order = order + 1)
                )

                new_data <- new_data %>%
                    arrange(order) %>%
                    distinct(cell_type, .keep_all = TRUE) %>%
                    mutate(order = 1:n())
                cell_type_colors(new_data)

                selected_cell_types(unique(c(selected_cell_types(), input$new_cell_type_name)))
                removeModal()
            })

            output$annot_color_picker <- renderUI({
                div(
                    class = "mcv-annotate-toolbar",
                    span(id = ns("cell_types_hint"), "Click cell types in the table to change their color or order, or to rename, merge or delete them"),
                    actionButton(ns("submit_new_color"), "Change color"),
                    colourpicker::colourInput(ns("selected_new_color"), NULL, "black", width = "90px"),
                    actionButton(ns("delete_cell_type_colors_modal"), "Delete"),
                    actionButton(ns("rename_cell_type_colors_modal"), "Rename"),
                    actionButton(ns("merge_cell_types_modal"), "Merge"),
                    shinyjs::hidden(actionButton(ns("move_cell_type_up"), "", icon = icon("arrow-up"), title = "Move up")),
                    shinyjs::hidden(actionButton(ns("move_cell_type_down"), "", icon = icon("arrow-down"), title = "Move down"))
                )
            })

            observe({
                shinyjs::toggle(id = "cell_types_hint", condition = is.null(input$cell_type_table_rows_selected))
                shinyjs::toggle(id = "submit_new_color", condition = !is.null(input$cell_type_table_rows_selected))
                shinyjs::toggle(id = "selected_new_color", condition = !is.null(input$cell_type_table_rows_selected))
                shinyjs::toggle(id = "delete_cell_type_colors_modal", condition = !is.null(input$cell_type_table_rows_selected))
                shinyjs::toggle(id = "rename_cell_type_colors_modal", condition = !is.null(input$cell_type_table_rows_selected) && length(input$cell_type_table_rows_selected) == 1)
                shinyjs::toggle(id = "merge_cell_types_modal", condition = !is.null(input$cell_type_table_rows_selected) && length(input$cell_type_table_rows_selected) > 1)
                shinyjs::toggle(id = "move_cell_type_up", condition = !is.null(input$cell_type_table_rows_selected))
                shinyjs::toggle(id = "move_cell_type_down", condition = !is.null(input$cell_type_table_rows_selected))
            })

            observe({
                req(input$cell_type_table_rows_selected)
                row <- utils::tail(input$cell_type_table_rows_selected, n = 1)
                colourpicker::updateColourInput(session, "selected_new_color", value = cell_type_colors()$color[row])
            })

            observeEvent(input$submit_new_color, {
                rows <- input$cell_type_table_rows_selected
                req(rows, input$selected_new_color) # the color is "" when its field was cleared
                new_data <- cell_type_colors()
                new_data$color[rows] <- input$selected_new_color
                cell_type_colors(new_data)
            })

            # Add observers for the up and down buttons
            observeEvent(input$move_cell_type_up, {
                req(input$cell_type_table_rows_selected)

                # Get the selected rows
                selected_rows <- sort(input$cell_type_table_rows_selected)

                # Can't move up if the first selected row is already at the top
                if (min(selected_rows) > 1 && new_rows()) {
                    new_data <- cell_type_colors()

                    # Find the minimum order value of the selection
                    min_order <- min(new_data$order[selected_rows])

                    # Find the row with order value just before min_order
                    row_above <- which(new_data$order == (min_order - 1))

                    # If there are consecutive selected rows, we only need to swap with the row above the top selection
                    if (length(row_above) == 1) {
                        # Get all selected cell types
                        selected_cell_types <- new_data$cell_type[selected_rows]

                        # Get the cell type that needs to move down
                        above_cell_type <- new_data$cell_type[row_above]

                        # Create a temporary order column to preserve relative positions
                        new_data <- new_data %>%
                            mutate(temp_order = order)

                        # Move the above cell type down below all selected rows
                        new_data$temp_order[row_above] <- min_order + length(selected_rows) - 1

                        # Move all selected rows up by 1
                        new_data$temp_order[selected_rows] <- new_data$temp_order[selected_rows] - 1

                        # Update the order column and sort
                        new_data <- new_data %>%
                            mutate(order = rank(temp_order, ties.method = "first")) %>%
                            select(-temp_order) %>%
                            arrange(order)

                        # Update the data
                        cell_type_colors(new_data)

                        # Find the new indices of the selected cell types
                        new_indices <- which(new_data$cell_type %in% selected_cell_types)

                        # Update the selection to follow the moved rows
                        shinyjs::delay(100, {
                            DT::selectRows(DT::dataTableProxy("cell_type_table"), new_indices)
                        })
                    }
                }
            })

            observeEvent(input$move_cell_type_down, {
                req(input$cell_type_table_rows_selected)

                # Get the selected rows
                selected_rows <- sort(input$cell_type_table_rows_selected)

                new_data <- cell_type_colors()
                total_rows <- nrow(new_data)

                # Can't move down if the last selected row is already at the bottom
                if (max(selected_rows) < total_rows && new_rows()) {
                    # Find the maximum order value of the selection
                    max_order <- max(new_data$order[selected_rows])

                    # Find the row with order value just after max_order
                    row_below <- which(new_data$order == (max_order + 1))

                    # If there are consecutive selected rows, we only need to swap with the row below the bottom selection
                    if (length(row_below) == 1) {
                        # Get all selected cell types
                        selected_cell_types <- new_data$cell_type[selected_rows]

                        # Get the cell type that needs to move up
                        below_cell_type <- new_data$cell_type[row_below]

                        # Create a temporary order column to preserve relative positions
                        new_data <- new_data %>%
                            mutate(temp_order = order)

                        # Move the below cell type up above all selected rows
                        new_data$temp_order[row_below] <- max_order - length(selected_rows) + 1

                        # Move all selected rows down by 1
                        new_data$temp_order[selected_rows] <- new_data$temp_order[selected_rows] + 1

                        # Update the order column and sort
                        new_data <- new_data %>%
                            mutate(order = rank(temp_order, ties.method = "first")) %>%
                            select(-temp_order) %>%
                            arrange(order)

                        # Update the data
                        cell_type_colors(new_data)

                        # Find the new indices of the selected cell types
                        new_indices <- which(new_data$cell_type %in% selected_cell_types)

                        # Update the selection to follow the moved rows
                        shinyjs::delay(100, {
                            DT::selectRows(DT::dataTableProxy("cell_type_table"), new_indices)
                        })
                    }
                }
            })

            # Select metacell when clicking on it
            observe_mc_click_event("proj_annot_plot", input, session, cell_type_colors, metacell_types, selected_metacell_types)
            observe_mc_click_event("gene_gene_plot_annot", input, session, cell_type_colors, metacell_types, selected_metacell_types)
            observe_mc_click_event("gene_time_mc_plot1_annot", input, session, cell_type_colors, metacell_types, selected_metacell_types)
            observe_mc_click_event("gene_time_mc_plot2_annot", input, session, cell_type_colors, metacell_types, selected_metacell_types)

            # Select multiple metacells
            observer_mc_select_event("proj_annot_plot", input, cell_type_colors, metacell_types, selected_metacell_types)
            observer_mc_select_event("gene_gene_plot_annot", input, cell_type_colors, metacell_types, selected_metacell_types)
            observer_mc_select_event("gene_time_mc_plot1_annot", input, cell_type_colors, metacell_types, selected_metacell_types)
            observer_mc_select_event("gene_time_mc_plot2_annot", input, cell_type_colors, metacell_types, selected_metacell_types)

            projection_selectors(ns, dataset, output, input, gene_modules, globals, session, weight = 0.6)
            scatter_selectors(ns, dataset, input, output, session)

            # Projection plots
            output$plot_gene_proj_2d <- render_2d_plotly(
                input,
                output,
                session,
                dataset,
                metacell_types,
                cell_type_colors,
                gene_modules,
                globals,
                source = "proj_annot_plot",
                buttons = c("hoverClosestCartesian", "hoverCompareCartesian", "toggleSpikelines"),
                dragmode = "select",
                selected_metacell_types = selected_metacell_types,
                selected_cell_types = selected_cell_types
            ) %>%
                bindCache(
                    "proj_annot_plot", # the projections of other tabs have the same code, other sources and buttons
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
                    selected_cell_types(), # only their metacells are shown
                    is_new_look(),
                    if (isTRUE(input$color_proj == "Selected")) selected_metacell_types(),
                    globals$mc2d,
                    globals$plotly_format,
                    globals$plotly_width,
                    globals$plotly_height,
                    globals$plotly_scale
                )

            # Use the already defined selected_cell_types reactiveVal (defined at the top of the server) so that it is shared across the module
            scatter_box_outputs(input, output, session, dataset, metacell_types, cell_type_colors, gene_modules, globals, ns, selected_cell_types = selected_cell_types, plotly_source = "gene_gene_plot_annot", plotly_buttons = c("hoverClosestCartesian", "hoverCompareCartesian", "toggleSpikelines"), dragmode = "select")

            connect_gene_plots(input, output, session, ns, source = "proj_annot_plot")

            # MC/MC diff gene expression plots
            diff_expr_outputs(input, output, session, dataset, metacell_types, cell_type_colors, gene_modules, globals, ns, source_suffix = "_annot")

            mod_gene_mc_plotly_observers(input, session, source = "mc_mc_plot_annot", notification_suffix = "")
        }
    )
}


# The cell types and colors of an annotation file, a row per cell type (its first color), and whether some cell
# types have several colors. Cell types that are in current_order keep that order, the others follow, sorted.
file_cell_type_colors <- function(metacell_types, current_order) {
    colors <- metacell_types %>%
        mutate(color = replace(as.character(color), invalid_colors(color), NA)) %>%
        distinct(cell_type, color) %>%
        filter(cell_type != "(Missing)") %>%
        arrange(is.na(color))
    list(
        ambiguous = anyDuplicated(colors$cell_type[!is.na(colors$color)]) > 0,
        colors = colors %>%
            distinct(cell_type, .keep_all = TRUE) %>%
            arrange(match(cell_type, current_order), cell_type) %>%
            mutate(order = seq_len(n()))
    )
}

# The cell types after loading a file without colors: cell types that are new in the file get colors that differ from the
# others, and those that lost all their metacells to new ones are removed (as with the numbered clusters of the import).
# current and loaded are the cell types of the metacells before and in the file.
add_file_cell_types <- function(cell_type_colors, current, loaded) {
    known <- as.character(cell_type_colors$cell_type)
    new <- setdiff(unique(loaded), c(known, "(Missing)", NA))
    if (length(new) == 0) {
        return(list(colors = cell_type_colors, new = new))
    }
    new <- new[natural_order_cell_types(new)]
    removed <- setdiff(intersect(known, current), loaded)
    kept <- cell_type_colors %>%
        arrange(order) %>%
        filter(!(cell_type %in% removed)) %>%
        mutate(cell_type = as.character(cell_type))

    lab <- function(colors) grDevices::convertColor(t(grDevices::col2rgb(colors)) / 255, "sRGB", "Lab")
    colors <- chameleon::distinct_colors(max(length(new) + nrow(kept), 2))$name
    # (similar colors follow each other there, and here they would be neighbors in the legend)
    colors <- colors[order(seq_along(colors) %% 7)]
    if (nrow(kept) > 0) {
        # the ones that are the farthest from the colors in use
        used <- lab(kept$color)
        distance <- apply(lab(colors), 1, function(x) min(colSums((t(used) - x)^2)))
        colors <- colors[order(-distance)]
    }

    types <- function(x) glue("{length(x)} cell type{if (length(x) > 1) 's' else ''}")
    text <- glue("{types(new)} of the file {if (length(new) > 1) 'are' else 'is'} new and got a color: {paste(utils::head(new, 5), collapse = ', ')}{if (length(new) > 5) glue(' and {length(new) - 5} more') else ''}.")
    if (length(removed) > 0) {
        text <- glue("{text} {types(removed)} without metacells {if (length(removed) > 1) 'were' else 'was'} removed.")
    }
    list(
        colors = bind_rows(kept, tibble(cell_type = new, color = colors[seq_along(new)])) %>% mutate(order = seq_len(n())),
        new = new,
        text = glue("{text} Press Undo to go back.")
    )
}

# What changed between two annotations of a dataset (lists with metacell_types and cell_type_colors): the metacells that
# have another cell type, and a text for each kind of change.
annotation_changes <- function(from, to) {
    types <- function(x) as.character(x$cell_type_colors$cell_type)
    from_types <- from$metacell_types$cell_type[match(to$metacell_types$metacell, from$metacell_types$metacell)]
    changed <- as.character(from_types) != as.character(to$metacell_types$cell_type)
    metacells <- as.character(to$metacell_types$metacell)[changed %in% TRUE]

    common <- intersect(types(from), types(to))
    colors <- function(x) toupper(col2hex(x$cell_type_colors$color[match(common, types(x))]))
    describe <- function(what, cell_types) {
        if (length(cell_types) > 0) {
            glue("{what} {if (length(cell_types) > 3) paste(length(cell_types), 'cell types') else paste(cell_types, collapse = ' and ')}")
        }
    }
    text <- c(
        if (length(metacells) > 0) glue("{scales::comma(length(metacells))} metacell{if (length(metacells) > 1) 's' else ''} with another cell type"),
        describe("added", setdiff(types(to), types(from))),
        describe("removed", setdiff(types(from), types(to))),
        describe("another color for", common[colors(from) != colors(to)]),
        if (!identical(types(from)[types(from) %in% common], types(to)[types(to) %in% common])) "another order of the cell types"
    )
    list(metacells = metacells, text = as.character(text))
}

# Add to cell_type_colors the cell types that metacells have and it lacks, with their colors in source:
# metacells of a cell type without a color are not shown.
add_used_cell_types <- function(cell_type_colors, metacell_types, source) {
    missing_types <- source %>%
        filter(cell_type %in% metacell_types$cell_type, !(cell_type %in% cell_type_colors$cell_type))
    if (nrow(missing_types) == 0) {
        return(cell_type_colors)
    }
    bind_rows(cell_type_colors, missing_types) %>% mutate(order = seq_len(n()))
}

# Whether name can be given to a cell type, telling the user when it can't
new_cell_type_name_ok <- function(name, existing) {
    if (is.null(name) || !nzchar(trimws(name))) {
        showNotification("Please enter a cell type name", type = "error")
        return(FALSE)
    }
    if (name %in% c(existing, "(Missing)")) {
        showNotification(glue("Cell type {name} already exists"), type = "error")
        return(FALSE)
    }
    TRUE
}

# A metacell is selected once, with its current cell type
add_to_selected_metacells <- function(selected, new) {
    bind_rows(selected %>% filter(!(metacell %in% new$metacell)), new) %>% distinct(metacell, cell_type)
}

# The events have priority "event": the same click or selection counts again, e.g. after "Reset Selection"
observe_mc_click_event <- function(source, input, session, cell_type_colors, metacell_types, selected_metacell_types) {
    observeEvent(plotly::event_data("plotly_click", source = source, priority = "event"), {
        el <- plotly::event_data("plotly_click", source = source, priority = "event")

        selected_metacell <- plotly_event_ids(el)

        new_selected_annot <- metacell_types() %>% filter(metacell == selected_metacell)

        selected_metacell_types(add_to_selected_metacells(selected_metacell_types(), new_selected_annot))

        # (the pickers of the comparison have metacells only in the MCs mode: in the Types mode a metacell would clear them)
        if (isTRUE(input$mode == "MCs")) shinyWidgets::updatePickerInput(session, "metacell1", selected = selected_metacell)
    })
}

observer_mc_select_event <- function(source, input, cell_type_colors, metacell_types, selected_metacell_types) {
    observeEvent(plotly::event_data("plotly_selected", source = source, priority = "event"), {
        el <- plotly::event_data("plotly_selected", source = source, priority = "event")

        selected_metacells <- unique(plotly_event_ids(el))

        new_selected_annot <- metacell_types() %>% filter(metacell %in% selected_metacells)
        if (!is.null(input$add_to_selection) && input$add_to_selection) {
            selected_metacell_types(add_to_selected_metacells(selected_metacell_types(), new_selected_annot))
        } else {
            selected_metacell_types(new_selected_annot %>% distinct(metacell, cell_type))
        }
    })
}
