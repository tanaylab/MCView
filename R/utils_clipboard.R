# "Filter by clipboard" has no effect while the clipboard is empty: say so when it is turned on
warn_empty_clipboard_filter <- function(input, globals) {
    observeEvent(input$filter_by_clipboard, {
        if (isTRUE(input$filter_by_clipboard) && length(globals$clipboard) == 0) {
            showNotification("The clipboard is empty, so \"Filter by clipboard\" has no effect until metacells are added to it", type = "warning")
        }
    })
}

clipboard_changed_2d_reactive <- function(input, globals) {
    # We use this reactive in order to invalidate the cache only when needed
    reactive({
        # check color_proj first so that color_proj_metadata is read (and invalidates the
        # plots' cache key) only when coloring by metadata
        if (is.null(input$color_proj) || input$color_proj != "Metadata" || is.null(input$color_proj_metadata) || input$color_proj_metadata != "Clipboard") {
            return(FALSE)
        } else {
            return(globals$clipboard)
        }
    })
}

clipboard_changed_scatter_reactive <- function(input, globals) {
    reactive({
        if (
            (!is.null(input$color_by_type) && !is.null(input$color_by_var) && input$color_by_type == "Metadata" && input$color_by_var == "Clipboard") ||
                (!is.null(input$filter_by_clipboard_scatter) && input$filter_by_clipboard_scatter)) {
            # with the filter: the clipboard is the same with and without it
            return(list(isTRUE(input$filter_by_clipboard_scatter), globals$clipboard))
        } else {
            return(FALSE)
        }
    })
}

clipboard_reactives <- function(dataset, input, output, session, metacell_types, cell_type_colors, gene_modules, globals) {
    observeEvent(
        input$clipboard_modal,
        showModal(modalDialog(
            title = "Clipboard",
            p("A list of metacells that you collect, to look at them in other tabs: color plots by it (\"Color by: Metadata\", \"Clipboard\") or show only its metacells (\"Filter by clipboard\" in the settings of a plot)."),
            actionButton("clear_clipboard", "Clear clipboard"),
            actionButton("delete_clipboard_row", "Remove selected"),
            downloadButton("download_clipboard", "Download"),
            br(),
            br(),
            shinycssloaders::withSpinner(
                DT::dataTableOutput("clipboard_table")
            ),
            br(),
            br(),
            uiOutput("metacell_selector"),
            actionButton("add_to_clipboard", "Add to clipboard"),
            easyClose = TRUE
        ))
    )

    metacell_names <- metacell_names_reactive(dataset)
    metacell_colors <- metacell_colors_reactive(dataset, metacell_names, metacell_types, cell_type_colors)

    output$metacell_selector <- renderUI({
        metacell_select_input("metacells_to_add", "", choices = metacell_names(), colors = metacell_colors(), multiple = TRUE)
    })

    observeEvent(input$add_to_clipboard, {
        globals$clipboard <- unique(c(globals$clipboard, input$metacells_to_add))
    })

    observeEvent(input$clear_clipboard, {
        globals$clipboard <- character(0)
    })

    observeEvent(input$delete_clipboard_row, {
        rows <- input$clipboard_table_rows_selected
        req(rows)
        # the table is in the order of metacell_types(), not of the clipboard
        shown <- metacell_types() %>%
            filter(metacell %in% globals$clipboard) %>%
            pull(metacell)
        globals$clipboard <- setdiff(globals$clipboard, shown[rows])
    })

    clipboard_metacells <- reactive(metacell_types() %>% filter(metacell %in% globals$clipboard) %>% select(metacell, cell_type))

    output$clipboard_table <- DT::renderDataTable(
        clipboard_metacells(),
        server = FALSE,
        rownames = FALSE,
        filter = "top",
        options = metacell_table_options(NROW(clipboard_metacells()), "No metacells in clipboard")
    )

    output$download_clipboard <- downloadHandler(
        filename = function() {
            paste("metacell_clipboard-", Sys.Date(), ".csv", sep = "")
        },
        content = function(file) {
            fwrite(
                metacell_types() %>% filter(metacell %in% globals$clipboard) %>% select(metacell, cell_type),
                file
            )
        }
    )
}

#' Create a reactive copy button using rclipboard
#'
#' @param ns Namespace function
#' @param id Button ID
#' @param data_reactive Reactive expression that returns the data to copy
#' @param label Button label
#' @param style Button styling
#' @param tooltip Tooltip text
#' @param disabled_label Label when button is disabled
#' @return UI output for the copy button
#' @importFrom rclipboard rclipButton
clipboard_copy_button_ui <- function(ns, id, data_reactive, label = "Copy to Clipboard",
                                     style = NULL,
                                     tooltip = "Copy to system clipboard",
                                     disabled_label = NULL) {
    renderUI({
        if (!is_new_look()) {
            style <- paste(c(style, "background-color: #17a2b8; color: white; border: none;"), collapse = " ")
        }
        data <- data_reactive()
        if (!is.null(data) && length(data) > 0) {
            clip_text <- if (is.character(data)) {
                paste(data, collapse = "\n")
            } else {
                paste(as.character(data), collapse = "\n")
            }

            rclipboard::rclipButton(
                inputId = ns(id),
                label = label,
                clipText = clip_text,
                icon = icon("copy"),
                # (the tooltip of the browser: that of the package threw an error when the button was rendered again)
                tooltip = if (!is_new_look()) tooltip,
                title = if (is_new_look()) tooltip,
                placement = "top",
                style = style
            )
        } else {
            actionButton(ns(paste0(id, "_disabled")),
                disabled_label %||% label,
                icon = icon("copy"),
                style = style,
                disabled = TRUE
            )
        }
    })
}

#' Create server logic for copy button notifications
#'
#' The browser copies the text to the system clipboard. The app's clipboard (globals$clipboard) holds
#' metacells, and is not changed.
#'
#' @param input Shiny input
#' @param id Button ID
#' @param data_reactive Reactive expression that returns the data
#' @param message_template Template for success message with {count} placeholder
#' @return Observer for button clicks
clipboard_copy_button_server <- function(input, id, data_reactive,
                                         message_template = "Copied {count} items to clipboard") {
    observeEvent(input[[id]], {
        data <- data_reactive()
        if (!is.null(data) && length(data) > 0) {
            # Show notification
            message <- glue::glue(message_template, count = length(data))
            showNotification(message, type = "default")
        } else {
            showNotification("No data to copy", type = "warning")
        }
    })
}
