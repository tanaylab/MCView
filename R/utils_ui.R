generic_column <- function(width, ..., offset = 0) {
    column(
        width = width,
        offset = offset,
        ...
    )
}

# A resizable box. shinyjqui::jqui_resizable() would add an iframe next to each box to run its
# init script, which made the page load slower: app_ui() makes all the boxes with the
# "jqui-resizable" class resizable at once instead.
generic_box <- function(...) {
    htmltools::tagAppendAttributes(
        shinydashboardPlus::box(
            ...
        ),
        class = "jqui-resizable"
    )
}

# Whether the page or the session that is being built has the new look, which users choose with the "New look" button
# (see inst/app/www/look.js). The previous look, that of MCView 0.2.72, is the default. The page tells the session its look
# (see app_server()), and with_look() sets the option while it builds a page, when there is no session.
# An output that differs between the looks and is cached (bindCache) needs it in its key.
is_new_look <- function() {
    look <- shiny::getDefaultReactiveDomain()$userData$look
    if (is.null(look)) isTRUE(getOption("mcview_new_look")) else look == "new"
}

# Styles, labels and controls that differ between the looks in one detail (larger differences are in previous_look.R)
previous_style <- function(style) {
    if (!is_new_look()) style
}

show_table_input <- function(input_id) {
    if (is_new_look()) {
        checkboxInput(input_id, "Show table", value = FALSE)
    } else {
        shinyWidgets::prettySwitch(inputId = input_id, value = FALSE, label = "Show table")
    }
}

show_correlations_input <- function(ns) {
    if (is_new_look()) {
        checkboxInput(ns("show_correlations"), "Show correlations", value = FALSE)
    } else {
        shinyWidgets::switchInput(ns("show_correlations"), "Show correlations", value = FALSE, onLabel = "Yes", offLabel = "No", onStatus = "success", offStatus = "danger", size = "mini")
    }
}

# One of several choices: a row of joined buttons, or radio buttons in the previous look
choice_buttons <- function(input_id, label, choices, selected = NULL) {
    if (!is_new_look()) {
        return(shinyWidgets::prettyRadioButtons(input_id, label = paste0(label, ":"), choices = choices, selected = selected, inline = TRUE, status = "danger", fill = TRUE))
    }
    htmltools::tagAppendAttributes(
        shinyWidgets::prettyRadioButtons(input_id, label = label, choices = choices, selected = selected, inline = TRUE, status = "primary", fill = TRUE),
        class = "mcv-segments"
    )
}

# In the new look, where the controls are, in all the tabs:
# - what a plot shows (its axes, color or comparison) is at the top of its box: plot_controls()
# - what applies to the whole tab (which cell types, the lists of genes) is in the sidebar of the app, and the parts of a
#   long sidebar that are not always needed are folded: sidebar_section()
# - how a plot looks (sizes, limits, legend) is in the settings (the gears) of its box
plot_controls <- function(...) {
    div(class = "mcv-controls", ...)
}

# One of the controls of a plot: a row of buttons with the kinds of value that it can have, and below it the selectors of the
# value (...). The labels of the selectors are only for screen readers.
plot_control <- function(input_id, label, choices, ..., selected = NULL) {
    div(
        class = "mcv-control",
        choice_buttons(input_id, label, choices, selected),
        div(class = "mcv-control-value", ...)
    )
}

# A part of the sidebar that opens with a click on its title
sidebar_section <- function(title, ...) {
    tags$details(class = "mcv-section", tags$summary(title), ...)
}
