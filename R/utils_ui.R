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

# Where the controls are, in all the tabs:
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
        htmltools::tagAppendAttributes(
            shinyWidgets::prettyRadioButtons(input_id, label = label, choices = choices, selected = selected, inline = TRUE, status = "primary", fill = TRUE),
            class = "mcv-segments"
        ),
        div(class = "mcv-control-value", ...)
    )
}

# A part of the sidebar that opens with a click on its title
sidebar_section <- function(title, ...) {
    tags$details(class = "mcv-section", tags$summary(title), ...)
}
