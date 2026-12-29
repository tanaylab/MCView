#' stdev_fold UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_stdev_fold_ui <- function(id) {
    ns <- NS(id)
    tagList(
        fluidRow(
            generic_column(
                width = 12,
                # The values (stdev of log2 of the gene's fraction in the metacell's cells) are 0 where they
                # weren't computed, and otherwise mostly ~0.5-1 (their 99th percentile was ~1.0-1.1 in example
                # projects, ideally they are below ~1). A white to red scale over 0-1.5: with the previous one
                # (white up to 0.01, red at 1) the whole matrix was one saturated red.
                heatmap_box(ns("stdev_fold_heatmap"), "Stdev-fold Heatmap", fold_change_range = c(0, 1.5), low_color = "white", midpoint = 0.75, mid_color = "#FC9272", high_color = "#99000D", note = "How much the log2 expression of each gene differs between the cells of each metacell (standard deviation). Darker: larger differences. White: none, or not computed.")
            )
        )
    )
}


#' markers sidebar UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_stdev_fold_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        heatmap_sidebar(
            ns("stdev_fold_heatmap"),
            checkboxInput(NS(ns("stdev_fold_heatmap"))("use_markers"), "Use Markers", value = FALSE)
        )
    )
}

#' stdev_fold Server Function
#'
#' @noRd
mod_stdev_fold_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns
            markers <- reactiveVal()
            lfp_range <- reactiveVal()
            heatmap_reactives("stdev_fold_heatmap", dataset, metacell_types, gene_modules, cell_type_colors, globals, markers, lfp_range, "Stdev")
        }
    )
}
