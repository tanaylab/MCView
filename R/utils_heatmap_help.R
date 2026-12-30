#' Create help modal content for the heatmap
#'
#' @param mode The mode of the heatmap (Markers, Inner, Stdev, etc.)
#' @return A modalDialog UI element
#' @noRd
create_heatmap_help_modal <- function(mode = "Markers") {
    modalDialog(
        title = paste0("Heatmap Help"),
        h4("About This Heatmap"),
        if (mode == "Markers") {
            tagList(
                p("Each row represents a gene, and each column represents a metacell. The colors indicate the log-fold change
          of gene expression relative to the median across all metacells."),
                p("The genes are ordered by the metacell in which each of them has its highest value, so the order of the genes follows the order of the metacells.")
            )
        } else if (mode == "Inner") {
            tagList(
                p("How uniform the cells of each metacell are: for each gene (row) in each metacell (column), the log2 fold between the cell that differs the most and the whole metacell. Red: this cell expresses the gene more than its metacell does. Blue: it expresses it less. Both are differences between the cells of the metacell, so a gene whose row has strong colors in many metacells, red or blue, varies within the metacells, e.g. genes of the cell cycle."),
                p(strong("In detail:")),
                p("For each metacell, for each gene, the inner_fold is the strongest (highest absolute value) deviant_fold of any of the cells contained in the metacell"),
                p("For each cell, for each gene, the deviant_fold holds the fold factor (log base 2) between the expression level of the gene in the cell and the metacell it belongs to (or the most similar metacell for outlier cells). This uses the same (strong) normalization factor we use when computing deviant (outlier) cells, so for outliers, you should see some (non-excluded, non-noisy) genes with a fold factor above 3 (8x), or some (non-excluded, noisy) genes with a fold factor above 5 (32x), which justify why we haven't merged that cell into a metacell; for cells grouped into metacells, you shouldn't see (many) such genes. If there is a large number of outlier cells and a few non-noisy genes have a high fold factor for many of them, you should consider marking these genes as noisy and recomputing the metacells. If they are already marked as noisy, you may want to completely exclude them.")
            )
        } else if (mode == "Stdev") {
            tagList(
                p("How uniform the cells of each metacell are: for each gene (row) in each metacell (column), the standard deviation of its log2 expression between the cells of the metacell. A gene whose row is dark in many metacells varies within the metacells."),
                p(strong("In detail"), " (the inner_stdev_log matrix):"),
                p("For each metacell, for each gene, the standard deviation of the log (base 2) of the fraction of the gene across the cells of the metacell. Ideally, the standard deviation should be ~1/3rd of the deviants_min_gene_fold_factor (which is 3 by default), indicating that (all)most cells are within that maximal fold factor. In practice we may see higher values - the lower, the better. Both this and the inner_fold can be used for quality control over the consistency of the gene expression in the metacell.")
            )
        } else {
            p("")
        },
        h4("Metacell Ordering"),
        p("By default, metacells are ordered based on the value selected in 'Order by' in the sidebar (available under 'Order cell types by' dropdown)."),
        p("When 'Hierarchical clustering' is enabled, the metacells are clustered by the genes of the heatmap. The branches are then ordered by two genes: the one that is high in the largest number of metacells, and the one that is high in the most metacells where the first one is low. Metacells that are next to each other can be of different branches."),
        if (mode != "Outliers") p("When a metadata field is chosen in 'Order by', the metacells are ordered by its values, those without a value last, and its values are shown as a bar below the heatmap. The categories of a categorical field are in the order of the field's colors in the project, or in natural order (1, 2, 10) when it has none, and the metacells of each category are in the order of the clustering. When 'Force cell type' is enabled, this is the order within each cell type."),
        p("When 'Force cell type' is enabled, metacells from the same cell type are grouped together. The order of cell types is determined by the 'Order cell types by' setting."),
        h4("Updating the Heatmap"),
        p("To apply any filtering or display changes, click the", strong(if (is_new_look()) "\"Update Heatmap\"" else "'🔄 Update Heatmap'"), "button at the top of the left sidebar. Changes to filters and settings are batched and only applied when this button is clicked."),
        h4("Filtering Options"),
        tags$ul(
            tags$li(strong("Cell Type Filtering"), " - Select specific cell types from the 'Cell types' dropdown"),
            tags$li(strong("Categorical Filtering"), " - Enable categorical filtering to filter by metadata variables (treatment, condition, batch, etc.). Choose a categorical field and select which values to include.")
        ),
        h4("Color Scale"),
        if (mode == "Stdev") {
            # the scale of mod_stdev_fold_ui()
            tagList(
                p("The colors represent the standard deviation of the log2 expression of the gene within the metacell, from 0 to 1.5 by default ('Fold change range' in the settings changes the range; values outside it get the color of its nearest end):"),
                tags$ul(
                    tags$li(span(style = "color: white; font-weight: bold; background-color: #eee;", "White"), " - No variation within the metacell (0, also where the value wasn't computed)"),
                    tags$li(span(style = "color: #FC9272; font-weight: bold", "Light red"), " - Moderate variation (around 0.75)"),
                    tags$li(span(style = "color: #99000D; font-weight: bold", "Dark red"), " - High variation (1.5 and above; ideally values are below ~1)")
                )
            )
        } else {
            tagList(
                p(if (mode == "Markers") "The colors represent the log2 fold change, relative to the median of the gene over the metacells:" else "The colors represent log2 fold changes:"),
                tags$ul(
                    tags$li(span(style = "color: blue; font-weight: bold", "Blue"), if (mode == "Inner") " - The cell that differs the most is lower than its metacell (negative values)" else " - Lower expression than the reference (negative values)"),
                    tags$li(span(style = "color: white; font-weight: bold; background-color: #eee;", "White"), " - Close to the reference (values near zero)"),
                    tags$li(span(style = "color: red; font-weight: bold", "Red"), if (mode == "Inner") " - The cell that differs the most is higher than its metacell (positive values)" else " - Higher expression than the reference (positive values)")
                )
            )
        },
        h4("Gene Labels"),
        p("Gene labels are colored to indicate special categories:"),
        tags$ul(
            tags$li(span(style = "color: blue", "Blue"), " - Lateral genes (not used to decide which cells are similar, e.g. cell cycle genes)"),
            tags$li(span(style = "color: red", "Red"), " - Noisy genes (marked, when the metacells were computed, as ones that can vary a lot within a metacell)"),
            tags$li(span(style = "color: purple", "Purple"), " - Both lateral and noisy"),
            tags$li(span(style = "color: darkgray", "Gray"), " - Genes that the atlas doesn't have"),
            tags$li(span(style = "color: black", "Black"), " - Other genes"),
            tags$li(span(style = "color: #012901", "Dark green"), " - Module gene (when using gene modules)")
        ),
        p("Note that when the number of genes is large, some genes may appear only at one side of the heatmap."),
        h4("Gene Selection and Highlighting"),
        p("You can highlight specific genes by selecting them from the gene list in the sidebar and clicking 'Highlight selected genes'."),
        p("The 'Update genes' button recalculates the set of displayed genes based on the current heatmap view. Genes are selected based on:"),
        tags$ul(
            tags$li("Maximum log fraction threshold: Selects genes with at least one expression value above a threshold"),
            tags$li("Relative log fraction: Selects genes with a high enough fold change relative to their median in at least one metacell"),
            tags$li("Top genes of each metacell: of these, each metacell chooses the N genes with the highest fold change relative to their median")
        ),
        p(if (is_new_look()) {
            "The number of genes displayed can be adjusted using the 'Maximal number of genes' in \"Update genes\" on the left."
        } else {
            "The number of genes displayed can be adjusted using the 'Number of genes' on the left sidebar."
        }),
        h4("Enrichment Display Options"),
        p("When viewing a sub-matrix (after zooming in or filtering), you can choose between:"),
        tags$ul(
            tags$li(strong("Global"), " - Shows enrichment values calculated from the complete dataset"),
            tags$li(strong("Local"), " - Recalculates enrichment values using only the visible metacells")
        ),
        h4("Metadata Annotations"),
        p("You can add metadata annotations to the heatmap by selecting metadata fields from the 'Metadata' dropdown in the sidebar."),
        h4("Interacting With The Heatmap"),
        tags$ul(
            tags$li(strong("Hover"), " - See details about genes and metacells"),
            if (is_new_look() && mode != "Gene modules") tags$li(strong("Find a gene"), " (above the heatmap) - Mark the row of a gene"),
            tags$li(strong("Double-click"), " - Select the gene and the metacell for the other tabs (Genes, Diff. Expression)"),
            tags$li(strong("Drag"), if (is_new_look()) {
                " - Zoom into a range of metacells, or select them when 'Drag to' above the heatmap is 'Select'. 'Reset zoom' is in the title of the heatmap."
            } else {
                " - Zoom into a range of metacells, or select them when 'Brush action' in the sidebar is 'Select'. 'Reset zoom' is in the title of the heatmap and in the sidebar."
            })
        ),
        h4("Cell Type Bars"),
        p("The colored bars above and below the heatmap indicate the cell type for each metacell column."),
        h4("Advanced Features"),
        p("Additional functionality available in the left sidebar:"),
        tags$ul(
            tags$li(strong("Update Heatmap"), " - Apply all filtering and display changes (located at the top of the sidebar)"),
            tags$li(strong("Highlight genes"), " - Select genes from the list and click to highlight them in the plot"),
            if (!is_new_look()) tags$li(strong("Brush action"), " - Choose between zooming in on a region or selecting metacells"),
            tags$li(strong("Include lateral / noisy"), " - Include lateral and noisy genes in the heatmap"),
            tags$li("Load and save gene sets for later use"),
            tags$li("Download the heatmap data as a CSV file")
        ),
        p("Additional options are available in the \"settings\" on the right:"),
        tags$ul(
            tags$li(strong("Filter by clipboard"), " - Show only metacells that are currently in the clipboard"),
            tags$li(strong("Fold change range"), " - Adjust the color scale range"),
            tags$li(strong("Other settings"), " - Additional options for the heatmap")
        ),
        footer = tagList(
            modalButton("Close")
        ),
        size = "l",
        easyClose = TRUE,
        fade = TRUE
    )
}
