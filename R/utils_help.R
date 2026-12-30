# The title of a box with a "?" button that opens the help text `help_id` of plot_help() (as the title of the heatmaps).
# The module's server calls help_observers() for it.
title_with_help <- function(title, ns, help_id) {
    if (is.null(plot_help(help_id))) {
        return(title)
    }
    span(
        title,
        actionButton(
            ns(paste0("help_", help_id)),
            icon = icon("question-circle"),
            label = "",
            title = "Help",
            `aria-label` = "Help",
            class = "btn-link",
            style = "padding: 0 0 0 0; color: inherit; font-size: 16px; background: transparent; border: none;"
        )
    )
}

help_observers <- function(input, help_ids) {
    purrr::walk(help_ids, function(help_id) {
        observeEvent(input[[paste0("help_", help_id)]], {
            help <- plot_help(help_id)
            showModal(modalDialog(title = help$title, help$text, footer = modalButton("Close"), easyClose = TRUE))
        })
    })
}

# The boxes that have a "?" button only in the new look
new_look_help <- c("diff_expr", "query_diff_expr", "query_gene", "type_projections", "plot_projected_correlation", "plot_correction_factor_scatter", "plot_fitted_genes_per_cell_type")

plot_help <- function(help_id) {
    new_look <- is_new_look()
    if (!new_look && help_id %in% new_look_help) {
        return(NULL)
    }
    below <- if (new_look) "above" else "below" # where the controls of a plot are
    metacell <- p(strong("Metacell:"), "a group of cells whose gene expression should differ only by sampling variance, so they are analyzed together as one profile. This gives a more precise measurement than single cells do.")
    expression <- p(strong("Expression:"), "the fraction of the UMIs of the metacell that are from the gene, e.g. 1e-04 is 1 of every 10,000 UMIs. It is shown on a log scale, and 1e-05 is added to it, so 1e-05 means no UMIs.")
    settings <- p("The gears at the top of the box open the settings of the plot, the camera downloads it as an image, and the house resets the zoom.")

    switch(help_id,
        gene_gene = list(
            title = "Gene/Gene",
            text = tagList(
                p("Each point is a metacell, placed by its expression of two genes and colored by its cell type."),
                metacell,
                expression,
                tags$ul(
                    tags$li(strong("To see your gene,"), " choose it as the X axis ", below, " the plot: open the list and type the beginning of the gene's name. \"Gene projections\" shows the expression of the same gene on the 2D projection."),
                    tags$li("The axes and the color can also be a gene module (the total expression of a group of genes) or metadata of the metacells."),
                    tags$li(strong("Correlation"), " (above the points) is between the two axes over the metacells that are shown, so it changes with the cell types that you choose. Expression is in log2, as in the plot. ", strong("Pearson"), " measures how close the points are to a straight line, and ", strong("Spearman"), " uses only the order of the values, so it is less affected by a few extreme metacells. The settings switch between them."),
                    tags$li(strong("Show correlations"), " (on the left) lists the genes that are the most correlated with the chosen genes, positively and negatively."),
                    tags$li(strong("Cell types"), " (on the left) limits the plots to some of the cell types. ", if (new_look) "Choose them, and close the menu." else "Click \"Change cell types\" after selecting them.")
                ),
                settings
            )
        ),
        gene_projection = list(
            title = "2D projection",
            text = tagList(
                p("Each point is a metacell. The projection is a rough map for orientation: it squeezes many dimensions into two, so metacells that are close in it are not always similar, and similar ones may be far apart. The lines connect metacells that are similar in the genes that the projection was calculated from. To see how similar metacells or cell types are, compare their genes, e.g. in the Diff. Expression tab."),
                metacell,
                tags$ul(
                    tags$li(strong("Color by"), " (", below, " the plot) shows the cell types, the expression of a gene or a gene module (log2 of the fraction of UMIs), or metadata of the metacells. \"Scatter Axis\", in the Genes tab, is what the X or Y axis of the other plot shows."),
                    tags$li("Click a cell type in the legend to hide it, and double-click to show only it."),
                    tags$li("The controls on the left of the Manifold tab calculate a new projection from genes that you choose. They are not needed for looking at the data.")
                ),
                settings
            )
        ),
        diff_expr = list(
            title = "Diff. Expression",
            text = tagList(
                p("Which genes differ between two cell types, two metacells or two groups of metacells. Each point is a gene, placed by its expression in both of them."),
                tags$ul(
                    tags$li("Red genes are higher in A (the X axis), and blue genes are higher in B (the Y axis): at least 1.5 of log2 difference (about 3 times) and a p-value of 0.01 or less. Gray genes don't pass both thresholds, which doesn't mean that they are the same in A and in B. The p-values are not corrected for the number of genes that are tested."),
                    tags$li(strong("Compare"), " (above the plot) chooses between metacells (\"MCs\"), cell types and groups. \"Groups\" are metacells that you select in the 2D projection, by dragging over them.",
                        if (project_has_metadata()) " \"Metadata\" compares the metacells of one category of a metadata field (e.g. a condition) to those of another category, or to all the others."),
                    if (project_has_metadata()) {
                        tags$li(strong("Metadata:"), " a difference between the categories in the proportions of the cell types also appears as a difference in expression, so compare within one cell type when you can. A metacell can have cells of several categories, and all its cells are counted in the category that it was given (usually that of most of its cells), which tends to make the differences smaller. \"All the others\" are the metacells of the other categories, without those that have no value. The p-values are of the sums of the UMIs: they don't take into account how much samples of the same category differ from each other.")
                    },
                    tags$li(strong("Show table"), " (below the plot) lists the genes that differ, with buttons that save them as CSV or Excel."),
                    tags$li("Click a gene in the plot or in the table, and use the buttons below the plot to see it in other tabs.")
                ),
                expression,
                settings
            )
        ),
        query_diff_expr = list(
            title = "Diff. Expression from the atlas",
            text = tagList(
                p("Which genes differ between your data and the atlas, in the cell type, metacell or group that is chosen above the plot. Each point is a gene."),
                tags$ul(
                    tags$li(strong("Observed"), " (the X axis) is the expression in your metacells. \"Corrected\": after the correction of genes that differ between the technologies of your data and of the atlas, when it was computed."),
                    tags$li(strong("Projected"), " (the Y axis) is the expression in their projection: a mixture of the metacells of the atlas that are the most similar to them."),
                    tags$li("Red genes are higher in your data and blue genes are higher in the atlas. When the cells match the atlas, most of the genes are close to the diagonal."),
                    tags$li("\"Show only fitted genes\", in the settings, leaves the genes that generally match the atlas in this cell type.")
                ),
                expression,
                settings
            )
        ),
        query_gene = list(
            title = "Gene Observed / Projected",
            text = p("One gene in all your metacells. Each point is a metacell, placed by the expression of the gene in your data (observed) and in the metacells of the atlas that it is the most similar to (projected). Points far from the diagonal are metacells in which this gene doesn't match the atlas. Choose the gene above the plot.")
        ),
        type_projections = list(
            title = "Type Projections",
            text = tagList(
                p("Which cell types of the atlas your metacells are similar to. Each column is one of your metacells, and its colors are the cell types of the atlas metacells that it is the most similar to."),
                p("In a column of one color, all of these are of one cell type. A mixture of colors can have several reasons: a state between cell types, cell types that are hard to tell apart, cells of several types in the metacell, or a state that the atlas doesn't have. The strip below the plot is the cell type of the metacell in your data."),
                p("Put the mouse on a column to see its metacell and the fractions. Drag over columns to zoom in or to select metacells (\"Drag to\"), or select all the metacells of a cell type. The buttons below the plot compare the selected metacells with the atlas, or copy them to the clipboard for the other tabs. A double click on a column chooses its metacell for the Diff. Expression plot above.")
            )
        ),
        plot_projected_correlation = list(
            title = "Projected correlation per metacell",
            text = p("The correlation between the expression in each metacell and in the metacells of the atlas that it is the most similar to, over the fitted genes. The fitted genes are those that match the atlas, so a high correlation is expected and doesn't show by itself that the metacell matches: look also at the dissimilar metacells and at the number of fitted genes.")
        ),
        plot_correction_factor_scatter = list(
            title = "Correction factor per gene",
            text = p("Genes can differ between your data and the atlas because of the technology (e.g. 10x v2 and v3). Each point is a gene, and the Y axis is the factor (log2) that its expression in your data was multiplied by. Genes that were not corrected are not shown.")
        ),
        plot_fitted_genes_per_cell_type = list(
            title = "Fitted genes per cell type",
            text = p("Fitted genes match the atlas in most of the metacells of a cell type. The bars are the number of fitted genes of each cell type, without the genes that are fitted in all of them (the common set). A cell type with fewer fitted genes than the others may differ more from the atlas.")
        ),
        cell_type = list(
            title = "Cell types",
            text = tagList(
                p("The expression of a gene in each cell type. Each point is a metacell, and the boxes show the median and the quartiles of the metacells."),
                metacell,
                expression,
                tags$ul(
                    tags$li(strong("Y axis"), if (!new_look) " (on the left)", " is the gene to show: open the list and type the beginning of its name. It can also be a gene module or metadata."),
                    tags$li(strong("X axis"), " can be the cell types or categorical metadata, when the dataset has any."),
                    if (new_look) {
                        tags$li(strong("Facet by"), " splits the plot into panels. The type of the plot is in the settings.")
                    } else {
                        tags$li(strong("Advanced Options"), " (below the plot) change the type of the plot and split it into panels.")
                    }
                ),
                settings
            )
        ),
        plot_qc_umis = list(
            title = "# of UMIs per metacell",
            text = tagList(p("The total number of UMIs of the cells in each metacell. The more UMIs a metacell has, the more precise its gene expression is."), metacell)
        ),
        plot_qc_cell_num = list(
            title = "# of cells per metacell",
            text = tagList(p("The number of cells that were grouped in each metacell."), metacell)
        ),
        plot_qc_inner_fold = list(
            title = "Max inner-fold per metacell",
            text = tagList(
                p("How uniform the cells of each metacell are. The inner-fold of a gene in a metacell is the largest difference (log2 fold change) between the expression of the gene in one of the cells and in the whole metacell. The plot shows the highest inner-fold of each metacell over the genes: lower is better."),
                p("\"Include lateral\" in the settings also counts lateral genes, which were not used to decide which cells are similar (e.g. cell cycle genes).")
            )
        ),
        plot_gene_inner_fold_scatter = list(
            title = "# of metacells with significant inner-fold",
            text = p("Each point is a gene. The Y axis is the number of metacells with cells that express the gene very differently from the rest of their metacell. Genes with many such metacells vary within metacells, and may need to be marked as noisy or lateral when the metacells are computed.")
        ),
        plot_qc_std = list(
            title = "Max inner-stdev per metacell",
            text = p("How uniform the cells of each metacell are, by the standard deviation of the log2 expression of each gene between the cells of the metacell. The plot shows the highest value of each metacell over the genes: lower is better.")
        ),
        plot_mc_zero_fold = list(
            title = "Max zero-fold per metacell",
            text = p("Compares the number of cells without any UMI of a gene to the number expected if all the cells of the metacell expressed the gene equally. The plot shows the highest ln(observed / expected) of each metacell over the genes. High values suggest that only some of the cells express a gene.")
        ),
        plot_zero_fold = list(
            title = "# of cells with zero UMIs per gene",
            text = p("Each point is a gene, in the metacell where it has the most cells without any UMI relative to the number expected if all the cells of the metacell expressed it equally. The Y axis is ln(observed / expected).")
        )
    )
}
