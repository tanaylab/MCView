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

plot_help <- function(help_id) {
    metacell <- p(strong("Metacell:"), "a group of cells with very similar gene expression, analyzed together as one profile. This gives a more precise measurement than single cells do.")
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
                    tags$li(strong("To see your gene,"), " choose it as the X axis above the plot: open the list and type the beginning of the gene's name. \"Gene projections\" shows the expression of the same gene on the 2D projection."),
                    tags$li("The axes and the color can also be a gene module (the total expression of a group of genes) or metadata of the metacells."),
                    tags$li(strong("Show correlations"), " (on the left) lists the genes that are the most correlated with the chosen genes, positively and negatively."),
                    tags$li(strong("Cell types"), " (on the left) limits the plots to some of the cell types. Click \"Change cell types\" after selecting them.")
                ),
                settings
            )
        ),
        gene_projection = list(
            title = "2D projection",
            text = tagList(
                p("Each point is a metacell. Metacells with similar gene expression are close to each other, and lines connect similar metacells. Distances between groups that are far apart have no direct meaning."),
                metacell,
                tags$ul(
                    tags$li(strong("Color by"), " (above the plot) shows the cell types, the expression of a gene or a gene module (log2 of the fraction of UMIs), or metadata of the metacells. \"Scatter Axis\", in the Genes tab, is what the X or Y axis of the other plot shows."),
                    tags$li("Click a cell type in the legend to hide it, and double-click to show only it."),
                    tags$li("The controls on the left of the Manifold tab calculate a new projection from genes that you choose. They are not needed for looking at the data.")
                ),
                settings
            )
        ),
        cell_type = list(
            title = "Cell types",
            text = tagList(
                p("The expression of a gene in each cell type. Each point is a metacell, and the boxes show the median and the quartiles of the metacells."),
                metacell,
                expression,
                tags$ul(
                    tags$li(strong("Y axis"), " (on the left) is the gene to show: open the list and type the beginning of its name. It can also be a gene module or metadata."),
                    tags$li(strong("X axis"), " can be the cell types or categorical metadata, when the dataset has any."),
                    tags$li(strong("Advanced Options"), " (below the plot) change the type of the plot and split it into panels.")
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
                p("How similar the cells of each metacell are. The inner-fold of a gene in a metacell is the largest difference (log2 fold change) between the expression of the gene in one of the cells and in the whole metacell. The plot shows the highest inner-fold of each metacell over the genes: lower is better."),
                p("\"Include lateral\" in the settings also counts lateral genes, which were not used to decide which cells are similar (e.g. cell cycle genes).")
            )
        ),
        plot_gene_inner_fold_scatter = list(
            title = "# of metacells with significant inner-fold",
            text = p("Each point is a gene. The Y axis is the number of metacells with cells that express the gene very differently from the rest of their metacell. Genes with many such metacells vary between similar cells, and may need to be marked as noisy or lateral when the metacells are computed.")
        ),
        plot_qc_std = list(
            title = "Max inner-stdev per metacell",
            text = p("How similar the cells of each metacell are, by the standard deviation of the log2 expression of each gene between the cells of the metacell. The plot shows the highest value of each metacell over the genes: lower is better.")
        ),
        plot_mc_zero_fold = list(
            title = "Max zero-fold per metacell",
            text = p("Compares the number of cells without any UMI of a gene to the number expected if all the cells of the metacell expressed the gene equally. The plot shows the highest ln(observed / expected) of each metacell over the genes. High values mean that only some of the cells express a gene.")
        ),
        plot_zero_fold = list(
            title = "# of cells with zero UMIs per gene",
            text = p("Each point is a gene, in the metacell where it has the most cells without any UMI relative to the number expected if all the cells of the metacell expressed it equally. The Y axis is ln(observed / expected).")
        )
    )
}
