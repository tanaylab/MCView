#' Plot gene expression vs time scatter of metacells
#'
#' @param dataset name of metacell object
#' @param gene name of the gene
#'
#' @noRd
plot_gene_time_over_mc <- function(dataset, gene, metacell_types = get_mc_data(dataset, "metacell_types"), cell_type_colors = get_mc_data(dataset, "cell_type_colors"), point_size = initial_scatters_point_size(dataset), stroke = initial_scatters_stroke(dataset), plot_text = TRUE) {
    egc_gene <- get_gene_egc(gene, dataset) + egc_epsilon
    egc_gene <- egc_gene[metacell_types$metacell]

    df <- metacell_types %>%
        mutate(
            !!gene := egc_gene,
            `Top genes` = glue("{top1_gene} ({round(top1_lfp, digits=2)}), {top2_gene} ({round(top2_lfp, digits=2)})")
        ) %>%
        mutate(cell_type = factor(cell_type, levels = natural_sort_cell_types(as.character(cell_type_colors$cell_type)))) %>%
        mutate(cell_type = forcats::fct_na_value_to_level(cell_type, "(Missing)")) %>%
        rename(
            `Cell type` = cell_type,
            `Age` = mc_age
        )

    ylims <- expr_breaks
    ymax <- min(c(1:length(ylims))[ylims >= max(egc_gene)])
    ymin <- max(c(1:length(ylims))[ylims <= min(egc_gene)])

    xmin <- min(metacell_types$mc_age)
    xmax <- max(metacell_types$mc_age)

    col_to_ct <- get_cell_type_colors(dataset, cell_type_colors)


    # We call the text field "Metacell" in order for plotly to show "Metacell:" in the tooltip
    df <- df %>%
        mutate(
            expr_text = expr_number(!!sym(gene)),
            Metacell = paste(
                glue("{metacell}"),
                glue("{gene} expression: {expr_text}"),
                glue("Metacell age (E[t]): {round(Age, digits=2)}"),
                glue("Cell type: {`Cell type`}"),
                glue("Top genes: {`Top genes`}"),
                sep = "\n"
            )
        )

    p <- ggplot(data = df, aes(x = `Age`, y = !!sym(gene), fill = `Cell type`, label = metacell, customdata = metacell, tooltip_text = Metacell)) +
        geom_point(size = point_size, shape = 21, stroke = stroke) +
        scale_x_continuous(limits = c(xmin, xmax)) +
        scale_y_continuous(limits = c(ylims[ymin], ylims[ymax]), trans = "log2", breaks = ylims[ymin:ymax], labels = expr_number(ylims[ymin:ymax])) +
        scale_fill_manual(values = col_to_ct) +
        xlab("Metacell age (E[t])") +
        ylab(glue("{gene} Expression")) +
        guides(color = "none")

    if (plot_text) {
        p <- p + geom_text(size = 1, color = "black")
    }

    return(p)
}

connect_gene_plots <- function(input, output, session, ns, source) {
    # Connect the legend of the 2D projection to the gene/gene plot
    plot_gene_gene_mc_proxy <- plotly::plotlyProxy(ns("plot_gene_gene_mc"), session)

    observe({
        restyle_events <- plotly::event_data(source = source, event = "plotly_restyle")
        req(restyle_events)

        # the traces of the plots match only when both are colored by the cell types
        req(is.null(input$color_by_var) || input$color_by_var == "Cell type")
        req(isolate(input$color_proj) == "Cell type")
        plotly::plotlyProxyInvoke(plot_gene_gene_mc_proxy, "restyle", restyle_events[[1]], restyle_events[[2]])
    })
}

# width, height: of the plot, in pixels
initial_scatters_point_size <- function(dataset, width = 600, height = 450, atlas = FALSE) {
    if (!is.null(config$datasets[[dataset]]$scatters_point_size)) {
        return(config$datasets[[dataset]]$scatters_point_size)
    } else if (!is.null(config$scatters_point_size)) {
        return(config$scatters_point_size)
    }
    adaptive_point_size(length(get_mc_data(dataset, "mc_sum", atlas = atlas)), width, height)
}

# The size of points (of ggplot2) that grows with the plot and shrinks with the number of points: 2 for 2,000 metacells in a
# plot of 660 x 505 pixels
adaptive_point_size <- function(n_points, width, height) {
    size <- 0.1535 * sqrt(width * height / n_points)
    # rounded: the size is in the cache key of the plots and shown in the point size input
    round(max(1, min(2.5, size)) * 4) / 4
}

# A point size that follows the size of a plot (output_id). initial_size: a function of the width and the height of the plot.
# changed_by_user: whether to keep the current size (a function of it), unless the dataset changes.
plot_point_size <- function(session, dataset, output_id, initial_size, changed_by_user = function(size) FALSE) {
    size <- reactiveVal()
    size_dataset <- NULL
    observe({
        output <- paste0("output_", session$ns(output_id))
        width <- req(session$clientData[[paste0(output, "_width")]])
        height <- req(session$clientData[[paste0(output, "_height")]])
        req(width > 0, height > 0)
        new_size <- initial_size(width, height)
        if (identical(size_dataset, dataset())) {
            # small changes don't draw the plot again
            req(!isolate(changed_by_user(size())), abs(new_size - isolate(size())) >= 0.5)
        }
        size_dataset <<- dataset()
        size(new_size)
    })
    size
}

# The input of the point size, whose default follows the size of the plot until the user changes it
point_size_input <- function(input, session, dataset, input_id, output_id, initial_size) {
    size <- plot_point_size(session, dataset, output_id, initial_size, function(size) {
        !is.null(input[[input_id]]) && !isTRUE(all.equal(input[[input_id]], size))
    })
    renderUI({
        numericInput(session$ns(input_id), label = "Point size", value = req(size()), min = 0.05, max = 5, step = 0.1)
    })
}

initial_scatters_stroke <- function(dataset) {
    if (!is.null(config$datasets[[dataset]]$scatters_stroke)) {
        return(config$datasets[[dataset]]$scatters_stroke)
    } else if (!is.null(config$scatters_stroke)) {
        return(config$scatters_stroke)
    }
    return(0.2)
}

default_scatters_log_labels <- function(dataset) {
    if (!is.null(config$datasets[[dataset]]$scatters_log_labels)) {
        return(config$datasets[[dataset]]$scatters_log_labels)
    } else if (!is.null(config$scatters_log_labels)) {
        return(config$scatters_log_labels)
    }
    return(FALSE)
}
