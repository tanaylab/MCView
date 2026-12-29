#' Plot 2d projection of mc2d colored by metadata
#'
#' @param dataset name of metacell object
#' @param md name of the metadata field
#'
#' @noRd
mc2d_plot_metadata_ggp <- function(dataset,
                                   md,
                                   colors = NULL,
                                   color_breaks = NULL,
                                   point_size = initial_proj_point_size(dataset),
                                   min_d = min_edge_length(dataset),
                                   stroke = initial_proj_stroke(dataset),
                                   graph_color = "black",
                                   graph_width = 0.1,
                                   id = NULL,
                                   scale_edges = FALSE,
                                   metacell_types = NULL,
                                   atlas = FALSE,
                                   metadata = NULL,
                                   graph_name = NULL,
                                   mc2d = NULL,
                                   selected_cell_types = NULL) {
    mc2d <- mc2d %||% get_mc_data(dataset, "mc2d", atlas = atlas)
    metadata <- metadata %||% get_mc_data(dataset, "metadata", atlas = atlas)

    metadata <- metadata %>% mutate(metacell = as.character(metacell))
    metacell_types <- metacell_types %||% get_mc_data(dataset, "metacell_types")

    metacell_types <- metacell_types %>%
        select(metacell, cell_type, top1_gene, top2_gene, top1_lfp, top2_lfp, mc_col)

    # the field is joined as "value": its own name can be that of another column (e.g. "x", "y" or "cell_type")
    mc2d_df <- mc2d_to_df(mc2d) %>%
        left_join(metacell_types, by = "metacell") %>%
        left_join(metadata %>% select(metacell, value = !!md), by = "metacell") %>%
        mutate(
            `Top genes` = glue("{top1_gene} ({round(top1_lfp, digits=2)}), {top2_gene} ({round(top2_lfp, digits=2)})")
        )

    if (md == "Cell type") {
        if (!is.null(colors)) {
            # cell types without a color (e.g. a type of the query that the atlas doesn't have) are gray: plotly doesn't draw
            # the metacells of a type that isn't in the colors
            no_color <- setdiff(as.character(mc2d_df$value), c(names(colors), NA))
            colors[no_color] <- "gray"
            mc2d_df <- mc2d_df %>%
                mutate(value = factor(value, levels = natural_sort_cell_types(names(colors))))
        }
        mc2d_df <- mc2d_df %>% mutate(`Cell type` = value)
    } else {
        mc2d_df <- mc2d_df %>% rename(
            `Cell type` = cell_type
        )
    }

    if (!is.null(graph_name) && graph_name != "metacell") {
        graph <- get_mc_data(dataset, "metacell_graphs")[[graph_name]]
    } else {
        graph <- NULL
    }

    graph <- mc2d_to_graph_df(mc2d, min_d = min_d, graph = graph)

    if (is.null(id)) {
        mc2d_df <- mc2d_df %>% mutate(id = metacell)
    } else {
        mc2d_df <- mc2d_df %>% mutate(id = paste(id, metacell, sep = "\t"))
    }

    if (!is.null(selected_cell_types)) {
        mc2d_df <- mc2d_df %>%
            filter(cell_type_or_missing(`Cell type`) %in% selected_cell_types())
        # (without the edges of the metacells that are not shown)
        if (is_new_look()) graph <- graph %>% filter(mc1 %in% mc2d_df$metacell, mc2 %in% mc2d_df$metacell)
    }

    if (is_numeric_field(mc2d_df, "value")) {
        p <- mc2d_plot_metadata_ggp_numeric(mc2d_df, graph, dataset, metadata, md, colors, color_breaks, point_size, min_d, stroke, graph_color, graph_width, id, scale_edges)
    } else {
        p <- mc2d_plot_metadata_ggp_categorical(mc2d_df, graph, dataset, metadata, md, point_size, min_d, stroke, graph_color, graph_width, id, scale_edges, colors)
    }

    return(p)
}

mc2d_plot_metadata_ggp_categorical <- function(mc2d_df,
                                               graph,
                                               dataset,
                                               metadata,
                                               md,
                                               point_size,
                                               min_d,
                                               stroke,
                                               graph_color,
                                               graph_width,
                                               id,
                                               scale_edges,
                                               colors = NULL) {
    hover_fields <- c("Cell type", "Top genes")
    hovertemplate <- "Metacell: %{customdata[0]}<br />Cell type: %{customdata[1]}<br />Top genes: %{customdata[2]}"
    if (md != "Cell type") {
        hover_fields <- c(hover_fields, "value")
        hovertemplate <- paste0(hovertemplate, "<br />", md, ": %{customdata[3]}")
    }

    if (is.null(colors)) {
        colors <- colors %||% get_metadata_colors(dataset, md, metadata = metadata)
    }

    # plotly draws no trace for metacells without a value
    if (md != "Cell type" && anyNA(mc2d_df$value) && !all(is.na(mc2d_df$value))) {
        mc2d_df <- mc2d_df %>% mutate(value = forcats::fct_na_value_to_level(factor(value), "no value"))
        colors <- c(unlist(colors), "no value" = no_value_color)
    }

    mc2d_df <- mc2d_df %>%
        arrange(desc(value))

    legend_title <- wrap_legend_title(md)

    add_scatter_layer <- function(x, showlegend = FALSE, data = mc2d_df) {
        plotly::add_trace(x,
            data = data,
            x = ~x,
            y = ~y,
            color = ~value,
            split = ~value,
            customdata = ~id,
            legendgroup = ~value,
            type = "scatter",
            mode = "markers",
            colors = colors,
            marker = list(
                size = point_size * 4,
                line = list(
                    color = "black",
                    width = stroke %||% 0.2
                )
            ),
            showlegend = showlegend
        )
    }
    # The points are drawn above the edges, which skip hover. The layer below the edges keeps
    # one point per group only so that legend clicks restyle the same trace indices as
    # before (connect_gene_plots forwards them to other plots).
    first_points <- mc2d_df %>% distinct(value, .keep_all = TRUE)
    fig <- plotly::plot_ly() %>% add_scatter_layer(data = first_points)

    if (nrow(graph) > 0) {
        edges_x <- c(rbind(graph$x_mc1, graph$x_mc2, NA))
        edges_y <- c(rbind(graph$y_mc1, graph$y_mc2, NA))

        fig <- fig %>%
            plotly::add_trace(
                x = edges_x,
                y = edges_y,
                type = "scatter",
                mode = "lines",
                line = list(
                    color = graph_color,
                    width = graph_width * 5
                ),
                hoverinfo = "skip",
                showlegend = FALSE
            )
    }

    # plotly goes over all the points for each group (~1.5 s for 83 cell types and 28K metacells): build the figure
    # with one point per group here too, and add the others below. Not with missing coordinates, whose points plotly
    # drops, or without metacells, when there are no traces.
    fill_traces <- nrow(mc2d_df) > 0 && !anyNA(mc2d_df$x) && !anyNA(mc2d_df$y)
    fig <- fig %>%
        add_scatter_layer(showlegend = TRUE, data = if (fill_traces) first_points else mc2d_df)

    # The legend symbols have a fixed size (at the points' size, they are dots whose colors can't
    # be told apart). Each item is a group of its own (legendgroup), and plotly adds a gap between
    # groups: without it, the legend of e.g. 40 cell types fits in less height (plotly shows a
    # scrollbar when it doesn't fit).
    fig <- fig %>%
        mc2d_plotly_layout(
            legend = list(title = list(text = legend_title), itemsizing = "constant", tracegroupgap = 0)
        ) %>%
        plotly::plotly_build()
    if (fill_traces) {
        fig <- mc2d_fill_group_traces(fig, mc2d_df)
    }
    fig <- fig %>%
        set_hovertemplate(mc2d_df, "id", hover_fields, paste0(hovertemplate, "<extra></extra>"), build = FALSE) %>%
        mc2d_collapse_edges_hoverinfo()

    return(fig)
}

# The traces of the built figure that are shown in the legend have one point of a group (`value`) of df: give them all the
# points of their group, in the order of df. (plotly draws no trace for metacells without a value.)
mc2d_fill_group_traces <- function(fig, df) {
    groups <- unname(split(seq_len(nrow(df)), match(df$value, unique(df$value))))
    traces <- which(purrr::map_lgl(fig$x$data, ~ isTRUE(.x$showlegend)))
    first <- match(purrr::map_chr(fig$x$data[traces], ~ as.character(unlist(.x$customdata))), df$id)
    rows <- groups[match(first, purrr::map_int(groups, 1))]
    fig$x$data[traces] <- purrr::map2(fig$x$data[traces], rows, function(trace, rows) {
        for (field in c("x", "y", "customdata")) {
            values <- df[[if (field == "customdata") "id" else field]][rows]
            attributes(values) <- attributes(trace[[field]])
            trace[[field]] <- values
        }
        trace
    })
    fig
}

# The metacells that a metadata field has no value for, in the plots that are colored by the field
no_value_color <- "#BEBEBE" # ("gray" of R. In the browser "gray" is darker)

# The title of the color bar of a numeric metadata field. no_value: whether each of the shown metacells has no value
numeric_legend_title <- function(title, no_value) {
    if (any(no_value)) paste0(title, "\n(gray: no value)") else title
}

mc2d_plot_metadata_ggp_numeric <- function(mc2d_df,
                                           graph,
                                           dataset,
                                           metadata,
                                           md,
                                           colors,
                                           color_breaks,
                                           point_size,
                                           min_d,
                                           stroke,
                                           graph_color,
                                           graph_width,
                                           id,
                                           scale_edges) {
    mc2d_df <- mc2d_df %>%
        mutate(md_text = round(value, digits = 3))
    hover_fields <- c("Cell type", "Top genes", "md_text")
    hovertemplate <- paste0("Metacell: %{customdata[0]}<br />Cell type: %{customdata[1]}<br />Top genes: %{customdata[2]}<br />", md, ": %{customdata[3]}")

    md_colors <- get_metadata_colors(dataset, md, colors = colors, color_breaks = color_breaks, metadata = metadata)
    palette <- circlize::colorRamp2(colors = md_colors$colors, breaks = md_colors$breaks)
    colors <- palette(seq(min(md_colors$breaks), max(md_colors$breaks), length.out = 100))

    # the color scale spans the breaks: values out of them get the color of the closest one
    color_limits <- range(md_colors$breaks)
    mc2d_df <- mc2d_df %>%
        arrange(desc(value)) %>%
        mutate(value = scales::squish(value, color_limits))

    no_value <- is.na(mc2d_df$value)
    legend_title <- numeric_legend_title(wrap_legend_title(md), no_value)

    add_scatter_layer <- function(x, showlegend = FALSE) {
        plotly::add_trace(x,
            data = mc2d_df[!no_value, ],
            x = ~x,
            y = ~y,
            color = ~value,
            customdata = ~id,
            type = "scatter",
            mode = "markers",
            colors = colors,
            marker = list(
                size = point_size * 4,
                line = list(
                    color = "black",
                    width = stroke %||% 0.2
                )
            ),
            showlegend = showlegend
        )
    }
    # the edges skip hover, so the points only need to be drawn once, above them
    # (plotly takes the color scale from the first trace, hence 'colors' here)
    fig <- plotly::plot_ly(colors = colors)

    if (nrow(graph) > 0) {
        edges_x <- c(rbind(graph$x_mc1, graph$x_mc2, NA))
        edges_y <- c(rbind(graph$y_mc1, graph$y_mc2, NA))

        fig <- fig %>%
            plotly::add_trace(
                x = edges_x,
                y = edges_y,
                type = "scatter",
                mode = "lines",
                line = list(
                    color = graph_color,
                    width = graph_width * 5
                ),
                hoverinfo = "skip",
                showlegend = FALSE
            )
    }

    # (plotly gives points without a value a dark color, as of the highest values)
    if (any(no_value)) {
        fig <- fig %>%
            plotly::add_trace(
                data = mc2d_df[no_value, ],
                x = ~x,
                y = ~y,
                customdata = ~id,
                type = "scatter",
                mode = "markers",
                marker = list(size = point_size * 4, color = no_value_color, line = list(color = "black", width = stroke %||% 0.2)),
                showlegend = FALSE
            )
    }

    fig <- fig %>%
        add_scatter_layer(showlegend = TRUE)

    fig <- fig %>%
        mc2d_plotly_layout() %>%
        mc2d_colorbar(legend_title, color_limits, colors) %>%
        set_hovertemplate(mc2d_df, "id", hover_fields, paste0(hovertemplate, "<extra></extra>")) %>%
        mc2d_collapse_edges_hoverinfo()

    return(fig)
}


# The breaks of a log2 expression axis, from all the values of `breaks` in its range (every log2
# unit, or 1, 2, 4 x 10^k), thinned to at most `max_n` so that their labels don't run into each
# other: the powers of 2 whose exponent is a multiple of a step, or the powers of 10 (every
# k-th of them if needed).
thin_log_breaks <- function(breaks, max_n = 6) {
    if (length(breaks) <= max_n) {
        return(breaks)
    }
    l2 <- log2(breaks)
    if (all(abs(l2 - round(l2)) < 1e-8)) {
        exponents <- round(l2)
    } else {
        l10 <- log10(breaks)
        breaks <- breaks[abs(l10 - round(l10)) < 1e-8]
        exponents <- round(log10(breaks))
    }
    step <- ceiling(length(breaks) / max_n)
    breaks[exponents %% step == 0]
}

plot_mc_scatter <- function(dataset,
                            x_var,
                            y_var,
                            color_var = NULL,
                            gene_modules = NULL,
                            x_type = "Metadata",
                            y_type = "Metadata",
                            color_type = NULL,
                            colors = NULL,
                            color_breaks = NULL,
                            metacell_types = get_mc_data(dataset, "metacell_types"),
                            cell_type_colors = get_mc_data(dataset, "cell_type_colors"),
                            point_size = initial_scatters_point_size(dataset),
                            stroke = initial_scatters_stroke(dataset),
                            expr_colors = c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", "#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F"),
                            plot_text = TRUE,
                            atlas = FALSE,
                            metadata = get_mc_data(dataset, "metadata", atlas = atlas),
                            x_limits = NULL,
                            y_limits = NULL,
                            fixed_limits = FALSE,
                            xyline = FALSE,
                            metacell_filter = NULL,
                            show_correlation = TRUE,
                            correlation_type = "pearson",
                            corrected = FALSE,
                            log_labels = default_scatters_log_labels(dataset),
                            xylims = NULL,
                            source = "A") {
    if (!is.null(metadata)) {
        metadata <- metadata %>% mutate(metacell = as.character(metacell))
    }
    metadata_colors <- get_mc_data(dataset, "metadata_colors", atlas = atlas)

    df <- metacell_types %>%
        mutate(
            `Top genes` = glue("{top1_gene} ({round(top1_lfp, digits=2)}), {top2_gene} ({round(top2_lfp, digits=2)})")
        ) %>%
        mutate(cell_type = factor(cell_type, levels = natural_sort_cell_types(as.character(cell_type_colors$cell_type)))) %>%
        mutate(cell_type = forcats::fct_na_value_to_level(cell_type, "(Missing)")) %>%
        mutate(`Cell type` = cell_type)

    # The hover labels are sent once, in a hovertemplate, and each point's values in its customdata,
    # after the metacell. hover_value() adds a field and returns its placeholder.
    hover_fields <- character(0)
    hover_value <- function(field) {
        hover_fields <<- c(hover_fields, field)
        paste0("%{customdata[", length(hover_fields), "]}")
    }

    # The plotted values are in columns named x_value, y_value and color_value: the names of the variables can be the same
    # (e.g. a metadata field with the name of a gene) or that of another column.

    if (corrected) {
        # their corrected expression is 0 in all the metacells
        genes <- c(if (x_type == "Gene") x_var, if (y_type == "Gene") y_var, if (identical(color_type, "Gene")) color_var)
        no_atlas <- intersect(genes, get_mc_data(dataset, "disjoined_genes_no_atlas"))
        validate(need(length(no_atlas) == 0, glue("No corrected expression for {paste(no_atlas, collapse = ' and ')}: not in the atlas.\nTurn off \"Use corrected\" to see the expression in your data.")))
    }

    # set x variable
    x_name <- x_var
    if (x_type == "Metadata") {
        req(metadata)
        df <- df %>%
            left_join(metadata %>% select(metacell, x_value = !!x_var), by = "metacell") %>%
            mutate(x_text = round(x_value, digits = 3))
        x_hover <- paste0(x_name, ": ", hover_value("x_text"))
    } else {
        if (x_type == "Gene module") {
            egc_x <- get_gene_module_egc(x_var, dataset, gene_modules, atlas = atlas) + egc_epsilon
        } else {
            egc_x <- get_gene_egc(x_var, dataset, atlas = atlas, corrected = corrected) + egc_epsilon
        }
        df <- df %>%
            mutate(x_value = egc_x[metacell]) %>%
            mutate(x_text = expr_number(x_value), x_text_log2 = round(log2(x_value), digits = 2))
        x_hover <- paste0(x_name, " expression: ", hover_value("x_text"), " (", hover_value("x_text_log2"), ")")
    }

    # set y variable
    y_name <- y_var
    if (y_type == "Metadata") {
        req(metadata)
        df <- df %>%
            left_join(metadata %>% select(metacell, y_value = !!y_var), by = "metacell") %>%
            mutate(y_text = round(y_value, digits = 3))
        y_hover <- paste0(y_name, ": ", hover_value("y_text"))
    } else {
        if (y_type == "Gene module") {
            egc_y <- get_gene_module_egc(y_var, dataset, gene_modules, atlas = atlas) + egc_epsilon
        } else {
            egc_y <- get_gene_egc(y_var, dataset, atlas = atlas, corrected = corrected) + egc_epsilon
        }

        df <- df %>%
            mutate(y_value = egc_y[metacell]) %>%
            mutate(y_text = expr_number(y_value), y_text_log2 = round(log2(y_value), digits = 2))
        y_hover <- paste0(y_name, " expression: ", hover_value("y_text"), ", (", hover_value("y_text_log2"), ")")
    }

    # set color variable
    color_name <- color_var
    categorical_md <- FALSE
    if (is.null(color_var)) {
        if (atlas) {
            col_to_ct <- get_cell_type_colors(dataset, NULL, atlas = TRUE)
        } else {
            col_to_ct <- get_cell_type_colors(dataset, cell_type_colors)
        }

        df <- df %>%
            mutate(color = cell_type, color_values = cell_type) %>%
            mutate(color = factor(color, levels = natural_sort_cell_types(names(col_to_ct))))
        color_hover <- paste0("Cell type: ", hover_value("Cell type"))
    } else if (color_type == "Metadata") {
        req(metadata)
        df <- df %>%
            left_join(metadata %>% select(metacell, color_value = !!color_var), by = "metacell")
        md_colors <- get_metadata_colors(dataset, color_var, colors = colors, color_breaks = color_breaks, metadata = metadata)
        if (is_numeric_field(metadata, color_var)) {
            palette <- circlize::colorRamp2(colors = md_colors$colors, breaks = md_colors$breaks)
            df$color <- coalesce(palette(df$color_value), no_value_color)
            df$color_values <- df$color_value
            df <- df %>%
                arrange(!is.na(color_value)) %>% # (those without a value are drawn below the others)
                mutate(color_text = round(color_value, digits = 3))
            color_hover <- paste0(color_name, ": ", hover_value("color_text"), "<br />Cell type: ", hover_value("Cell type"))
        } else {
            df <- df %>%
                mutate(color = color_value, color_values = color_value)
            color_hover <- paste0(color_name, ": ", hover_value("color_values"))
            categorical_md <- TRUE
        }
    } else if (color_type %in% c("Gene", "Gene module")) {
        if (color_type == "Gene module") {
            egc_color <- get_gene_module_egc(color_var, dataset, gene_modules, atlas = atlas) + egc_epsilon
        } else {
            egc_color <- get_gene_egc(color_var, dataset, atlas = atlas, corrected = corrected) + egc_epsilon
        }
        df <- df %>%
            mutate(expression = log2(egc_color[df$metacell]))
        color_breaks <- expr_color_breaks(df$expression, length(expr_colors))
        md_colors <- list(colors = expr_colors, breaks = color_breaks)
        palette <- circlize::colorRamp2(colors = expr_colors, breaks = color_breaks)
        df$color <- palette(df$expression)
        df$color_values <- df$expression

        df <- df %>%
            mutate(color_text = round(expression, digits = 3))
        color_hover <- paste0(color_name, ": ", hover_value("color_text"), "<br />Cell type: ", hover_value("Cell type"))
    }

    hovertemplate <- paste0("Metacell: %{customdata[0]}<br />", x_hover, "<br />", y_hover, "<br />", color_hover, "<br />Top genes: ", hover_value("Top genes"))

    if (!is.null(metacell_filter)) {
        df <- df %>%
            filter(metacell %in% metacell_filter)
    }

    if (show_correlation) {
        log_expr <- function(x, type) if (type %in% c("Gene", "Gene module")) log2(x) else x # as the axes
        correlation <- cor(log_expr(df$x_value, x_type), log_expr(df$y_value, y_type), method = correlation_type, use = "pairwise.complete.obs")
        n <- sum(!is.na(df$x_value) & !is.na(df$y_value))
        # (in the previous look there is no room for more)
        correlation_text <- if (is_new_look()) {
            glue("Correlation: {round(correlation, 3)} ({tools::toTitleCase(correlation_type)}, {scales::comma(n)} metacells)")
        } else {
            glue("Correlation: {round(correlation, 3)} ({correlation_type})")
        }
    }


    p <- ggplot(
        data = df,
        aes(
            x = x_value,
            y = y_value,
            fill = color,
            color = color_values,
            label = metacell,
            customdata = metacell
        )
    ) +
        xlab(x_var) +
        ylab(y_var)

    if (xyline) {
        p <- p + geom_abline(linetype = "dashed")
    }

    if (show_correlation) {
        p <- p + labs(title = correlation_text)
    }

    # set color plotting
    if (is.null(color_var)) {
        p <- p +
            geom_point(size = point_size, shape = 21, stroke = stroke, color = "black") +
            scale_fill_manual("", values = col_to_ct) +
            guides(color = "none")
    } else if (categorical_md) {
        p <- p +
            geom_point(size = point_size, shape = 21, stroke = stroke, color = "black") +
            scale_fill_manual(name = wrap_legend_title(color_var), values = md_colors) +
            guides(color = "none")
    } else {
        # no guides(fill = "none") here: ggplotly splits traces by aesthetics whose guide is "none",
        # which would create a trace per distinct fill color. scale_fill_identity has no legend anyway.
        p <- p +
            geom_point(size = point_size) +
            geom_point(size = point_size, shape = 21, stroke = stroke, color = "black")

        p <- p +
            scale_color_gradientn(name = numeric_legend_title(scatter_colorbar_title(color_var, color_type), is.na(df$color_values)), colors = md_colors$colors, values = scales::rescale(md_colors$breaks), limits = range(md_colors$breaks), oob = scales::squish, na.value = no_value_color) +
            scale_fill_identity()
    }

    if (fixed_limits && x_type %in% c("Gene", "Gene module") && y_type %in% c("Gene", "Gene module")) {
        x_limits <- x_limits %||% c(min(egc_x), max(egc_x))
        y_limits <- y_limits %||% c(min(egc_y), max(egc_y))
        x_limits <- c(min(c(x_limits[1], y_limits[1])), max(c(x_limits[2], y_limits[2])))
        y_limits <- x_limits
    }

    if (is.null(xylims)) {
        if (log_labels) {
            xylims <- 2^seq(-17, 0, by = 1)
        } else {
            xylims <- expr_breaks
        }
    }

    if (x_type %in% c("Gene", "Gene module")) {
        x_limits <- x_limits %||% c(min(egc_x), max(egc_x))
        xmax <- min(c(1:length(xylims))[xylims >= x_limits[2] - 1e-10])
        xmin <- max(c(1:length(xylims))[xylims <= x_limits[1] + 1e-10])
        lab <- glue("{x_var} Expression")
        # a label at every log2 unit ran into the next ones
        breaks <- thin_log_breaks(xylims[xmin:xmax])

        if (log_labels) {
            labels <- log2(breaks)
            lab <- glue("{lab} (log2)")
        } else {
            labels <- expr_number(breaks)
        }

        if (corrected && x_type == "Gene") {
            lab <- glue("{lab} (corrected)")
        }
        p <- p +
            scale_x_continuous(limits = c(xylims[xmin], xylims[xmax]), trans = "log2", breaks = breaks, labels = labels) +
            xlab(lab)
    }

    if (y_type %in% c("Gene", "Gene module")) {
        y_limits <- y_limits %||% c(min(egc_y), max(egc_y))
        ymax <- min(c(1:length(xylims))[xylims >= y_limits[2] - 1e-10])
        ymin <- max(c(1:length(xylims))[xylims <= y_limits[1] + 1e-10])
        lab <- glue("{y_var} Expression")
        breaks <- thin_log_breaks(xylims[ymin:ymax])
        if (log_labels) {
            labels <- log2(breaks)
            lab <- glue("{lab} (log2)")
        } else {
            labels <- expr_number(breaks)
        }

        if (corrected && y_type == "Gene") {
            lab <- glue("{lab} (corrected)")
        }

        p <- p +
            scale_y_continuous(limits = c(xylims[ymin], xylims[ymax]), trans = "log2", breaks = breaks, labels = labels) +
            ylab(lab)
    }


    if (plot_text) {
        p <- p + geom_text(size = 1, color = "black")
    }

    plotly::ggplotly(p, tooltip = "none", source = source) %>%
        set_hovertemplate(df, "metacell", hover_fields, paste0(hovertemplate, "<extra></extra>"))
}

# The title of a scatter's color bar: the same as in the 2D projections for expression
scatter_colorbar_title <- function(var, type) {
    if (isTRUE(type %in% c("Gene", "Gene module"))) paste0(var, "\nExpression\n(log2)") else wrap_legend_title(var)
}

# The name of a metadata field in lines of up to `width` characters, broken after spaces and _ . - (or anywhere in a longer
# word): plotly gives a long title as much room as it needs, and the plot gets what is left.
wrap_legend_title <- function(x, width = 18) {
    if (length(x) != 1 || is.na(x) || nchar(x) <= width) {
        return(x)
    }
    words <- strsplit(as.character(x), "(?<=[ _.-])", perl = TRUE)[[1]]
    words <- unlist(purrr::map(words, ~ substring(.x, seq(1, nchar(.x), width), pmin(seq(width, nchar(.x) + width - 1, width), nchar(.x)))))
    lines <- purrr::reduce(words, function(lines, word) {
        last <- length(lines)
        if (nchar(lines[last]) + nchar(trimws(word, "right")) <= width) {
            lines[last] <- paste0(lines[last], word)
            lines
        } else {
            c(lines, word)
        }
    })
    paste(trimws(lines, "right"), collapse = "\n")
}

# Breaks for coloring by expression: n, from the lowest to the highest finite value, widened when those are equal
# (one sample, or a gene without counts), which colorRamp2() and seq() don't take.
expr_color_breaks <- function(expression, n) {
    expression <- expression[is.finite(expression)]
    req(length(expression) > 0)
    rng <- range(expression)
    if (rng[1] == rng[2]) {
        rng <- rng + c(-1e-5, 1e-5)
    }
    seq(rng[1], rng[2], length.out = n)
}

plot_sample_scatter <- function(dataset,
                                x_var,
                                y_var,
                                color_var = NULL,
                                x_type = "Metadata",
                                y_type = "Metadata",
                                color_type = NULL,
                                colors = NULL,
                                color_breaks = NULL,
                                metacell_types = get_mc_data(dataset, "metacell_types"),
                                cell_type_colors = get_mc_data(dataset, "cell_type_colors"),
                                cell_types = NULL,
                                point_size = initial_scatters_point_size(dataset),
                                stroke = initial_scatters_stroke(dataset),
                                expr_colors = c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", "#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F"),
                                plot_text = TRUE) {
    metadata <- get_mc_data(dataset, "cell_metadata")
    metadata_colors <- get_mc_data(dataset, "metadata_colors")

    req(metadata)
    req(metadata$samp_id)
    req(metadata$metacell)

    if (!is.null(cell_types)) {
        selected_mc <- metacell_types %>%
            select(metacell, cell_type) %>%
            filter(cell_type %in% cell_types) %>%
            pull(metacell)
    } else {
        selected_mc <- metacell_types$metacell
    }

    df <- metadata %>%
        distinct(samp_id, .keep_all = TRUE)


    if (any(c(x_type, y_type, color_type) == "Cell type")) {
        cells_type <- metacell_types$cell_type[match(as.character(metadata$metacell), as.character(metacell_types$metacell))]
        # the fraction of a cell type in the cells of each sample (0 for samples without it)
        get_cell_type_frac <- function(cell_type) {
            tibble(samp_id = metadata$samp_id, value = cells_type %in% cell_type) %>%
                group_by(samp_id) %>%
                summarise(value = mean(value))
        }
    }

    if (any(c(x_type, y_type, color_type) == "Metadata")) {
        samp_md <- get_samp_metadata(dataset)
    }

    # The plotted values are in columns named x_value, y_value and color_value, as the same variable can be on more than
    # one of the axes and the color
    get_var_md <- function(var) {
        if (var %in% colnames(samp_md)) {
            res <- samp_md %>%
                select(samp_id, value = !!var)
        } else {
            res <- metadata %>%
                select(samp_id, value = !!var) %>%
                group_by(samp_id) %>%
                summarise(value = mean(value, na.rm = TRUE))
        }
        return(res)
    }

    # set x variable
    x_name <- x_var
    if (x_type == "Metadata") {
        req(x_var %in% colnames(metadata))
        df <- df %>%
            left_join(get_var_md(x_var) %>% rename(x_value = value), by = "samp_id") %>%
            mutate(x_str = glue("{x_name}: {values}", values = round(x_value, digits = 3)))
    } else if (x_type == "Gene") {
        req(x_var %in% gene_names(dataset))
        egc_x <- get_samples_gene_egc(x_var, dataset, selected_mc) + egc_epsilon
        df <- df %>%
            mutate(x_value = egc_x[df$samp_id]) %>%
            mutate(x_str = glue("{x_name} expression (log2): {expr_text}", expr_text = round(log2(x_value), digits = 2)))
    } else {
        req(x_var %in% cell_type_colors$cell_type)
        df <- df %>%
            left_join(get_cell_type_frac(x_var) %>% rename(x_value = value), by = "samp_id") %>%
            mutate(x_str = glue("{x_name}: {x_values}", x_values = scales::percent(x_value)))
    }

    # set y variable
    y_name <- y_var
    if (y_type == "Metadata") {
        req(y_var %in% colnames(metadata))
        df <- df %>%
            left_join(get_var_md(y_var) %>% rename(y_value = value), by = "samp_id") %>%
            mutate(y_str = glue("{y_name}: {values}", values = round(y_value, digits = 3)))
    } else if (y_type == "Gene") {
        req(y_var %in% gene_names(dataset))
        egc_y <- get_samples_gene_egc(y_var, dataset, selected_mc) + egc_epsilon
        df <- df %>%
            mutate(y_value = egc_y[df$samp_id]) %>%
            mutate(y_str = glue("{y_name} expression (log2): {expr_text}", expr_text = round(log2(y_value), digits = 2)))
    } else {
        req(y_var %in% cell_type_colors$cell_type)
        df <- df %>%
            left_join(get_cell_type_frac(y_var) %>% rename(y_value = value), by = "samp_id") %>%
            mutate(y_str = glue("{y_name}: {y_values}", y_values = scales::percent(y_value)))
    }


    # set color variable
    color_name <- color_var
    color_var_type <- "cont"
    if (!is.null(color_var) && color_var != "None") {
        if (color_type == "Metadata") {
            req(color_var %in% colnames(metadata))
            df <- df %>%
                left_join(get_var_md(color_var) %>% rename(color_value = value), by = "samp_id")

            if (is_numeric_field(df, "color_value")) {
                md_colors <- get_metadata_colors(dataset, color_var, colors = colors, color_breaks = color_breaks, metadata = metadata)
                palette <- circlize::colorRamp2(colors = md_colors$colors, breaks = md_colors$breaks)
                df$color <- palette(df$color_value)
                df$color_values <- df$color_value
                df <- df %>%
                    mutate(color_str = glue("{color_name}: {color_values}", color_values = round(color_value, digits = 3)))
            } else {
                metadata_colors <- get_mc_data(dataset, "metadata_colors")
                if (is.null(metadata_colors[[color_var]])) {
                    categories <- unique(df$color_value)
                    colors <- chameleon::distinct_colors(length(categories))$name
                    names(colors) <- categories
                } else {
                    colors <- metadata_colors[[color_var]]
                }

                df <- df %>%
                    mutate(color_str = paste0(color_name, ": ", color_value))
                color_var_type <- "discrete"
            }
        } else if (color_type == "Gene") {
            req(color_var %in% gene_names(dataset))
            egc_color <- get_samples_gene_egc(color_var, dataset, selected_mc) + egc_epsilon
            df <- df %>%
                mutate(expression = log2(egc_color[df$samp_id]))
            color_breaks <- expr_color_breaks(df$expression, length(expr_colors))
            md_colors <- list(colors = expr_colors, breaks = color_breaks)
            palette <- circlize::colorRamp2(colors = expr_colors, breaks = color_breaks)
            df$color <- palette(df$expression)
            df$color_values <- df$expression

            df <- df %>%
                mutate(color_str = glue("{color_name} (log2): {color_values}\n", color_values = round(expression, digits = 3)))
        } else {
            req(color_var %in% cell_type_colors$cell_type)
            df <- df %>%
                left_join(get_cell_type_frac(color_var) %>% rename(color_value = value), by = "samp_id")

            md_colors <- get_metadata_colors(dataset, "color_value", colors = colors, color_breaks = color_breaks, metadata = df)
            palette <- circlize::colorRamp2(colors = md_colors$colors, breaks = md_colors$breaks)
            df$color <- palette(df$color_value)
            df$color_values <- df$color_value

            df <- df %>%
                mutate(color_str = glue("{color_name}: {color_values}", color_values = scales::percent(color_value)))
        }
    } else {
        df <- df %>%
            mutate(color_str = "")
    }


    # set tooltip
    df <- df %>%
        mutate(
            Sample = paste0(
                glue("{samp_id}\n{x_str}\n{y_str}\n{color_str}\n")
            )
        )


    # set color plotting
    if (!is.null(color_var) && color_var != "None") {
        if (color_var_type == "cont") {
            p <- ggplot(
                data = df,
                aes(
                    x = x_value,
                    y = y_value,
                    fill = color,
                    color = color_values,
                    label = samp_id,
                    customdata = samp_id,
                    tooltip_text = Sample
                )
            ) +
                geom_point(size = point_size) +
                geom_point(size = point_size, shape = 21, stroke = stroke, color = "black") +
                guides(fill = "none")
            p <- p +
                scale_color_gradientn(name = scatter_colorbar_title(color_var, color_type), colors = md_colors$colors, values = scales::rescale(md_colors$breaks), limits = range(md_colors$breaks), oob = scales::squish, labels = if (color_type == "Cell type") scales::percent else waiver()) +
                scale_fill_identity()
        } else {
            p <- ggplot(
                data = df,
                aes(
                    x = x_value,
                    y = y_value,
                    fill = color_value,
                    label = samp_id,
                    customdata = samp_id,
                    tooltip_text = Sample
                )
            ) +
                geom_point(size = point_size) +
                scale_fill_manual(name = color_var, values = colors)
        }
    } else {
        p <- ggplot(
            data = df,
            aes(
                x = x_value,
                y = y_value,
                label = samp_id,
                customdata = samp_id,
                tooltip_text = Sample
            )
        ) +
            geom_point(size = point_size, color = "black")
    }

    p <- p +
        xlab(x_var) +
        ylab(y_var)

    # arrange axis for gene expression
    xylims <- expr_breaks

    if (x_type %in% c("Gene", "Gene module")) {
        xmax <- min(c(1:length(xylims))[xylims >= max(egc_x)])
        xmin <- max(c(1:length(xylims))[xylims <= min(egc_x)])
        p <- p +
            scale_x_continuous(limits = c(xylims[xmin], xylims[xmax]), trans = "log2", breaks = xylims[xmin:xmax], labels = expr_number(xylims[xmin:xmax])) +
            xlab(glue("{x_var} Expression")) +
            theme(axis.text.x = element_text(angle = 30, vjust = 0.5, hjust = 1))
    } else if (x_type == "Cell type") {
        p <- p +
            scale_x_continuous(labels = scales::percent)
    }

    if (y_type %in% c("Gene", "Gene module")) {
        ymax <- min(c(1:length(xylims))[xylims >= max(egc_y)])
        ymin <- max(c(1:length(xylims))[xylims <= min(egc_y)])
        p <- p +
            scale_y_continuous(limits = c(xylims[ymin], xylims[ymax]), trans = "log2", breaks = xylims[ymin:ymax], labels = expr_number(xylims[ymin:ymax])) +
            ylab(glue("{y_var} Expression"))
    } else if (y_type == "Cell type") {
        p <- p +
            scale_y_continuous(labels = scales::percent)
    }


    if (plot_text) {
        p <- p + geom_text(size = 1, color = "black")
    }

    return(p)
}


plot_obs_proj_scatter <- function(dataset,
                                  axis_var,
                                  color_var = NULL,
                                  axis_type = "Metadata",
                                  color_type = NULL,
                                  colors = NULL,
                                  color_breaks = NULL,
                                  metacell_types = get_mc_data(dataset, "metacell_types"),
                                  cell_type_colors = get_mc_data(dataset, "cell_type_colors"),
                                  cell_types = NULL,
                                  point_size = initial_scatters_point_size(dataset),
                                  stroke = initial_scatters_stroke(dataset),
                                  expr_colors = c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0", "#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F"),
                                  plot_text = TRUE,
                                  source = "A") {
    # The hover labels are sent once, in a hovertemplate, and each point's values in its customdata,
    # after the metacell. hover_value() adds a field and returns its placeholder.
    hover_fields <- character(0)
    hover_value <- function(field) {
        hover_fields <<- c(hover_fields, field)
        paste0("%{customdata[", length(hover_fields), "]}")
    }

    atlas_metadata <- get_mc_data(dataset, "metadata", atlas = TRUE)
    query_metadata <- get_mc_data(dataset, "metadata", atlas = FALSE)
    if (!is.null(atlas_metadata)) {
        atlas_metadata <- atlas_metadata %>% mutate(metacell = as.character(metacell))
    }
    if (!is.null(query_metadata)) {
        query_metadata <- query_metadata %>% mutate(metacell = as.character(metacell))
    }

    df <- metacell_types %>%
        mutate(
            `Top genes` = glue("{top1_gene} ({round(top1_lfp, digits=2)}), {top2_gene} ({round(top2_lfp, digits=2)})")
        ) %>%
        mutate(cell_type = factor(cell_type, levels = natural_sort_cell_types(as.character(cell_type_colors$cell_type)))) %>%
        mutate(cell_type = forcats::fct_na_value_to_level(cell_type, "(Missing)")) %>%
        mutate(`Cell type` = cell_type)

    # set axis variables
    correction_factor <- NULL
    axis_name <- axis_var
    if (axis_type == "Metadata") {
        req(atlas_metadata)
        proj_w <- get_mc_data(dataset, "proj_weights")
        req(proj_w)
        # not implemented yet
        req(FALSE)

        # df <- df %>%
        #     select(-any_of(axis_var)) %>%
        #     left_join(metadata %>% select(metacell, !!x_var), by = "metacell") %>%
        #     mutate(x_str = glue("{x_name}: {x_values}", x_values = round(!!sym(x_var), digits = 3)))
    } else {
        egc_obs <- get_gene_egc(axis_var, dataset, corrected = TRUE) + egc_epsilon
        egc_proj <- get_gene_egc(axis_var, dataset, projected = TRUE) + egc_epsilon

        x_var <- glue("{axis_var} - observed (corrected)")
        y_var <- glue("{axis_var} - projected")
        df <- df %>%
            mutate(!!x_var := egc_obs[metacell], !!y_var := egc_proj[metacell]) %>%
            mutate(x_text = expr_number(!!sym(x_var)), y_text = expr_number(!!sym(y_var)))
        axis_hover <- paste0(axis_name, " obs: ", hover_value("x_text"), "<br />", axis_name, " proj: ", hover_value("y_text"))

        # get correction factor if exists
        gene_qc <- get_gene_qc(dataset)
        if (!is.null(gene_qc) && has_name(gene_qc, "correction_factor") && axis_var %in% gene_qc$gene) {
            correction_factor <- gene_qc$correction_factor[gene_qc$gene == axis_var]
        }
    }

    categorical_md <- FALSE
    color_name <- color_var
    if (is.null(color_var)) {
        df <- df %>%
            mutate(color = cell_type, color_values = cell_type)
        color_hover <- paste0("Cell type: ", hover_value("Cell type"))
    } else if (color_type == "Metadata") {
        if (grepl("_atlas$", color_var) && !is.null(atlas_metadata) && has_name(atlas_metadata, sub("_atlas$", "", color_var))) {
            req(atlas_metadata)
            proj_w <- get_mc_data(dataset, "proj_weights")
            req(proj_w)
            color_var <- sub("_atlas$", "", color_var)
            color_name <- color_var
            proj_md <- proj_w %>%
                left_join(
                    atlas_metadata %>%
                        select(atlas = metacell, !!color_var),
                    by = "atlas"
                ) %>%
                group_by(query) %>%
                summarise(!!color_var := sum(weight * !!sym(color_var))) %>%
                rename(metacell = query)

            df <- df %>%
                select(-any_of(color_var)) %>%
                left_join(proj_md, by = "metacell")

            md_colors <- get_metadata_colors(dataset, color_var, colors = colors, color_breaks = color_breaks, metadata = atlas_metadata, atlas = TRUE)
        } else {
            req(query_metadata)
            df <- df %>%
                select(-any_of(color_var)) %>%
                left_join(query_metadata %>% select(metacell, !!color_var), by = "metacell")
            md_colors <- get_metadata_colors(dataset, color_var, colors = colors, color_breaks = color_breaks, metadata = query_metadata)
            categorical_md <- !is_numeric_field(query_metadata, color_var)
        }

        if (categorical_md) {
            df <- df %>%
                mutate(color = !!sym(color_var), color_values = !!sym(color_var))
            color_hover <- paste0(color_name, ": ", hover_value("color_values"))
        } else {
            palette <- circlize::colorRamp2(colors = md_colors$colors, breaks = md_colors$breaks)
            df$color <- palette(df[[color_var]])
            df$color_values <- df[[color_var]]
            df <- df %>%
                mutate(color_text = round(!!sym(color_var), digits = 3))
            color_hover <- paste0(color_name, ": ", hover_value("color_text"), "<br />Cell type: ", hover_value("Cell type"))
        }
    } else if (color_type == "Gene") {
        egc_color <- get_gene_egc(color_var, dataset) + egc_epsilon
        df <- df %>%
            mutate(expression = log2(egc_color[df$metacell]))
        color_breaks <- expr_color_breaks(df$expression, length(expr_colors))
        md_colors <- list(colors = expr_colors, breaks = color_breaks)
        palette <- circlize::colorRamp2(colors = expr_colors, breaks = color_breaks)
        df$color <- palette(df$expression)
        df$color_values <- df$expression

        df <- df %>%
            mutate(color_text = round(expression, digits = 3))
        color_hover <- paste0(color_name, ": ", hover_value("color_text"), "<br />Cell type: ", hover_value("Cell type"))
    }

    hovertemplate <- paste0("Metacell: %{customdata[0]}<br />", axis_hover, "<br />", color_hover, "<br />Top genes: ", hover_value("Top genes"))
    if (has_name(df, "Age")) {
        df <- df %>%
            mutate(age_text = round(Age, digits = 2))
        hovertemplate <- paste0(hovertemplate, "<br />Metacell age (E[t]): ", hover_value("age_text"))
    }
    if (!is.null(correction_factor)) {
        hovertemplate <- paste0(hovertemplate, "<br />Correction factor: ", round(correction_factor, 3))
    }

    p <- ggplot(
        data = df,
        aes(
            x = !!sym(x_var),
            y = !!sym(y_var),
            fill = color,
            color = color_values,
            label = metacell,
            customdata = metacell
        )
    ) +
        xlab(x_var) +
        ylab(y_var) +
        geom_abline(linetype = "dashed")

    if (isTRUE(correction_factor > 0)) { # 0: not in the atlas
        p <- p +
            geom_abline(intercept = -log2(correction_factor), slope = 1, linetype = "dotted", color = "red")
    }

    # set color plotting
    if (is.null(color_var)) {
        col_to_ct <- get_cell_type_colors(dataset, cell_type_colors)
        p <- p +
            geom_point(size = point_size, shape = 21, stroke = stroke, color = "black") +
            scale_fill_manual(values = col_to_ct) +
            guides(color = "none")
    } else if (categorical_md) {
        p <- p +
            geom_point(size = point_size, shape = 21, stroke = stroke, color = "black") +
            scale_fill_manual(name = wrap_legend_title(color_var), values = md_colors) +
            guides(color = "none")
    } else {
        # no guides(fill = "none") here: ggplotly splits traces by aesthetics whose guide is "none",
        # which would create a trace per distinct fill color. scale_fill_identity has no legend anyway.
        p <- p +
            geom_point(size = point_size) +
            geom_point(size = point_size, shape = 21, stroke = stroke, color = "black")

        p <- p +
            scale_color_gradientn(name = scatter_colorbar_title(color_var, color_type), colors = md_colors$colors, values = scales::rescale(md_colors$breaks), limits = range(md_colors$breaks), oob = scales::squish) +
            scale_fill_identity()
    }

    # arrange axis for gene expression
    xylims <- expr_breaks

    if (axis_type %in% c("Gene", "Gene module")) {
        xmax <- min(c(1:length(xylims))[xylims >= max(egc_obs) - 1e-10])
        xmin <- max(c(1:length(xylims))[xylims <= min(egc_obs) + 1e-10])
        ymax <- min(c(1:length(xylims))[xylims >= max(egc_proj) - 1e-10])
        ymin <- max(c(1:length(xylims))[xylims <= min(egc_proj) + 1e-10])
        p <- p +
            scale_x_continuous(limits = c(xylims[xmin], xylims[xmax]), trans = "log2", breaks = xylims[xmin:xmax], labels = expr_number(xylims[xmin:xmax])) +
            xlab(glue("{x_var} Expression")) +
            scale_y_continuous(limits = c(xylims[ymin], xylims[ymax]), trans = "log2", breaks = xylims[ymin:ymax], labels = expr_number(xylims[ymin:ymax])) +
            ylab(glue("{y_var} Expression")) +
            theme(axis.text.x = element_text(angle = 30, vjust = 0.5, hjust = 1))
    }

    if (plot_text) {
        p <- p + geom_text(size = 1, color = "black")
    }

    plotly::ggplotly(p, tooltip = "none", source = source) %>%
        set_hovertemplate(df, "metacell", hover_fields, paste0(hovertemplate, "<extra></extra>"))
}
