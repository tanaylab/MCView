# The cell types in the order the user defined: the `order` column of cell_type_colors (its rows' order
# when it has none). With `cell_types`: only these (e.g. the cell types of the metacells), with those that
# have no color (e.g. "(Missing)") at the end.
cell_types_in_order <- function(cell_type_colors, cell_types = NULL) {
    if (rlang::has_name(cell_type_colors, "order")) {
        cell_type_colors <- cell_type_colors %>% arrange(order)
    }
    res <- unique(as.character(cell_type_colors$cell_type))
    if (!is.null(cell_types)) {
        cell_types <- unique(as.character(cell_types[!is.na(cell_types)]))
        res <- c(intersect(res, cell_types), setdiff(cell_types, res))
    }
    return(res)
}

# Shows the y axis (the x axis when coord_flip is TRUE) in custom_ylim. A coordinate system and not a scale, whose
# limits would drop the values out of them before the box plots are calculated. A log axis can't start at 0 or below:
# it then starts at the lowest positive value.
cell_type_plot_coord <- function(custom_ylim, values, log_scale = FALSE, coord_flip = FALSE) {
    if (!is.null(custom_ylim) && log_scale && custom_ylim[1] <= 0) {
        values <- values[is.finite(values) & values > 0]
        if (length(values) > 0 && min(values) < custom_ylim[2]) {
            custom_ylim[1] <- min(values)
        } else {
            custom_ylim <- NULL
        }
    }
    if (coord_flip) {
        return(coord_flip(ylim = custom_ylim))
    }
    return(coord_cartesian(ylim = custom_ylim))
}

cell_type_plot_number <- function(x) as.character(signif(x, 3))

# The box plots, violins or points of the metacells in the Cell types plots. `df` has a row per metacell, with the
# columns "X axis", "Facet variable" (when there are facets) and `var` (the y axis), and `groups` is
# cell_type_plot_groups() of it. The points have the metacell as customdata. The hover text of a box or a violin is in
# points at its quartiles, which cell_type_plotly() makes invisible.
# A group of few metacells (in cell_type_plot_min_group) is shown as points only, as their quartiles or density would say
# little about the group.
cell_type_plot_layers <- function(df, groups, var, plot_type) {
    few <- df %>% semi_join(groups %>% filter(n < cell_type_plot_min_group), by = intersect(c("X axis", "Facet variable"), names(groups)))
    many <- df %>% anti_join(few, by = "metacell")
    all_categories <- geom_blank() # first, so that the axis has all the categories in their order

    if (plot_type == "sina") {
        # (the outliers are among the points)
        return(suppressWarnings(list( # (customdata is known only to plotly)
            all_categories,
            if (nrow(many) > 0) geom_boxplot(data = many, outlier.shape = NA, alpha = 0.4),
            ggforce::geom_sina(aes(group = `X axis`, customdata = metacell), scale = "width", maxwidth = 0.8, shape = 21, stroke = 0.2)
        )))
    }

    suppressWarnings(c(
        all_categories,
        if (nrow(many) > 0) {
            list(
                if (plot_type == "violin") geom_violin(data = many, scale = "width") else geom_boxplot(data = many),
                geom_point(data = groups %>% filter(n >= cell_type_plot_min_group) %>% tidyr::unnest("quartiles"), aes(y = quartiles, group = `X axis`, text = hover))
            )
        },
        if (nrow(few) > 0) geom_point(data = few, aes(group = `X axis`, customdata = metacell), shape = 21, stroke = 0.2)
    ))
}

# The least number of metacells of a group with a box plot or a violin
cell_type_plot_min_group <- 12

# The number of metacells, the quartiles and the hover text of each group (category of the x axis, in each facet) of the
# Cell types plots. The quartiles are calculated on the scale of the axis, as the box plots are.
cell_type_plot_groups <- function(df, var, value_log = FALSE, format_value = cell_type_plot_number) {
    trans <- if (value_log) log2 else identity
    back <- if (value_log) function(x) 2^x else identity
    df %>%
        mutate(value = trans(as.numeric(.data[[var]]))) %>%
        filter(is.finite(value)) %>%
        group_by(across(any_of(c("X axis", "Facet variable")))) %>%
        summarise(n = n(), quartiles = list(back(unname(quantile(value, c(0, 0.25, 0.5, 0.75, 1))))), .groups = "drop") %>%
        mutate(hover = purrr::map2_chr(n, quartiles, ~ {
            v <- format_value(.y)
            glue("{scales::comma(.x)} {ifelse(.x == 1, 'metacell', 'metacells')}<br />median: {v[3]}<br />quartiles: {v[2]}, {v[4]}<br />range: {v[1]}, {v[5]}")
        })) %>%
        mutate(hover = paste0(`X axis`, if (has_name(., "Facet variable")) paste0(", ", `Facet variable`), "<br />", hover))
}

# The colors of the categories of a metadata field on the x axis: the same as in the other plots colored by the field, and
# gray for metacells without a value
cell_type_plot_metadata_colors <- function(dataset, var, metadata, categories) {
    colors <- get_metadata_colors(dataset, var, metadata = metadata)
    categories <- unique(as.character(categories))
    colors <- rlang::set_names(unlist(colors)[categories], categories)
    colors[is.na(colors)] <- "gray"
    colors
}

# The room that the names of the categories need in the Cell types plots (px)
cell_type_plot_category_px <- 15

# How the panels (facets) of a Cell types plot are arranged: wide enough for their names and for the names of the x axis,
# so that they are one under the other when there are many cell types. They have the same x axis, with its names at the
# bottom, unless the names are short and the bottom may be out of view, or the panels are the categories of the x axis
# (`same_as_x`), whose names are then only above the panels.
cell_type_plot_panels <- function(df, coord_flip = FALSE, same_as_x = FALSE) {
    n_panels <- n_distinct(df$`Facet variable`)
    x_names <- unique(as.character(df$`X axis`))
    panel_width <- max(
        110, nchar(unique(as.character(df$`Facet variable`))) * 6, na.rm = TRUE,
        if (!coord_flip && !same_as_x) length(x_names) * cell_type_plot_category_px
    )
    n_cols <- max(1, min(ceiling(sqrt(n_panels)) + 1, floor(1000 / panel_width)))
    n_rows <- ceiling(n_panels / n_cols)
    list(
        n_rows = n_rows,
        # (ggplotly() places the panels as if they were in the least columns with this number of rows)
        n_cols = ceiling(n_panels / n_rows),
        same_as_x = same_as_x,
        names_in_panels = !same_as_x && !coord_flip && n_rows > 4 && max(nchar(x_names), na.rm = TRUE) <= 10
    )
}

cell_type_plot_facets <- function(panels) {
    list(
        facet_wrap(~`Facet variable`, ncol = panels$n_cols, scales = if (panels$same_as_x || panels$names_in_panels) "free_x" else "fixed"),
        theme(strip.background = element_blank(), strip.text = element_text(size = 8)),
        if (panels$same_as_x) theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    )
}

# The least height (px) in which the names and the panels of a Cell types plot are readable: the plot scrolls when its box
# is lower (see inst/app/www/plot_height.js). `x_names`, `y_names`: of the categories on the axes of the plot as shown.
cell_type_plot_min_height <- function(x_names = NULL, y_names = NULL, panels = list(n_rows = 1, names_in_panels = FALSE)) {
    panel_height <- max(if (panels$n_rows > 1) 110, length(unique(y_names)) * cell_type_plot_category_px)
    names_height <- max(nchar(as.character(unique(x_names))), 5, na.rm = TRUE) * 6.5
    round(panels$n_rows * panel_height + (if (panels$names_in_panels) panels$n_rows else 1) * names_height + 70)
}

# The plotly figure of a plot of cell_type_gene_boxplot(), cell_type_metadata_boxplot() or cell_type_metadata_confusion()
cell_type_plotly <- function(p, source = "cell_type_boxplot", point_size = 1) {
    info <- attr(p, "cell_type_plot")
    min_height <- info$min_height
    # (the size is for the distances between the panels. The plot has the size of its box, and at least min_height)
    fig <- plotly::ggplotly(p, source = source, width = 1050, height = max(540, min_height), tooltip = if (is.null(info$groups)) "all" else "text")
    fig$x$layout$width <- NULL
    fig$x$layout$height <- NULL
    fig$x$minHeight <- min_height

    fig$x$layout$margin$l <- fig$x$layout$margin$l + 15
    if (isTRUE(info$facets)) {
        # room for the plot's buttons above the names of the panels
        fig$x$layout$margin$t <- fig$x$layout$margin$t + 15
        if (min_height > 700) { # the title of the y axis would be out of view in the middle
            fig$x$layout$annotations <- purrr::map(fig$x$layout$annotations, function(a) {
                if (identical(a$annotationType, "axis") && isTRUE(a$textangle == -90)) a[c("y", "yanchor")] <- list(1, "top")
                a
            })
        }
    } else {
        # keep the titles of the axes away from the names of the categories
        fig$x$layout$xaxis[c("automargin", "title")] <- list(TRUE, c(fig$x$layout$xaxis$title, standoff = 8))
        fig$x$layout$yaxis$title$standoff <- 8
        if (isTRUE(info$coord_flip)) { # above, as the bottom may be out of view
            fig$x$layout$yaxis$automargin <- TRUE
            fig$x$layout$xaxis$side <- "top"
            fig$x$layout$xaxis$tickangle <- 0
            fig$x$layout$margin[c("t", "b")] <- list(70, 10)
        }
    }

    fig$x$data <- purrr::discard(fig$x$data, ~ is.null(.x$type)) # (of geom_blank())
    has_points <- any(purrr::map_lgl(fig$x$data, ~ !is.null(.x$customdata)))
    # in pixels, and smaller than in the scatter plots, as each cell type has a narrow column
    point_size <- max(if (nrow(p$data) > 5000) 4 else 5, round(2.65 * point_size, 1))
    fig$x$data <- purrr::map(fig$x$data, function(tr) {
        if (identical(tr$type, "box")) {
            # (its hover would show the values in the units of the axis: their log2, when the axis is logarithmic)
            tr$hoverinfo <- "skip"
            tr$marker$size <- point_size
            tr$marker$line$width <- 0.2
            tr$marker$outliercolor <- NULL
            tr$marker$color <- tr$fillcolor
            # (without outliers the whiskers would reach them)
            tr$boxpoints <- "outliers"
            tr$marker$opacity <- if (identical(info$plot_type, "sina")) 0 else 1
            tr$line$width <- 1
        } else if (identical(tr$type, "scatter") && identical(tr$mode, "lines") && identical(tr$fill, "toself")) { # violins
            tr$text <- NULL
            tr$hoverinfo <- "skip"
            tr$line$width <- 1
        } else if (identical(tr$type, "scatter") && identical(tr$mode, "markers")) {
            if (any(grepl("quartiles: ", tr$text[1], fixed = TRUE))) {
                tr$marker$opacity <- 0
                tr$marker$size <- 20
            } else {
                tr$marker$size <- point_size
                tr$marker$line$width <- 0.2
            }
        }
        tr
    })
    if (has_points) {
        # the hover text of the points: the metacell, its categories and value, and its group
        df <- p$data %>%
            select(metacell, any_of(c("cell_type", "X axis", "Facet variable")), value = !!sym(info$var)) %>%
            left_join(info$groups, by = intersect(c("X axis", "Facet variable"), names(info$groups))) %>%
            mutate(n = scales::comma(n), value = info$format_value(value), median = info$format_value(purrr::map_dbl(quartiles, ~ .x[3] %||% NA_real_)))
        labels <- c("X axis" = info$x_label, "cell_type" = "Cell type", "Facet variable" = info$facet_label, "value" = info$var)
        labels <- labels[names(labels) %in% names(df) & !duplicated(labels)]
        lines <- c("Metacell", labels, "Metacells in the group", "Median of the group")
        template <- paste0(lines, ": %{customdata[", seq_along(lines) - 1, "]}", collapse = "<br />")
        fig <- set_hovertemplate(fig, df, "metacell", c(names(labels), "n", "median"), paste0(template, "<extra></extra>"), build = FALSE)
    }
    fig
}

cell_type_gene_boxplot <- function(gene,
                                   dataset,
                                   cell_types = NULL,
                                   metacell_types = get_mc_data(dataset, "metacell_types"),
                                   cell_type_colors = get_mc_data(dataset, "cell_type_colors"),
                                   egc_gene = NULL,
                                   plot_type = "boxplot",
                                   custom_ylim = NULL,
                                   x_axis_var = "cell_type",
                                   x_axis_categories = NULL,
                                   facet_var = NULL,
                                   coord_flip = FALSE,
                                   log_scale = FALSE) {
    egc_gene <- egc_gene %||% get_gene_egc(gene, dataset) + egc_epsilon

    # Prepare base data
    df <- metacell_types %>%
        mutate(
            !!gene := egc_gene[metacell]
        )

    # Handle x-axis variable
    if (x_axis_var == "cell_type") {
        if (!is.null(cell_types)) {
            df <- df %>% filter(cell_type %in% cell_types)
        }

        if (nrow(df) == 0) {
            return(NULL)
        }

        df <- df %>%
            mutate(cell_type = factor(cell_type, levels = cell_types_in_order(cell_type_colors))) %>%
            mutate(cell_type = forcats::fct_na_value_to_level(cell_type, "(Missing)")) %>%
            rename(`X axis` = cell_type)

        x_label <- "Cell type"
    } else {
        if (!is.null(cell_types)) {
            df <- df %>% filter(cell_type %in% cell_types)
        }

        # Handle metadata x-axis
        metadata <- get_mc_data(dataset, "metadata")
        req(metadata)

        df <- df %>%
            mutate(metacell = as.character(metacell)) %>%
            left_join(metadata %>% select(metacell, !!x_axis_var), by = "metacell")

        # Filter by selected categories
        if (!is.null(x_axis_categories)) {
            df <- df %>% filter(!!sym(x_axis_var) %in% x_axis_categories)
        }

        if (nrow(df) == 0) {
            return(NULL)
        }

        df <- df %>%
            mutate(!!sym(x_axis_var) := factor(!!sym(x_axis_var))) %>%
            mutate(!!sym(x_axis_var) := forcats::fct_na_value_to_level(!!sym(x_axis_var), "(Missing)")) %>%
            rename(`X axis` = !!x_axis_var)

        x_label <- x_axis_var
    }

    # Handle faceting
    if (!is.null(facet_var)) {
        if (facet_var == "cell_type") {
            # Facet by cell type (already have cell_type column)
            df <- df %>%
                mutate(`Facet variable` = if (x_axis_var == "cell_type") factor(`X axis`) else factor(cell_type, levels = cell_types_in_order(cell_type_colors, cell_type)))
            facet_label <- "Cell type"
        } else {
            # Facet by metadata variable
            metadata <- get_mc_data(dataset, "metadata")
            if (!is.null(metadata) && facet_var %in% colnames(metadata)) {
                df <- df %>%
                    mutate(metacell = as.character(metacell)) %>%
                    left_join(metadata %>% select(metacell, !!facet_var), by = "metacell") %>%
                    mutate(`Facet variable` = factor(!!sym(facet_var)))
                facet_label <- facet_var
            } else {
                facet_var <- NULL # Invalid facet variable
            }
        }
    }

    # Handle colors
    if (x_axis_var == "cell_type") {
        col_to_ct <- get_cell_type_colors(dataset, cell_type_colors)
        fill_colors <- col_to_ct
        df <- df %>%
            mutate(`X axis` = factor(`X axis`, levels = unique(c(cell_types_in_order(cell_type_colors), "(Missing)"))))
    } else {
        fill_colors <- cell_type_plot_metadata_colors(dataset, x_axis_var, metadata, df$`X axis`)
    }

    # Handle y-axis scaling
    if (!is.null(custom_ylim)) {
        # The custom limits are set by cell_type_plot_coord()
        if (log_scale) {
            y_scale <- scale_y_log10()
        } else {
            y_scale <- scale_y_continuous()
        }
    } else if (log_scale) {
        # Log scale without custom limits
        y_scale <- scale_y_log10()
    } else {
        # Default gene expression scaling (log2 with expression breaks)
        ylims <- expr_breaks
        ymax <- min(c(1:length(ylims))[ylims >= max(egc_gene)])
        ymin <- max(c(1:length(ylims))[ylims <= min(egc_gene)])
        breaks <- ylims[ymin:ymax]
        if (!is.null(facet_var)) { # (the panels are low)
            breaks <- thin_log_breaks(breaks)
        }
        y_scale <- scale_y_continuous(limits = c(ylims[ymin], ylims[ymax]), trans = "log2", breaks = breaks, labels = expr_number(breaks))
    }

    groups <- cell_type_plot_groups(df, gene, value_log = is.null(custom_ylim) || log_scale, format_value = expr_number)

    p <- df %>%
        ggplot(aes(x = `X axis`, y = !!sym(gene), fill = `X axis`))

    p <- p + cell_type_plot_layers(df, groups, gene, plot_type)

    # Create y-axis label
    y_label <- if (log_scale) {
        glue("{gene} Expression (log10)")
    } else {
        glue("{gene} Expression")
    }

    p <- p +
        scale_fill_manual(values = fill_colors) +
        y_scale +
        xlab(x_label) +
        ylab(y_label) +
        guides(fill = "none") +
        theme(axis.text.x = element_text(angle = 90, hjust = 1))

    # Add faceting if specified
    if (!is.null(facet_var)) {
        panels <- cell_type_plot_panels(df, coord_flip, same_as_x = identical(facet_var, x_axis_var))
        p <- p + cell_type_plot_facets(panels)
    }

    p <- p + cell_type_plot_coord(custom_ylim, df[[gene]], log_scale, coord_flip)

    # for cell_type_plotly()
    names_shown <- if (!identical(facet_var, x_axis_var)) df$`X axis`
    attr(p, "cell_type_plot") <- list(
        groups = groups, var = gene, plot_type = plot_type, x_label = x_label, facet_label = if (!is.null(facet_var)) facet_label, format_value = expr_number,
        min_height = cell_type_plot_min_height(
            x_names = if (!coord_flip) names_shown,
            y_names = if (coord_flip) names_shown,
            panels = if (!is.null(facet_var)) panels else list(n_rows = 1, names_in_panels = FALSE)
        ),
        coord_flip = coord_flip, facets = !is.null(facet_var)
    )

    return(p)
}

cell_type_metadata_boxplot <- function(var,
                                       dataset,
                                       cell_types = NULL,
                                       metadata = NULL,
                                       metacell_types = get_mc_data(dataset, "metacell_types"),
                                       cell_type_colors = get_mc_data(dataset, "cell_type_colors"),
                                       plot_type = "boxplot",
                                       custom_ylim = NULL,
                                       x_axis_var = "cell_type",
                                       x_axis_categories = NULL,
                                       facet_var = NULL,
                                       coord_flip = FALSE,
                                       log_scale = FALSE) {
    metadata <- metadata %||% get_mc_data(dataset, "metadata")

    metadata <- metadata %>%
        mutate(metacell = as.character(metacell))

    df <- metacell_types %>%
        select(-any_of(var)) %>%
        left_join(metadata %>% select(metacell, !!var), by = "metacell")

    # Handle x-axis variable
    if (x_axis_var == "cell_type") {
        if (!is.null(cell_types)) {
            df <- df %>% filter(cell_type %in% cell_types)
        }

        if (nrow(df) == 0) {
            return(NULL)
        }

        df <- df %>%
            mutate(cell_type = factor(cell_type, levels = cell_types_in_order(cell_type_colors))) %>%
            mutate(cell_type = forcats::fct_na_value_to_level(cell_type, "(Missing)")) %>%
            rename(`X axis` = cell_type)

        x_label <- "Cell type"
    } else {
        if (!is.null(cell_types)) {
            df <- df %>% filter(cell_type %in% cell_types)
        }

        # Handle metadata x-axis - need to join with x-axis metadata if different from y-axis
        if (x_axis_var != var) {
            df <- df %>%
                left_join(metadata %>% select(metacell, !!x_axis_var), by = "metacell")
        }

        # Filter by selected categories
        if (!is.null(x_axis_categories)) {
            df <- df %>% filter(!!sym(x_axis_var) %in% x_axis_categories)
        }

        if (nrow(df) == 0) {
            return(NULL)
        }

        df <- df %>%
            mutate(!!sym(x_axis_var) := factor(!!sym(x_axis_var))) %>%
            mutate(!!sym(x_axis_var) := forcats::fct_na_value_to_level(!!sym(x_axis_var), "(Missing)")) %>%
            rename(`X axis` = !!x_axis_var)

        x_label <- x_axis_var
    }

    # Handle faceting
    if (!is.null(facet_var)) {
        if (facet_var == "cell_type") {
            # Facet by cell type (already have cell_type column)
            df <- df %>%
                mutate(`Facet variable` = if (x_axis_var == "cell_type") factor(`X axis`) else factor(cell_type, levels = cell_types_in_order(cell_type_colors, cell_type)))
            facet_label <- "Cell type"
        } else {
            # Facet by metadata variable
            if (!is.null(metadata) && facet_var %in% colnames(metadata)) {
                # Need to join facet metadata if different from x-axis or y-axis
                if (facet_var != var && (x_axis_var == "cell_type" || facet_var != x_axis_var)) {
                    df <- df %>%
                        left_join(metadata %>% select(metacell, !!facet_var), by = "metacell")
                }
                df <- df %>%
                    mutate(`Facet variable` = factor(!!sym(facet_var)))
                facet_label <- facet_var
            } else {
                facet_var <- NULL # Invalid facet variable
            }
        }
    }

    # Handle colors
    if (x_axis_var == "cell_type") {
        col_to_ct <- get_cell_type_colors(dataset, cell_type_colors)
        fill_colors <- col_to_ct
        df <- df %>%
            mutate(`X axis` = factor(`X axis`, levels = unique(c(cell_types_in_order(cell_type_colors), "(Missing)"))))
    } else {
        fill_colors <- cell_type_plot_metadata_colors(dataset, x_axis_var, metadata, df$`X axis`)
    }

    groups <- cell_type_plot_groups(df, var, value_log = log_scale, format_value = cell_type_plot_number)

    p <- df %>%
        ggplot(aes(x = `X axis`, y = !!sym(var), fill = `X axis`))

    p <- p + cell_type_plot_layers(df, groups, var, plot_type)

    # Handle y-axis scaling
    if (!is.null(custom_ylim)) {
        # The custom limits are set by cell_type_plot_coord()
        if (log_scale) {
            y_scale <- scale_y_log10()
        } else {
            y_scale <- scale_y_continuous()
        }
    } else if (log_scale) {
        # Log scale without custom limits
        y_scale <- scale_y_log10()
    } else {
        # Default scaling
        y_scale <- NULL
    }

    # Create y-axis label
    y_label <- if (log_scale) {
        glue("{var} (log10)")
    } else {
        var
    }

    p <- p +
        scale_fill_manual(values = fill_colors) +
        xlab(x_label) +
        ylab(y_label) +
        guides(fill = "none") +
        theme(axis.text.x = element_text(angle = 90, hjust = 1))

    if (!is.null(y_scale)) {
        p <- p + y_scale
    }

    # Add faceting if specified
    if (!is.null(facet_var)) {
        panels <- cell_type_plot_panels(df, coord_flip, same_as_x = identical(facet_var, x_axis_var))
        p <- p + cell_type_plot_facets(panels)
    }

    p <- p + cell_type_plot_coord(custom_ylim, df[[var]], log_scale, coord_flip)

    # for cell_type_plotly()
    names_shown <- if (!identical(facet_var, x_axis_var)) df$`X axis`
    attr(p, "cell_type_plot") <- list(
        groups = groups, var = var, plot_type = plot_type, x_label = x_label, facet_label = if (!is.null(facet_var)) facet_label, format_value = cell_type_plot_number,
        min_height = cell_type_plot_min_height(
            x_names = if (!coord_flip) names_shown,
            y_names = if (coord_flip) names_shown,
            panels = if (!is.null(facet_var)) panels else list(n_rows = 1, names_in_panels = FALSE)
        ),
        coord_flip = coord_flip, facets = !is.null(facet_var)
    )

    return(p)
}

cell_type_metadata_confusion <- function(var,
                                         dataset,
                                         cell_types = NULL,
                                         color_by = "Cell type",
                                         metadata = NULL,
                                         metacell_types = get_mc_data(dataset, "metacell_types"),
                                         cell_type_colors = get_mc_data(dataset, "cell_type_colors")) {
    metadata <- metadata %||% get_mc_data(dataset, "metadata")

    metadata <- metadata %>%
        mutate(metacell = as.character(metacell))

    # a field with the name of the column of the cell types
    field <- var
    if (field == "cell_type") {
        var <- "cell_type (metadata)"
    }

    df <- metacell_types %>%
        select(-any_of(var)) %>%
        left_join(metadata %>% select(metacell, !!var := !!field), by = "metacell")

    if (!is.null(cell_types)) {
        df <- df %>% filter(cell_type %in% cell_types)
    }

    if (nrow(df) == 0) {
        return(NULL)
    }

    df <- df %>%
        mutate(cell_type = factor(cell_type, levels = natural_sort_cell_types(as.character(cell_type_colors$cell_type)))) %>%
        mutate(cell_type = if (anyNA(cell_type)) forcats::fct_na_value_to_level(cell_type, "(Missing)") else cell_type) %>%
        mutate(!!var := if (anyNA(!!sym(var))) forcats::fct_na_value_to_level(factor(!!sym(var)), "(Missing)") else factor(!!sym(var)))

    df <- df %>%
        count(cell_type, !!sym(var), .drop = FALSE) %>%
        group_by(cell_type) %>%
        mutate(n_tot = sum(n), p_cell_type = n / n_tot) %>%
        ungroup() %>%
        group_by(!!sym(var)) %>%
        mutate(n_tot_md = sum(n), p_md = n / n_tot_md) %>%
        ungroup() %>%
        tidyr::replace_na(replace = list(p_cell_type = 0, p_md = 0)) %>%
        mutate(
            `# of metacells` = n,
            `total # of cell type metacells` = n_tot,
            !!sym(glue("total # of {var} metacells")) := n_tot_md,
            `% of cell type metacells` = glue("{scales::percent(p_cell_type)} ({n}/{n_tot})"),
            !!sym(glue("% of {var} metacells")) := glue("{scales::percent(p_md)} ({n}/{n_tot_md})")
        ) %>%
        rename(`Cell type` = cell_type)

    if (color_by == "X axis") {
        df <- df %>% mutate(color = p_cell_type)
        label <- "% Cell type"
    } else {
        df <- df %>% mutate(color = p_md)
        label <- glue("% {var}")
    }

    fracs_mat <- df %>%
        distinct(`Cell type`, !!sym(var), color) %>%
        spread(`Cell type`, color) %>%
        column_to_rownames(var) %>%
        as.matrix()

    ord <- slanter::slanted_orders(fracs_mat)

    df <- df %>%
        mutate(`Cell type` = factor(`Cell type`, levels = colnames(fracs_mat)[ord$cols])) %>%
        mutate(!!sym(var) := factor(!!sym(var), levels = rownames(fracs_mat)[ord$rows]))

    p <- df %>%
        ggplot(aes(
            x = `Cell type`,
            y = !!sym(var),
            lab1 = `# of metacells`,
            lab2 = `total # of cell type metacells`,
            lab3 = !!sym(glue("total # of {var} metacells")),
            lab4 = `% of cell type metacells`,
            lab5 = !!sym(glue("% of {var} metacells")),
            fill = color
        )) +
        geom_tile() +
        scale_fill_gradientn(
            colors = c("white", "#F4A582", "#D6604D", "#B2182B", "#67001F", "black"),
            name = label,
            labels = scales::percent,
            limits = c(0, 1)
        ) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1))

    attr(p, "cell_type_plot") <- list(min_height = cell_type_plot_min_height(x_names = df$`Cell type`, y_names = df[[var]]))

    return(p)
}
