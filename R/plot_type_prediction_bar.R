plot_type_predictions_bar <- function(dataset, metacell_types, cell_type_colors) {
    renderPlot(
        {
            df_fracs <- get_mc_data(dataset(), "query_atlas_cell_type_fracs")
            req(!is.null(df_fracs))
            req(has_atlas(dataset()))
            atlas_colors <- get_mc_data(dataset(), "cell_type_colors", atlas = TRUE)
            atlas_colors <- atlas_colors %>%
                select(cell_type, color) %>%
                deframe()

            fracs_mat <- df_fracs %>%
                spread(type, fraction) %>%
                column_to_rownames("metacell") %>%
                as.matrix()

            ord <- slanter::slanted_orders(fracs_mat)

            df_fracs <- df_fracs %>%
                mutate(metacell = factor(metacell, levels = rownames(fracs_mat)[ord$rows])) %>%
                mutate(type = factor(type, levels = colnames(fracs_mat)[ord$cols]))

            # Stack the bars here (first type on top) instead of with geom_col(): ggplot stacks each
            # metacell separately, which takes ~45s for 15K metacells. Most fractions are zero.
            # (ave() rather than a grouped mutate, which took ~0.4s for 15K metacells)
            df_fracs <- df_fracs %>%
                filter(fraction > 0) %>%
                mutate(i = row_number()) %>%
                arrange(metacell, desc(type)) %>%
                mutate(ymax = ave(fraction, metacell, FUN = cumsum), ymin = ave(ymax, metacell, FUN = function(x) c(0, x[-length(x)]))) %>%
                arrange(i)

            p_fracs <- df_fracs %>%
                ggplot(aes(x = metacell, y = (ymin + ymax) / 2, height = ymax - ymin, fill = type, customdata = metacell)) +
                geom_tile(width = 0.9) +
                scale_fill_manual(name = "", values = atlas_colors) +
                theme(
                    panel.grid.minor = element_blank(),
                    panel.grid.major = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()
                ) +
                scale_x_discrete(drop = FALSE) +
                scale_y_continuous(expand = c(0, 0)) +
                ylab("Fraction of atlas cell types") +
                xlab("Query metacells (strip: their cell type)") +
                guides(fill = "none")

            cell_type_colors <- cell_type_colors() %>%
                select(cell_type, color) %>%
                deframe()

            p_annot <- metacell_types() %>%
                mutate(metacell = factor(metacell, levels = rownames(fracs_mat)[ord$rows])) %>%
                ggplot(aes(x = metacell, y = 1, fill = cell_type)) +
                geom_raster() +
                scale_fill_manual(name = "", values = cell_type_colors) +
                theme_void() +
                ggplot2::theme(panel.border = ggplot2::element_rect(size = 0.2, color = "black", fill = NA))

            p <- cowplot::insert_xaxis_grob(p_fracs, p_annot, grid::unit(0.05, "null"), position = "bottom")
            cowplot::ggdraw(p)
        },
        res = 92
    ) %>% bindCache(req_plot_size(), dataset(), metacell_types(), cell_type_colors(), sizePolicy = plot_size_policy)
}

# Which atlas cell types the metacells of each query cell type were projected on, by name: the fractions of
# plot_type_predictions_bar(), averaged over the metacells of the query cell type. The atlas types with a mean fraction of at
# least min_fraction, from the largest.
type_projections_summary <- function(fracs, metacell_types, min_fraction = 0.05) {
    fracs %>%
        inner_join(metacell_types %>% select(metacell, query_type = cell_type), by = "metacell") %>%
        mutate(query_type = cell_type_or_missing(query_type)) %>%
        group_by(query_type) %>%
        mutate(n = n_distinct(metacell)) %>%
        group_by(query_type, n, type) %>%
        summarise(fraction = sum(fraction) / n[1], .groups = "drop") %>%
        group_by(query_type) %>%
        filter(fraction >= min(min_fraction, max(fraction))) %>%
        arrange(query_type, desc(fraction)) %>%
        group_by(query_type, n) %>%
        summarise(atlas_types = paste0(type, " (", round(100 * fraction), "%)", collapse = ", "), .groups = "drop")
}

type_projections_table_ui <- function(ns) {
    if (is_new_look()) tagList(show_table_input(ns("show_type_projections_table")), DT::DTOutput(ns("type_projections_table")))
}

type_projections_table <- function(input, dataset, metacell_types) {
    DT::renderDT(
        {
            req(input$show_type_projections_table)
            fracs <- req(get_mc_data(dataset(), "query_atlas_cell_type_fracs"))
            type_projections_summary(fracs, metacell_types())
        },
        rownames = FALSE,
        colnames = c("Query cell type", "Metacells", "Atlas cell types (mean fraction, 5% or more)"),
        selection = "none",
        options = list(dom = "ft", paging = FALSE, scrollY = "300px", scrollCollapse = TRUE)
    )
}
