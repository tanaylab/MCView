metacell_names_reactive <- function(dataset) {
    reactive({
        req(dataset())
        dataset_metacell_names(dataset())
    })
}

# The color of the cell type of each metacell: by the current annotation with cell_type_colors, otherwise by the
# one the app started with (mc_col). Metacells without a cell type are gray.
metacell_colors_reactive <- function(dataset, metacell_names, metacell_types, cell_type_colors = NULL) {
    reactive({
        req(metacell_names())
        req(metacell_types())
        if (!is.null(cell_type_colors)) {
            cell_types <- metacell_types()$cell_type[match(metacell_names(), metacell_types()$metacell)]
            colors <- cell_type_colors()$color[match(cell_types, cell_type_colors()$cell_type)]
            return(ifelse(is.na(colors), "gray", colors))
        }
        tibble(metacell = metacell_names()) %>%
            left_join(metacell_types() %>% select(metacell, mc_col), by = "metacell") %>%
            pull(mc_col)
    })
}

metacells_to_types <- function(mcs, metacell_types) {
    metacell_types %>%
        filter(metacell %in% mcs) %>%
        pull(cell_type) %>%
        unique()
}
