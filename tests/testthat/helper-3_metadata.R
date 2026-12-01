get_test_metadata <- function(raw_dir) {
    metacell_types <- tgutil::fread(fs::path(raw_dir, "metacell-types.csv")) %>% tibble::as_tibble()

    metadata <- metacell_types %>%
        dplyr::select(-cell_type) %>%
        dplyr::mutate(
            md1 = rnorm(1:n()),
            md2 = sample(1:n(), n()),
            md3 = md2 / sum(md2),
            md4 = rep(1, n()),
            md5 = sample(c("type1", "type2", "type3"), n(), replace = TRUE)
        )

    return(metadata)
}

# A cells h5ad as the metacells python package writes it: 5 cells in metacells M1 and M2, and an outlier
write_test_cells_h5ad <- function(file) {
    obs <- data.frame(
        metacell_name = c("M1", "M1", "M2", "M2", "M2", "M1"),
        pile = c(0, 0, 1, 1, 3, 9),
        properly_sampled_cell = c(1, 1, 1, 1, 1, 0),
        batch = c("a", "b", "a", "a", "b", "b"),
        outlier = c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
        row.names = paste0("c", 1:6)
    )
    adata <- anndata::AnnData(X = matrix(0, 6, 1, dimnames = list(rownames(obs), "g1")), obs = obs)
    adata$write_h5ad(file)
    file
}
