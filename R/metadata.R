#' Update metadata for a dataset
#'
#'
#' @param overwrite overwrite all existing metadata. If \code{FALSE} - would override only existing metadata fields.
#'
#'
#' @inheritParams import_dataset
#'
#' @export
update_metadata <- function(project,
                            dataset,
                            metadata = NULL,
                            metadata_fields = NULL,
                            anndata_file = NULL,
                            overwrite = FALSE) {
    cache_dir <- project_cache_dir(project)

    if (!is.null(metadata_fields)) {
        if (is.null(anndata_file)) {
            cli_abort("You have to provide the {.code anndata_file} parameter with {.code metadata_fields}")
        } else {
            if (!fs::file_exists(anndata_file)) {
                cli_abort("{anndata_file} doesn't exist. Maybe there is a typo?")
            }

            cli_alert_info("Reading {.file {anndata_file}}")
            adata <- read_h5ad(anndata_file)
        }
    } else {
        adata <- NULL
    }

    cli_alert_info("Processing metadata")

    init_config(project = project)
    load_all_data(cache_dir = cache_dir, datasets = dataset)

    metacells <- get_metacell_ids(project, dataset)
    metadata <- load_metadata(metadata, metadata_fields, metacells, adata)

    prev_metadata_file <- fs::path(cache_dir, dataset, "metadata.tsv")
    if (fs::file_exists(prev_metadata_file) && !overwrite) {
        cli_alert_info("Merging with previous metadata")
        prev_metadata <- fread_ids(prev_metadata_file)
        metadata <- prev_metadata %>%
            select(-any_of(setdiff(colnames(metadata), "metacell"))) %>%
            full_join(metadata, by = "metacell")
    }

    serialize_shiny_data(
        metadata %>% select(metacell, everything()),
        "metadata",
        dataset = dataset,
        cache_dir = cache_dir,
        flat = TRUE
    )

    cli_alert_success("Successfully updated metadata of dataset {.field {dataset}} at {.path {project}} project")
}

#' Update metadata colors for a dataset
#'
#'
#' @param overwrite overwrite all existing colors. If \code{FALSE} - would override only
#' the colors of existing metadata fields.
#'
#'
#' @inheritParams import_dataset
#'
#' @export
update_metadata_colors <- function(project,
                                   dataset,
                                   metadata_colors,
                                   overwrite = FALSE) {
    cache_dir <- project_cache_dir(project)
    prev_metadata_file <- fs::path(cache_dir, dataset, "metadata.tsv")
    if (!fs::file_exists(prev_metadata_file)) {
        cli_abort("No metadata found for project {.field {project}}. Please call {.code update_metadata} to add it and then run {.code update_metadata_colors} again.")
    }
    metadata <- fread_ids(prev_metadata_file)

    cli_alert_info("Processing metadata colors")
    if (is.character(metadata_colors)) {
        metadata_colors <- yaml::read_yaml(metadata_colors)
    }

    new_metadata_colors <- parse_metadata_colors(metadata_colors, metadata)

    prev_colors_file_qs2 <- fs::path(cache_dir, dataset, "metadata_colors.qs2")
    prev_colors_file_qs <- fs::path(cache_dir, dataset, "metadata_colors.qs")
    if (!overwrite && fs::file_exists(prev_colors_file_qs2)) {
        metadata_colors <- qs2::qs_read(prev_colors_file_qs2)
        for (f in names(new_metadata_colors)) {
            metadata_colors[[f]] <- NULL
        }
        metadata_colors <- c(metadata_colors, new_metadata_colors)
    } else if (!overwrite && fs::file_exists(prev_colors_file_qs)) {
        metadata_colors <- read_legacy_qs(prev_colors_file_qs, "metadata_colors")
        for (f in names(new_metadata_colors)) {
            metadata_colors[[f]] <- NULL
        }
        metadata_colors <- c(metadata_colors, new_metadata_colors)
    } else {
        metadata_colors <- new_metadata_colors
    }

    serialize_shiny_data(metadata_colors, "metadata_colors", dataset = dataset, cache_dir = cache_dir)
}

#' Import cell metadata to an MCView dataset
#'
#'
#' @param project path to the project
#' @param dataset name for the dataset, e.g. "PBMC". The name of the dataset can only contain alphanumeric characters, dots, dashes and underscores.
#' @param cell_metadata data frame with a column named "cell_id" with
#' the cell id and other metadata columns, or a name of a delimited file which
#' contains such data frame. For activating the "Samples" tab, the data frame should have an additional
#' column named "samp_id" with a sample identifier per cell (e.g., batch id, patient etc.).
#' Optionally, a column named "metacell" can be added to the data frame, which will be used instead
#' of the \code{cell_to_metacell} parameter.
#' @param cell_to_metacell data frame with a column named "cell_id" with cell id and
#' another column named "metacell" with the metacell the cell is part of, or a
#' name of a delimited file which contains such data frame. If NULL, the metacell
#' will be inferred from the 'metacell' column in \code{cell_metadata}.
#' @param summarise_md summarise cell metadata to the metacell level.
#' @param add_samples_tab add the 'Samples' tab to the config file if it doesn't exist
#'
#' @description
#' Import metadata which is at the cell level to MCView. The metadata can be summarised to the metacell level
#' by setting \code{summarise_md} to TRUE, in which case it could be shown at the "Genes" and "Markers" tabs.
#' In order to view data at the samples level, an additional sample identifier should be given as a column named
#' "samp_id" in the \code{cell_metadata} data frame.
#'
#' @inheritDotParams cell_metadata_to_metacell
#'
#' @export
import_cell_metadata <- function(project, dataset, cell_metadata, cell_to_metacell = NULL, summarise_md = FALSE, add_samples_tab = TRUE, ...) {
    if (is.character(cell_metadata)) {
        cell_metadata <- fread_ids(cell_metadata)
    }

    if (colnames(cell_metadata)[1] != "cell_id") {
        cli_abort("First column of {.code cell_metadata} is not named {.field cell_id} (it is named {.field {colnames(cell_metadata)[1]}})")
    }

    if (is.character(cell_to_metacell)) {
        cell_to_metacell <- fread_ids(cell_to_metacell)
    }

    if (is.null(cell_to_metacell)) {
        if (has_name(cell_metadata, "metacell")) {
            cell_to_metacell <- cell_metadata %>% select(cell_id, metacell)
        } else {
            cli_abort("No {.code cell_to_metacell} was given and no {.field metacell} column was found in {.code cell_metadata}")
        }
    }

    if (colnames(cell_to_metacell)[2] != "metacell") {
        cli_abort("Second column of {.code cell_to_metacell} is not named {.field metacell} (it is named {.field {colnames(cell_to_metacell)[2]}})")
    }

    cache_dir <- project_cache_dir(project)
    metacells <- get_metacell_ids(project, dataset)
    non_existing_metacells <- unique(cell_to_metacell$metacell[!(cell_to_metacell$metacell %in% metacells)])
    if (length(non_existing_metacells) > 0) {
        mcs <- paste(non_existing_metacells, collapse = ",")
        cli_alert_warning("The following metacells from {.field cell_to_metacell} do not exist in the dataset: {.file {mcs}}")
    }

    cell_to_metacell <- cell_to_metacell %>%
        filter(metacell %in% metacells)

    # make sure there are no duplicated cell ids
    if (anyDuplicated(cell_to_metacell$cell_id) > 0) {
        cli_abort("There are duplicated cell ids in {.field cell_to_metacell}. Please make sure each cell belongs to a single metacell.")
    }
    if (anyDuplicated(cell_metadata$cell_id) > 0) {
        cli_abort("There are duplicated cell ids in {.field cell_metadata}. Please make sure each cell has a unique id.")
    }

    cell_metadata <- cell_metadata %>%
        select(-any_of("metacell")) %>%
        left_join(cell_to_metacell, by = "cell_id")

    cell_metadata <- cell_metadata %>%
        filter(metacell %in% metacells)
    if (has_name(cell_metadata, "samp_id") && !is.factor(cell_metadata$samp_id)) {
        cell_metadata <- cell_metadata %>% mutate(samp_id = as.character(samp_id))
    }

    if (nrow(cell_metadata) == 0) {
        cli_abort("No cells left after filtering non-existing metacells. Please check your {.field cell_to_metacell} data frame.")
    }

    if (has_name(cell_metadata, "samp_id")) {
        if (has_name(cell_metadata, "cell_num")) {
            cli_alert_warning("{.field cell_metadata} already contains a column named {.field cell_num}. It will be overwritten by number of cells per sample.}")
        }
        cell_metadata <- cell_metadata %>%
            group_by(samp_id) %>%
            mutate(cell_num = n()) %>%
            ungroup()
    }

    serialize_shiny_data(cell_metadata, "cell_metadata", dataset = dataset, cache_dir = cache_dir, flat = TRUE)

    if (summarise_md) {
        md <- cell_metadata %>%
            select(-any_of(colnames(cell_to_metacell)[-1])) %>%
            select(cell_id, everything())

        md <- cell_metadata_to_metacell(md, cell_to_metacell, ...)
        update_metadata(project, dataset, md, overwrite = FALSE)
    } else {
        if (has_name(cell_metadata, "samp_id")) {
            md <- cell_metadata_to_metacell(cell_metadata %>% select(cell_id, samp_id) %>% mutate(samp_id = forcats::fct_na_value_to_level(samp_id, "(Missing)")), cell_to_metacell, ...)
            update_metadata(project, dataset, md, overwrite = FALSE)
        }
    }

    if (add_samples_tab && has_name(cell_metadata, "samp_id")) {
        add_tab("Samples", project)
    }

    cli_alert_success("Imported cell metadata")
}

add_tab <- function(tab, project) {
    config_file <- project_config_file(project)
    config <- yaml::read_yaml(config_file)
    tabs <- config$tabs
    if (!(tab %in% tabs)) {
        config$tabs <- c(tabs, tab)
    }
    yaml::write_yaml(config, config_file)
    cli_alert("Added the {.field {tab}} tab to the config file. To change the tab order or remove it - edit the {.field tabs} section at: {.file {config_file}}")
}

#' Convert cell metadata to metacell metadata
#'
#' @param cell_metadata data frame with a column named "cell_id" with
#' the cell id and other metadata columns, or a name of a delimited file which
#' contains such data frame.
#' @param cell_to_metacell data frame with a column named "cell_id" with cell id and
#' another column named "metacell" with the metacell the cell is part of, or a
#' name of a delimited file which contains such data frame.
#' @param func summary function for the cell metadata for non categorical metadata columns
#' (e.g. mean, median, sum)
#' @param categorical a vector with names of categorical variables. The returned data frame would have
#' a column for each category where the values are the fraction of cells with the
#' category in each metacell.
#' @param anndata_file path to \code{h5ad} file which contains the output of metacell2 pipeline (metacells python package).
#' @param metadata_fields names of fields in the anndata \code{object$obs} which contains metadata for each cell.
#' @param rm_outliers do not calculate statistics for cells that are marked as outliers (\code{outiler=TRUE} in \code{object$obs}) (only relevant when running \code{cell_metadata_to_metacell_from_h5ad})
#' @param scdb,matrix,mc scdb, matrix and mc objects from metacell1. See \code{import_dataset_metacell1} for more information.
#'
#'
#' @return A data frame with a column named "metacell" and
#' the metadata columns from \code{cell_metadata} summarized for each metacell using
#' \code{func} for non-categorical variables, and a column for each category of the categorical metadata variables
#' in\code{cell_metadata}, where the values are the fraction of cells with the category in each metacell.
#'
#' @description
#' Summarise cell metadata for each metacell. Metadata fields can be either numeric and then the summary function \code{func} is applied for the values of each field, or categorical metadata fields which are expanded to multiple
#' metadata columns with the fraction of cells (in each metacell) for every category. Variables that are either character,
#' factor or are explicitly set at \code{categorical} are treated as categorical.
#'
#'
#' \code{cell_metadata_to_metacell} converts cell metadata to metacell metadata from data frames. \cr
#' \code{cell_metadata_to_metacell_from_h5ad} extracts metadata fields and cell_to_metacell from cells h5ad file and
#' then runs \code{cell_metadata_to_metacell}. \cr
#' \code{cell_metadata_to_metacell_from_metacell1} extracts metadata fields and cell_to_metacell from metacell1 scdb and
#' then runs \code{cell_metadata_to_metacell}.
#'
#' @examples
#' set.seed(60427)
#' n_cells <- 5e6
#' cell_metadata <- tibble::tibble(
#'     cell_id = 1:n_cells,
#'     md1 = sample(1:5, size = n_cells, replace = TRUE),
#'     md2 = rnorm(n = n_cells),
#'     md_categorical1 = sample(paste0("batch", 1:5), size = n_cells, replace = TRUE),
#'     md_categorical2 = sample(1:5, size = n_cells, replace = TRUE)
#' )
#'
#' cell_to_metacell <- tibble::tibble(
#'     cell_id = 1:n_cells,
#'     metacell = sample(0:1535, size = n_cells, replace = TRUE)
#' )
#' metadata <- cell_metadata_to_metacell(
#'     cell_metadata[, 1:3],
#'     cell_to_metacell
#' )
#' head(metadata)
#'
#' metadata1 <- cell_metadata_to_metacell(
#'     cell_metadata[, 1:3], cell_to_metacell,
#'     func = function(x) median(x) * 2
#' )
#' head(metadata1)
#'
#'
#' metadata3 <- cell_metadata_to_metacell(
#'     cell_metadata,
#'     cell_to_metacell,
#'     categorical = c("md_categorical1", "md_categorical2")
#' )
#'
#' head(metadata3)
#' \dontrun{
#' cell_metadata_to_metacell_from_h5ad("cells.h5ad", c("pile", "age", "batch"), categorical = "batch")
#' }
#'
#' @export
cell_metadata_to_metacell <- function(cell_metadata, cell_to_metacell, func = mean, categorical = c()) {
    if (is.character(cell_metadata)) {
        cell_metadata <- fread_ids(cell_metadata)
    }

    if (is.character(cell_to_metacell)) {
        cell_to_metacell <- fread_ids(cell_to_metacell)
    }

    if (colnames(cell_metadata)[1] != "cell_id") {
        cli_abort("First column of {.code cell_metadata} is not named {.field cell_id} (it is named {.field {colnames(cell_metadata)[1]}})")
    }

    if (colnames(cell_to_metacell)[2] != "metacell") {
        cli_abort("Second column of {.code cell_to_metacell} is not named {.field metacell} (it is named {.field {colnames(cell_to_metacell)[2]}})")
    }

    if (length(categorical) > 0) {
        purrr::walk(categorical, ~ {
            if (!rlang::has_name(cell_metadata, .x)) {
                cli_abort("The field {.field {.x}} doesn't exist in {.field cell_metadata}")
            }
        })
    }

    md_vars <- colnames(cell_metadata)[-1]

    categorical_f <- purrr::map_lgl(cell_metadata[, -1], ~ is.factor(.x) || is.character(.x))
    categorical_vars <- sort(unique(c(categorical, md_vars[categorical_f])))
    numerical_vars <- sort(setdiff(md_vars, categorical_vars))

    cell_metadata <- cell_metadata %>%
        left_join(cell_to_metacell, by = "cell_id")

    metadata <- cell_to_metacell %>%
        distinct(metacell) %>%
        arrange(metacell)

    if (length(categorical_vars) > 0) {
        cli_alert_info(glue("Categorical variables: {vars}", vars = paste(categorical_vars, collapse = ", ")))
        for (v in categorical_vars) {
            metadata_var <- cell_metadata %>%
                select(metacell, !!sym(v)) %>%
                group_by(metacell, !!sym(v)) %>%
                summarise(cat_var_n = n(), .groups = "drop") %>%
                group_by(metacell) %>%
                mutate(cat_varp = cat_var_n / sum(cat_var_n)) %>%
                select(-cat_var_n) %>%
                spread(!!sym(v), cat_varp, fill = 0) %>%
                ungroup()
            colnames(metadata_var) <- c("metacell", paste0(v, ": ", colnames(metadata_var)[-1]))
            metadata <- metadata %>% left_join(metadata_var, by = "metacell")
        }
    }

    if (length(numerical_vars) > 0) {
        cli_alert_info(glue("Numerical variables: {vars}", vars = paste(numerical_vars, collapse = ", ")))

        cell_metadata <- cell_metadata %>%
            mutate_at(numerical_vars, as.numeric)
        purrr::walk(numerical_vars, ~ {
            if (all(is.na(cell_metadata[[.x]]))) {
                cli_abort("The cell_metadata variable {.field {.x}} is all NA. Is it numeric? Convert categorical variables to numeric by adding it to the {.code categorical} parameter")
            }
        })

        metadata_numeric <- cell_metadata %>%
            select(-cell_id) %>%
            group_by(metacell) %>%
            summarise_at(vars(numerical_vars), ~ if (all(is.na(.x))) NA_real_ else func(.x[!is.na(.x)])) %>%
            ungroup()

        metadata <- metadata %>%
            left_join(metadata_numeric, by = "metacell")
    }

    metadata <- metadata %>%
        filter(metacell != "Outliers")

    return(metadata)
}

#'
#' @describeIn cell_metadata_to_metacell
#'
#' @export
cell_metadata_to_metacell_from_metacell1 <- function(scdb, matrix, mc, metadata_fields, func = mean, categorical = c()) {
    library(metacell)
    init_temp_scdb(scdb, matrix, mc, mc2d = mc, dataset = "temp")
    mc <- scdb_mc(mc)
    mat <- scdb_mat(matrix)

    purrr::walk(metadata_fields, ~ {
        if (!has_name(mat@cell_metadata, .x)) {
            cli_abort("The field {.field {.x}} doesn't exist in {.field mat@cell_metadata}")
        }
    })

    cell_metadata <- mat@cell_metadata[, metadata_fields, drop = FALSE] %>%
        as.data.frame() %>%
        rownames_to_column("cell_id") %>%
        as_tibble()

    cell_to_metacell <- enframe(mc@mc, "cell_id", "metacell") %>% as_tibble()

    cell_metadata_to_metacell(cell_metadata = cell_metadata, cell_to_metacell = cell_to_metacell, func = func, categorical = categorical)
}

#'
#' @describeIn cell_metadata_to_metacell
#'
#' @export
cell_metadata_to_metacell_from_h5ad <- function(anndata_file, metadata_fields, func = mean, categorical = c(), rm_outliers = TRUE) {
    if (!fs::file_exists(anndata_file)) {
        cli_abort("{anndata_file} doesn't exist. Maybe there is a typo?")
    }

    cli_alert_info("Reading {.file {anndata_file}}")
    adata <- read_h5ad(anndata_file)

    if (!("metacell_name" %in% colnames(adata$obs))) {
        cli_abort("h5ad object doesn't have a 'metacell_name' field.")
    }

    if (length(metadata_fields) == 1 && metadata_fields == "all") {
        metadata_fields <- colnames(adata$obs)
        forbidden_fields <- c("metacell", "outlier", "metacell_name")
        metadata_fields <- metadata_fields[!(metadata_fields %in% forbidden_fields)]
    } else {
        purrr::walk(metadata_fields, ~ {
            if (!(.x %in% colnames(adata$obs))) {
                cli_abort("{.field {.x}} is not present in the h5ad object.")
            }
        })
    }



    df <- adata$obs %>%
        rownames_to_column("cell_id")

    if (rm_outliers && has_name(adata$obs, "outlier")) {
        df <- df %>% filter(!outlier)
    }

    cell_metadata <- df %>%
        select(cell_id, one_of(metadata_fields))

    cell_to_metacell <- df %>%
        select(cell_id, metacell = metacell_name)


    cell_metadata_to_metacell(cell_metadata = cell_metadata, cell_to_metacell = cell_to_metacell, func = func, categorical = categorical)
}


load_metadata <- function(metadata, metadata_fields, metacells, adata = NULL) {
    metadata_df <- NULL
    if (!is.null(metadata)) {
        if (is.character(metadata)) {
            metadata <- fread_ids(metadata)
        }
        metadata_df <- parse_metadata(metadata, metacells)
    }

    if (!is.null(metadata_fields)) {
        if (length(metadata_fields) == 1 && metadata_fields == "all") {
            metadata_fields <- colnames(adata$obs)
            forbidden_fields <- c("metacell")
            metadata_fields <- metadata_fields[!(metadata_fields %in% forbidden_fields)]
        } else {
            purrr::walk(metadata_fields, ~ {
                if (!(.x %in% colnames(adata$obs))) {
                    cli_abort("{.field {.x}} is not present in the h5ad object.")
                }
            })
        }

        metadata_df_obs <- adata$obs %>%
            select(one_of(metadata_fields)) %>%
            rownames_to_column("metacell")
        metadata_df_obs <- parse_metadata(metadata_df_obs, metacells)

        if (!is.null(metadata_df)) {
            duplicated_metadata <- intersect(colnames(metadata_df), colnames(metadata_df_obs))
            duplicated_metadata <- duplicated_metadata[duplicated_metadata != "metacell"]
            if (length(duplicated_metadata) > 0) {
                fields <- paste(duplicated_metadata, collapse = ", ")
                cli_abort("The metadata fields {.field {fields}} appear both in {.code metadata} (file or dataframe) and {.code metadata_fields} (h5ad file)")
            }

            metadata <- metadata_df_obs %>% full_join(metadata_df, by = "metacell")
        } else {
            metadata <- metadata_df_obs
        }
    } else {
        metadata <- metadata_df
    }

    return(metadata)
}

parse_metadata <- function(metadata, metacells) {
    metadata <- metadata %>% as_tibble()

    if (!has_name(metadata, "metacell")) {
        cli_abort("metadata doesn't have a field named {.field metacell}")
    }

    metadata <- metadata %>% filter(!is.na(metacell))

    metadata$metacell <- as.character(metadata$metacell)
    metacells <- as.character(metacells)

    unknown_metacells <- metadata$metacell[!(metadata$metacell %in% metacells)]
    unknown_metacells <- unknown_metacells[unknown_metacells != -1]
    if (length(unknown_metacells) > 0) {
        mcs <- paste(unknown_metacells, collapse = ", ")
        cli_abort("Metadata contains metacells that are missing from the data: {.field {mcs}}")
    }

    missing_metacells <- metacells[!(metacells %in% metadata$metacell)]
    if (length(missing_metacells) > 0) {
        mcs <- paste(missing_metacells, collapse = ", ")
        cli_warn("Some metacells are missing from metadata: {.field {mcs}}")
    }

    repeated <- unique(metadata$metacell[duplicated(metadata$metacell) & metadata$metacell %in% metacells])
    if (length(repeated) > 0) {
        cli_abort("Some metacells appear more than once in the metadata: {.val {repeated}}. Please keep one row for each metacell.")
    }

    # cells without a metacell are sometimes summarised as metacell -1
    metadata <- metadata %>% filter(metacell %in% metacells)

    fields <- metadata %>%
        select(-metacell) %>%
        colnames()

    return(metadata)
}

# Whether the colors of a metadata field are a color for each category, and not a list of colors and breaks
is_category_colors <- function(colors) {
    !is.null(names(colors)) && (all(lengths(colors) == 1) || identical(names(colors), c("colors", "categories")))
}

parse_metadata_colors <- function(metadata_colors, metadata) {
    if (is.null(metadata)) {
        cli_abort("{.code metadata_colors} is set but {.code metadata} is {.code NULL}. Did you forget to set the {.code metadata} parameter?")
    }

    metadata_colors <- purrr::imap(metadata_colors, ~ {
        if (!has_name(metadata, .y)) {
            cli_abort("{.code metadata} doesen't have a field named {.field {.y}} but it exists in {.code metadata_colors}")
        }

        if (length(.x) == 0) {
            cli_abort("{.field {.y}} in {.code metadata_colors} does not contain any colors.")
        }

        if (is_numeric_field(metadata, .y) && !is_category_colors(.x)) {
            if (!is.list(.x)) { # only the colors, e.g. [blue, white, red] in a yaml file
                .x <- list(.x)
            }
            if (length(.x[[1]]) == 0) {
                cli_abort("{.field {.y}} in {.code metadata_colors} does not contain any colors.")
            }

            colors <- .x[[1]]

            if (length(.x) > 1) {
                breaks <- .x[[2]]
                if (length(breaks) != length(colors)) {
                    cli_abort("In metadata colors field {.field {.y}}: length of {.code breaks} should be equal to {.code colors}")
                }
                return(list(
                    colors = colors,
                    breaks = breaks
                ))
            } else {
                return(list(
                    colors = colors
                ))
            }
        } else {
            if (is.list(.x) && length(names(.x)) == 2 && all(names(.x) == c("colors", "categories"))) {
                res <- .x$colors
                names(res) <- .x$categories
            } else {
                if (is.null(names(.x))) {
                    cli_abort("In metadata colors field {.field {.y}}, color vector doesn't have any names.")
                }

                res <- unlist(.x)
            }
            return(res)
        }
    })

    return(metadata_colors)
}
