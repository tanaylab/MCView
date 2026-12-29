#' Import a dataset to an MCView project
#'
#' Read an \code{anndata} file which is the output of python \code{metacells} package,
#' and import the metacell dataset to MCView. Each project can have multiple datasets
#' which can be in the app using the right sidebar.
#'
#' The function would create a directory under \code{project/cache/dataset} which
#' would contain objects used by MCView shiny app (such as the metacell matrix).
#'
#' In addition, you can supply file with type assignment for each metacell
#' (\code{metacell_types_file}) and a file with color assignment for each metacell type
#' (\code{cell_type_colors_file}).
#'
#'
#'
#' @param project path to the project
#' @param dataset name for the dataset, e.g. "PBMC". The name of the dataset can only contain alphanumeric characters, dots, dashes and underscores.
#' @param anndata_file path to \code{h5ad} file which contains the output of metacell2 pipeline (metacells python package) or a loaded anndata object of the same format.
#' @param cell_type_field name of a field in the anndata \code{object$obs} which contains a cell type (optional).
#' If the field doesn't exist and \code{metacell_types_file} is missing, MCView would first look
#' for a field named 'projected_type', 'type', 'cell_type' or 'cluster' at \code{object$obs} (in this order), and if it doesn't exists MCView would cluster the metacell matrix using kmeans++ algorithm (from the \code{tglkmeans} package).
#' @param metacell_types_file path to a tabular file (csv,tsv) with cell type assignement for
#' each metacell. The file should have a column named "metacell" with the metacell ids and another
#' column named "cell_type", or "cluster" with the cell type assignment. Metacell ids that do
#' not exists in the data would be ignored. \cr
#' If this parameter and \code{cell_type_field} are missing and \code{cluster_metacells=TRUE}, MCView would cluster the
#' metacell matrix using kmeans++ algorithm (from the \code{tglkmeans} package). \cr
#' If the file has a field named 'color' and \code{cell_type_colors_file=NULL}, the cell types colors would
#' be used.
#' @param cell_type_colors_file path to a tabular file (csv,tsv) with color assignement for
#' each cell type. The file should have a column named "cell_type" or "cluster" with the
#' cell types and another column named "color" with the color assignment. \cr
#' In case the metacell types (given by a file or from the \code{anndata_file}) contain types which are not present in the cell type colors file, MCView would use the \code{chameleon} package to assign a color for them in addition to the cell type colors. \cr
#' If this is missing, and \code{metacell_types_file} did not have a 'color' field, MCView would use the \code{chameleon} package to assign a color for each cell type. \cr
#' When an atlas is given (using \code{atlas_project} and \code{atlas_dataset}), if the cell types
#' are the same as the atlas, the atlas colors would be used.
#' @param outliers_anndata_file path to anndata file with outliers (optional). This would enable, by default,
#' the following tabs: ["Outliers", "Similar-fold", "Deviant-fold"]. See the metacells python package for more details.
#' @param cluster_metacells When TRUE and no metacell type is given (via \code{metacell_types_file} or \code{cell_type_field} - implicit and explicit), MCView would cluster the metacell matrix using kmeans++ algorithm (from the \code{tglkmeans} package).
#' @param cluster_k number of clusters for initial metacell clustering. If NULL - one cluster for every 30 metacells, but at least 5 and at most 64 clusters.
#' @param metadata_fields names of fields in the anndata \code{object$obs} which contains metadata for each metacell. \cr
#' The fields should can be either numeric or categorical. \cr
#'  You can use \code{cell_metadata_to_metacell} to convert from categorical to a numeric score (e.g. by using fraction of the category). You can use 'all' in order to import all the fields
#'  of the anndata object.
#' @param metadata can be either a data frame with a column named "metacell" with the metacell id and other metadata columns
#' or a name of a delimited file which contains such data frame. See \code{metadata_fields} for other details.
#' @param metadata_colors a named list with colors for each metadata column, or a name of a yaml file with such list.
#' For numerical metadata columns, colors should be given as a list where the first element is a vector of colors and the second element is a vector of breaks. \cr
#' Note that in case the breaks are out of the range of the metadata values, the colors would be used for the minimum and maximum values. \cr
#' If only colors are given breaks would be implicitly determined from the minimum and maximum of the metadata field. \cr
#' For categorical metadata columns, color can be given either as a named vector where names are the categories and the values are the colors, or as a named list where the first element named 'colors' holds the colors, and the second element
#' called 'categories' holds the categories.
#' @param gene_modules_file path to a tabular file (csv,tsv) with assignment of genes to gene modules. Should have a field named "gene" with the gene name and a field named "module" with the name of the gene module.
#' @param gene_modules_k number of clusters for initial gene module calculation. If NULL - the number of clusters would be determined such that a gene module would contain 32 genes on average.
#' @param calc_gg_cor Calculate top 30 correlated and anti-correlated genes for each gene. This computation can be heavy for large datasets or weaker machines, so you can set \code{calc_gg_cor=FALSE} to skip it. Note that then this feature would be missing from the app.
#' @param gene_names use alternative gene names (optional). A data frame with a column called 'gene_name' with the original gene name (as it appears at the 'h5ad' file) and another column called 'alt_name' with the gene name to use in MCView. Genes that do not appear at the table would not be changed.
#' @param metacell_graphs a named list of metacell graphs or files containing metacell graphs. Each graph should be a data frame columns named "from", "to" and "weight" with the ids of the metacells and the weight of the edge. If the list is not named, the names would be 'graph1', 'graph2' and so on. Note that the graph cannot be named "metacell" as this is reserved for the metacell graph.
#' @param atlas_project path to and \code{MCView} project which contains the atlas.
#' @param atlas_dataset name of the atlas dataset
#' @param projection_weights_file Path to a tabular file (csv,tsv) with the following fields "query", "atlas" and "weight". The file is an output of \code{metacells} projection algorithm.
#' @param copy_atlas copy atlas MCView to the current project. If FALSE - a symbolic link would be created instead.
#' @param minimal_max_log_fraction When choosing marker genes: take only genes with at least one value
#' (in log fraction units - normalized egc) above this threshold
#' @param minimal_relative_log_fraction When choosing marker genes: take only genes with relative
#' log fraction (mc_fp) above this this value
#' @param umap_anchors a vector of gene names to use for UMAP calculation. If NULL, the umap from the anndata object would be used.
#' @param umap_config a named list with UMAP configuration. See \code{umap::umap} for more details. When NULL, the default configuration would be used, except for: min_dist=0.96, n_neighbors=10, n_epoch=500.
#' @param min_umap_log_expr minimal log2 expression for genes to use for UMAP calculation.
#' @param genes_per_anchor number of genes to use for each umap anchor.
#' @param layout a data frame with a column named "metacell" with the metacell id and other columns with the x and y coordinates of the metacell. If NULL, the layout would be taken from the anndata object.
#' @param default_graph a data frame with a column named "from", "to" and "weight" with the ids of the metacells and the weight of the edge. If NULL, the graph would be taken from the anndata object.
#' @param overwrite if a dataset with the same name already exists, overwrite it. Otherwise, an error would be thrown.
#' @param copy_source_file if TRUE, copy the source file to the project cache directory. If FALSE, create a symbolic link to the source file.
#' @param spatial path to an Rds file with the output of a spatio-temporal flow model of the metacells, for the tabs "Spatial",
#' "ST flow", "Beatle flow" and "Stf view". A list with:
#' \itemize{
#' \item{f_sm_sb_tb: }{data frame with the fraction (\code{f}) of each metacell (\code{smc}) in each spatial bin (\code{sbin}) and time bin (\code{time_bin}), and the fields \code{cell_type}, \code{layer}, \code{age}, \code{n_th}, \code{n_col} and \code{p_s_t_tbin_model_input}}
#' \item{ed: }{data frame with the \code{flow} from \code{smc1} in \code{sbin1} to \code{smc2} in \code{sbin2} at each \code{time_bin}}
#' \item{tbin_time: }{the age (embryonic day) of each time bin}
#' \item{th_n, th_col: }{the minimal number of cells, and of cells with a measured position, for coloring a plot}
#' }
#'
#' @return invisibly returns an \code{AnnDataR6} object of the read \code{anndata_file}, without the matrices that MCView
#' doesn't use (e.g. the \code{total_umis} layer and \code{obsp$umap_distances}).
#'
#'
#' @examples
#' \dontrun{
#' dir.create("raw")
#' download.file(
#'     "http://www.wisdom.weizmann.ac.il/~atanay/metac_data/PBMC_processed.tar.gz",
#'     "raw/PBMC_processed.tar.gz"
#' )
#' untar("raw/PBMC_processed.tar.gz", exdir = "raw")
#' import_dataset("PBMC", "PBMC163k", "raw/metacells.h5ad")
#' }
#'
#' @inheritDotParams create_project
#' @inheritParams import_cell_metadata
#' @export
import_dataset <- function(project,
                           dataset,
                           anndata_file,
                           cell_type_field = NULL,
                           metacell_types_file = NULL,
                           cell_type_colors_file = NULL,
                           outliers_anndata_file = NULL,
                           cluster_metacells = TRUE,
                           cluster_k = NULL,
                           metadata_fields = NULL,
                           metadata = NULL,
                           metadata_colors = NULL,
                           cell_metadata = NULL,
                           cell_to_metacell = NULL,
                           gene_modules_file = NULL,
                           gene_modules_k = NULL,
                           calc_gg_cor = TRUE,
                           gene_names = NULL,
                           metacell_graphs = NULL,
                           atlas_project = NULL,
                           atlas_dataset = NULL,
                           projection_weights_file = NULL,
                           copy_atlas = TRUE,
                           minimal_max_log_fraction = -13,
                           minimal_relative_log_fraction = 2,
                           umap_anchors = NULL,
                           umap_config = NULL,
                           min_umap_log_expr = -14,
                           genes_per_anchor = 30,
                           layout = NULL,
                           default_graph = NULL,
                           overwrite = TRUE,
                           copy_source_file = FALSE,
                           spatial = NULL,
                           ...) {
    if (missing(project)) {
        cli::cli_abort("Please provide a {.field project} path")
    }

    if (missing(anndata_file)) {
        cli::cli_abort("Please provide a path to an {.field anndata_file} (output of the metacells python package)")
    }

    verbose <- !is.null(getOption("MCView.verbose")) && getOption("MCView.verbose")
    # overwrite is about the dataset: an existing project is not recreated, which would delete its other datasets
    if (...length() > 0 && fs::file_exists(project_config_file(project))) {
        unknown <- setdiff(...names(), names(formals(create_project)))
        if (length(unknown) > 0) {
            cli_abort("Unknown {cli::qty(unknown)}argument{?s}: {.field {unknown}}. Maybe there is a typo?")
        }
        ignored <- ...names()
        cli_warn("{.field {ignored}} {?is/are} ignored, since the project already exists. To change it, edit {.file {project_config_file(project)}}.")
    }
    project <- init_project_dir(project, create = TRUE, overwrite = overwrite && !fs::file_exists(project_config_file(project)), atlas = !is.null(atlas_project), spatial = !is.null(spatial), ...)

    if (missing(dataset)) {
        dataset <- basename(fs::path_abs(project))
        cli::cli_alert_info("Setting dataset name to {.field {dataset}}. Set {.field dataset} to a different name if you want to change it.")
    }

    # a name that starts with a dot is a hidden directory (which dataset_ls() doesn't list), or the cache directory
    # itself ('.') or the project ('..')
    if (!grepl("^[A-Za-z0-9_-][A-Za-z0-9_.-]*$", dataset)) {
        cli_abort("Dataset name can only contain letters, numbers, '.', '-' and '_', and cannot start with '.'")
    }

    cli_alert_info("Importing {.field {dataset}}")

    cache_dir <- project_cache_dir(project)
    dataset_dir <- fs::path(cache_dir, dataset)

    # if dataset directory already exists and overwrite is FALSE - throw an error
    if (is_dataset_dir(dataset_dir)) {
        if (!overwrite) {
            cli_abort("Dataset {.field {dataset}} already exists in project {.field {project}}. If you want to overwrite it, set {.field overwrite=TRUE}.")
        } else {
            cli_alert_warning("Dataset {.field {dataset}} already exists in project {.field {project}}. Overwriting it.")
        }
    }

    # The import writes to a hidden directory (which dataset_ls() doesn't list), and replaces the existing dataset only
    # when it is complete. A failed import only deletes its own directory.
    dataset_name <- dataset
    dataset <- basename(tempfile(paste0(".", dataset_name, ".importing-"), tmpdir = cache_dir))
    import_dir <- fs::path(cache_dir, dataset)
    leftovers <- fs::dir_ls(cache_dir, all = TRUE, type = "directory", regexp = paste0("/\\.", gsub(".", "\\.", dataset_name, fixed = TRUE), "\\.(importing|old)-[^/]*$"))
    if (length(leftovers) > 0) {
        cli_alert_warning("Found directories of other imports of {.field {dataset_name}}: {.file {leftovers}}. If no other import is running, they were left by imports that were killed and can be deleted.")
    }
    on.exit(delete_dataset_dir(import_dir), add = TRUE)

    # if anndata is an anndata object - just use it
    if (inherits(anndata_file, "AnnDataR6")) {
        cli_alert_info("Using the provided anndata object")
        adata <- anndata_file
        anndata_name <- "anndata object"
    } else {
        if (!fs::file_exists(anndata_file)) {
            cli_abort("{.file {anndata_file}} doesn't exist. Maybe there is a typo?")
        }

        cli_alert_info("Reading {.file {anndata_file}}")
        adata <- read_h5ad(anndata_file)
        drop_unused_matrices(adata)
        anndata_name <- anndata_file
    }

    # read before adata is subsetted: missing fields of a view are an error rather than NULL
    uns <- adata$uns

    if (is.null(uns$mcview_format)) {
        cli_abort("The anndata file {.file {anndata_name}} is missing the {.field mcview_format} field. Did you run the {.code compute_for_mcview()} function in the {.pkg metacells} package?")
    }

    if (uns$mcview_format != "1.0") {
        cli_abort("The file {.file {anndata_name}} was created by an old version of {.pkg metacells}. Please convert it to the new format and try again. The conversion script can be found at: {.url https://github.com/tanaylab/metacells/blob/master/bin/convert_0.8_to_0.9.py}")
    }

    if (rlang::has_name(adata$obs, "hidden")) {
        adata <- adata[!adata$obs$hidden, ]
    }

    duplicated_genes <- unique(adata$var_names[duplicated(adata$var_names)])
    if (length(duplicated_genes) > 0) {
        cli_abort("Some gene names appear more than once in {.file {anndata_name}}: {.val {duplicated_genes}}. Please make them unique (e.g. using {.code adata.var_names_make_unique()} in python).")
    }

    # sort the gene names lexycographically
    adata <- adata[, sort(adata$var_names)]

    cli_alert_info("Processing metacell matrix")
    if (is.null(adata$obs$total_umis)) {
        cli_abort("The file {.file {anndata_name}} doesn't contain the metacell sum. Please convert it to the new format and try again.")
    }
    mc_sum <- adata$obs$total_umis
    names(mc_sum) <- rownames(adata$obs)
    serialize_shiny_data(mc_sum, "mc_sum", dataset = dataset, cache_dir = cache_dir)

    mc_mat <- t(adata$X * mc_sum)
    mc_mat <- as.matrix(mc_mat)
    rownames(mc_mat) <- modify_gene_names(rownames(mc_mat), gene_names)
    if (anyDuplicated(rownames(mc_mat)) > 0) {
        repeated <- unique(rownames(mc_mat)[duplicated(rownames(mc_mat))])
        cli_abort("Some names in {.field gene_names} are given to more than one gene: {.val {repeated}}. Please make them unique (e.g. using {.code make.unique()}).")
    }
    # Here and below: free the python arrays of the matrices that were read from adata. They are as large as the matrices,
    # but R doesn't count their size, so it can take long until it collects them.
    gc()

    # also writes its gene and metacell names (mc_dimnames), which the app reads instead of the matrix
    serialize_shiny_data(mc_mat, "mc_mat", dataset = dataset, cache_dir = cache_dir)

    metacells <- colnames(mc_mat)

    # mc_mat is the only copy of the expression matrix that the import keeps: the fractions (egc) are computed for the
    # genes that each step needs
    get_egc <- function(genes = TRUE) metacell_fractions(mc_mat, mc_sum, genes)

    metadata <- load_metadata(metadata, metadata_fields, metacells, adata)
    if (!is.null(metadata)) {
        serialize_shiny_data(
            metadata %>% select(metacell, everything()),
            "metadata",
            dataset = dataset,
            cache_dir = cache_dir,
            flat = TRUE
        )
    }

    if (!is.null(metadata_colors)) {
        cli_alert_info("Processing metadata colors")
        if (is.character(metadata_colors)) {
            metadata_colors <- yaml::read_yaml(metadata_colors)
        }
        metadata_colors <- parse_metadata_colors(metadata_colors, metadata)
        serialize_shiny_data(metadata_colors, "metadata_colors", dataset = dataset, cache_dir = cache_dir)
    }

    if (!is.null(spatial)) {
        cli_alert_info("Processing spatial data")
        spatial_data <- readRDS(spatial)
        spatial_data$flow_to <- summarise_flow_to(spatial_data$ed)
        spatial_data$flow_from <- summarise_flow_from(spatial_data$ed)
        spatial_data$flow_to_spat <- summarise_flow_to_spatial(spatial_data$ed)
        spatial_data$flow_from_spat <- summarise_flow_from_spatial(spatial_data$ed)
        # the tabs show only flows above it (see spatial_flows_reactive()): the others are most of the file
        spatial_data$ed <- spatial_data$ed[spatial_data$ed$flow > 1e-7, c("smc1", "smc2", "sbin1", "sbin2", "time_bin", "flow")]
        serialize_shiny_data(spatial_data, "spatial_flow_data", dataset = dataset, cache_dir = cache_dir)
    }

    cli_alert_info("Processing 2d projection")
    if (!is.null(layout) && !is.null(default_graph)) {
        update_2d_projection(project, dataset, layout, default_graph)
    } else {
        load_default_2d_projection(project, dataset, adata, get_egc(), umap_anchors, min_umap_log_expr, umap_config, genes_per_anchor)
        if (!is.null(layout) || !is.null(default_graph)) { # only one of them was given: take the other from the default
            mc2d <- load_shiny_data("mc2d", dataset, cache_dir)
            update_2d_projection(project, dataset, layout %||% mc2d_to_df(mc2d), default_graph %||% rename(mc2d$graph, from = mc1, to = mc2))
        }
    }

    if (!is.null(metacell_graphs)) {
        cli_alert_info("Processing metacell graphs")
        metacell_graphs <- read_metacell_graphs(metacell_graphs, metacells)
        serialize_shiny_data(metacell_graphs, "metacell_graphs", dataset = dataset, cache_dir = cache_dir)
    }

    cli_alert_info("Calculating top genes per metacell (marker genes)")
    lateral_field <- "lateral_gene"

    if (!has_name(adata$var, lateral_field)) {
        lateral_genes <- c()
        lateral <- rep(FALSE, nrow(mc_mat))
    } else {
        lateral <- adata$var[, lateral_field]
        lateral_genes <- rownames(adata$var)[adata$var[, lateral_field]]
        lateral_genes <- modify_gene_names(lateral_genes, gene_names)
    }

    serialize_shiny_data(lateral_genes, "lateral_genes", dataset = dataset, cache_dir = cache_dir)

    if (has_name(adata$var, "noisy_gene")) {
        noisy <- adata$var[, "noisy_gene"]
        noisy_genes <- rownames(adata$var)[adata$var[, "noisy_gene"]]
        noisy_genes <- modify_gene_names(noisy_genes, gene_names)
    } else {
        noisy <- rep(FALSE, nrow(mc_mat))
        noisy_genes <- c()
    }

    serialize_shiny_data(noisy_genes, "noisy_genes", dataset = dataset, cache_dir = cache_dir)


    if (!has_name(adata$var, "marker_gene")) {
        marker_genes <- calc_marker_genes(get_egc(!lateral), 20, minimal_max_log_fraction = minimal_max_log_fraction, minimal_relative_log_fraction = minimal_relative_log_fraction)
    } else {
        marker_genes <- calc_marker_genes(get_egc(adata$var[, "marker_gene"]), 20, minimal_max_log_fraction = minimal_max_log_fraction, minimal_relative_log_fraction = minimal_relative_log_fraction)
    }
    # without the genes that make up metacells with too few markers (they have no fold)
    markers_with_fold <- marker_genes %>% filter(!is.na(fp))
    if (length(unique(markers_with_fold$gene)) >= 2) {
        marker_genes <- markers_with_fold
    }
    serialize_shiny_data(marker_genes, "marker_genes", dataset = dataset, cache_dir = cache_dir)

    # cache metacell correlations of default marker genes
    cli_alert_info("Calculating metacell correlations of default marker genes")
    default_markers <- choose_markers(marker_genes, 100)
    m_norm <- get_egc(default_markers) + 1e-5
    mc_fp_markers <- m_norm / apply(m_norm, 1, median, na.rm = TRUE)
    zero_mcs <- colSums(abs(mc_fp_markers) > 0) < 2
    mc_fp_markers <- mc_fp_markers[, !zero_mcs, drop = FALSE]
    # the same distances as tgs_dist(tgs_cor(mc_fp_markers)), in time quadratic rather than cubic in the metacells
    default_markers_dist <- cor_dist(mc_fp_markers)
    serialize_shiny_data(default_markers_dist, "default_markers_dist", dataset = dataset, cache_dir = cache_dir)
    serialize_shiny_data(default_markers, "default_markers", dataset = dataset, cache_dir = cache_dir)
    rm(m_norm, mc_fp_markers, default_markers_dist)

    # serialize the inner fold matrix (if exists)
    if ("inner_fold" %in% names(adata$layers)) {
        cli_alert_info("Processing inner-folds matrix")
        inner_fold_mat <- t(adata$layers[["inner_fold"]])
        rownames(inner_fold_mat) <- rownames(mc_mat)
        colnames(inner_fold_mat) <- colnames(mc_mat)
        inner_fold_mat <- inner_fold_mat[!noisy, , drop = FALSE]

        serialize_shiny_data(inner_fold_mat, "inner_fold_mat", dataset = dataset, cache_dir = cache_dir)

        gc()

        cli_alert_info("Calculating top inner-fold genes")
        marker_genes_inner_fold <- top_fold_genes(inner_fold_mat)
        serialize_shiny_data(marker_genes_inner_fold, "marker_genes_inner_fold", dataset = dataset, cache_dir = cache_dir)
        add_tab("Inner-fold", project)
    }

    if ("inner_stdev_log" %in% names(adata$layers)) {
        cli_alert_info("Processing inner-stdev matrix")
        inner_stdev_mat <- t(adata$layers[["inner_stdev_log"]])
        rownames(inner_stdev_mat) <- rownames(mc_mat)
        colnames(inner_stdev_mat) <- colnames(mc_mat)
        inner_stdev_mat <- inner_stdev_mat[!noisy, , drop = FALSE]

        serialize_shiny_data(inner_stdev_mat, "inner_stdev_mat", dataset = dataset, cache_dir = cache_dir)

        gc()

        cli_alert_info("Calculating top inner-stdev genes")
        inner_stdev_genes <- rownames(inner_stdev_mat)[Matrix::rowSums(inner_stdev_mat) > 0]
        inner_stdev_gene_metacells <- count_positive_by_row(inner_stdev_mat[inner_stdev_genes, , drop = FALSE])
        # fp here is the number of non-zero entries per gene
        marker_genes_inner_stdev <- tibble(gene = inner_stdev_genes, fp = inner_stdev_gene_metacells) %>%
            arrange(desc(fp))
        serialize_shiny_data(marker_genes_inner_stdev, "marker_genes_inner_stdev", dataset = dataset, cache_dir = cache_dir)
        add_tab("Stdev-fold", project)
    }

    mc_genes_top2 <- marker_genes %>%
        group_by(metacell) %>%
        slice(1:2) %>%
        ungroup() %>%
        mutate(fp = fp - 0.1) %>% # fold_change_reg of calc_marker_genes()
        pivot_wider(names_from = "rank", values_from = c("gene", "fp"))

    colnames(mc_genes_top2) <- c("metacell", "top1_gene", "top2_gene", "top1_lfp", "top2_lfp")
    cell_type_colors <- NULL
    if (!is.null(metacell_types_file)) {
        if (!is.null(cell_type_field)) {
            cli_alert_warning("{.field cell_type_field} was ignored since {.field metacell_types_file} was set.")
        }
        cli_alert_info("Loading metacell type annotations from {.file {metacell_types_file}}")
        metacell_types <- fread_ids(metacell_types_file, c("metacell", "cell_type", "cluster"))
        if (has_name(metacell_types, "color")) {
            if (is.null(cell_type_colors_file)) {
                cli_alert_info("Loading cell type colors from the 'color' field at {.file {metacell_types_file}}")
                cell_type_colors <- parse_cell_type_colors(metacell_types)
            }
        }
        metacell_types <- parse_metacell_types(metacell_types, metacells)
    } else {
        if (!is.null(cell_type_field)) {
            if (!has_name(adata$obs, cell_type_field)) {
                cli_abort("{.field {cell_type_field}} is not a field in the anndata object")
            }

            cli_alert_info("Taking cell type annotations from {.field {cell_type_field}} field in the anndata object")
            metacell_types <- adata$obs %>%
                select(cell_type = !!cell_type_field) %>%
                rownames_to_column("metacell") %>%
                as_tibble()
        } else if (any(c("projected_type", "type", "cell_type", "cluster") %in% colnames(adata$obs))) {
            cell_type_field <- colnames(adata$obs)[colnames(adata$obs) %in% c("projected_type", "type", "cell_type", "cluster")]
            cell_type_field <- cell_type_field[1]
            cli_alert_info("Taking cell type annotations from {.field {cell_type_field}} field in the anndata object")
            metacell_types <- adata$obs %>%
                select(cell_type = !!cell_type_field) %>%
                rownames_to_column("metacell") %>%
                as_tibble()
        } else if (cluster_metacells) {
            cli_alert_info("Clustering in order to get initial annotation.")
            feat_mat <- get_egc(choose_markers(marker_genes, 1e3))

            km <- cluster_egc(feat_mat, verbose = verbose, k = cluster_k)
            metacell_types <- km$clusters %>%
                rename(cell_type = cluster) %>%
                mutate(cell_type = as.character(cell_type))
        } else {
            metacell_types <- tibble(metacell = metacells, cell_type = NA)
        }
    }

    metacell_types <- metacell_types %>% mutate(cell_type = forcats::fct_na_value_to_level(factor(cell_type), "(Missing)"))
    if (!is.null(cell_type_colors_file)) {
        cli_alert_info("Loading cell type color annotations from {.file {cell_type_colors_file}}")
        cell_type_colors <- parse_cell_type_colors(cell_type_colors_file)

        # Add cell types that are missing
        missing_cell_types <- setdiff(unique(metacell_types$cell_type), cell_type_colors$cell_type)
        missing_cell_types <- missing_cell_types[missing_cell_types != "(Missing)"]

        if (length(missing_cell_types) > 0) {
            cli_alert_warning("The following cell types are missing from the color annotations: {.field {missing_cell_types}}. Adding them to the color annotations with random colors.")
            new_cell_type_colors <- color_cell_types(adata, metacell_types, get_egc(choose_markers(marker_genes, 1e3))) %>%
                filter(cell_type %in% missing_cell_types) %>%
                mutate(cell_type = as.character(cell_type))

            cell_type_colors <- bind_rows(
                cell_type_colors %>% arrange(as.numeric(order)) %>% mutate(cell_type = as.character(cell_type)),
                new_cell_type_colors
            ) %>%
                distinct(cell_type, color) %>%
                mutate(order = 1:n())
        }
    } else if (is.null(cell_type_colors)) {
        if (!is.null(atlas_dataset) && !is.null(atlas_project)) { # use atlas colors
            atlas_colors <- fread(fs::path(project_cache_dir(atlas_project), atlas_dataset, "cell_type_colors.tsv"), colClasses = c("cell_type" = "character", "color" = "character")) %>% as_tibble()
            atlas_colors <- atlas_colors %>%
                bind_rows(
                    tibble(cell_type = c("Dissimilar", "Mixture", "Doublet"), color = c("gray", "darkgray", "black"), order = max(atlas_colors$order) + 1:3)
                ) %>%
                distinct(cell_type, .keep_all = TRUE)
            # if we are using the atlas cell types - use their colors
            if (all(metacell_types$cell_type %in% c(atlas_colors$cell_type, "(Missing)"))) {
                cli_alert_info("Loading cell type color annotations from {.field atlas}")
                cell_type_colors <- atlas_colors
            } else {
                types_without_colors <- setdiff(unique(metacell_types$cell_type), c(atlas_colors$cell_type, "(Missing)"))
                types_without_colors <- paste(types_without_colors, collapse = ", ")
                cli_abort("The following cell types do not have colors at the atlas: {.field {types_without_colors}}. To fix it either provide {.code cell_type_colors_file} or add the cell type(s) to the atlas colors.")
            }
        } else {
            cell_type_colors <- color_cell_types(adata, metacell_types, get_egc(choose_markers(marker_genes, 1e3)))
        }
    }

    cell_type_colors <- cell_type_colors %>%
        arrange(as.numeric(order)) %>%
        mutate(cell_type = factor(cell_type), cell_type = forcats::fct_inorder(cell_type))
    serialize_shiny_data(cell_type_colors, "cell_type_colors", dataset = dataset, cache_dir = cache_dir, flat = TRUE)

    metacell_types <- metacell_types %>%
        left_join(mc_genes_top2, by = "metacell")

    # filter metacell_types to contain only metacells that are included in mc_mat
    metacell_types <- metacell_types %>%
        filter(metacell %in% metacells) %>%
        as_tibble()

    serialize_shiny_data(metacell_types, "metacell_types", dataset = dataset, cache_dir = cache_dir, flat = TRUE)

    if (!is.null(gene_modules_file)) {
        gene_modules <- parse_gene_modules_file(gene_modules_file)
    } else {
        gene_modules <- calc_gene_modules(mc_mat[!lateral, ], k = gene_modules_k)
    }
    serialize_shiny_data(gene_modules, "gene_modules", dataset = dataset, cache_dir = cache_dir, flat = TRUE)

    var_similarity <- adata$varp$var_similarity
    if (!is.null(var_similarity)) {
        if (!methods::is(var_similarity, "sparseMatrix")) {
            cli_abort("{.field var_similarity} matrix is not a sparse matrix. This probably means that you are running an old version of the {.field metacells} python moudle. Please update the module, rerun {.field compute_for_mcview} and try again.")
        }
        cli_alert_info("Loading previously calculated 30 correlated and anti-correlated genes for each gene")

        gg_mc_top_cor <- Matrix::summary(var_similarity) %>%
            rlang::set_names(c("gene1", "gene2", "cor")) %>%
            mutate(
                gene1 = adata$var_names[gene1],
                gene2 = adata$var_names[gene2]
            ) %>%
            filter(gene1 != gene2) %>%
            as.data.frame()

        gg_mc_top_cor_pos <- gg_mc_top_cor %>%
            arrange(gene1, desc(cor)) %>%
            group_by(gene1) %>%
            slice(1:15) %>%
            ungroup() %>%
            mutate(type = "pos")
        gg_mc_top_cor_neg <- gg_mc_top_cor %>%
            arrange(gene1, cor) %>%
            group_by(gene1) %>%
            slice(1:15) %>%
            ungroup() %>%
            mutate(type = "neg")
        gg_mc_top_cor <- bind_rows(
            gg_mc_top_cor_pos,
            gg_mc_top_cor_neg
        ) %>%
            arrange(gene1, desc(cor))
        gg_mc_top_cor <- gg_mc_top_cor %>%
            mutate(gene1 = modify_gene_names(gene1, gene_names), gene2 = modify_gene_names(gene2, gene_names))
        serialize_shiny_data(gg_mc_top_cor, "gg_mc_top_cor", dataset = dataset, cache_dir = cache_dir)
    } else {
        if (calc_gg_cor) {
            cli_alert_info("Calculating top 30 correlated and anti-correlated genes for each gene")
            gg_mc_top_cor <- calc_gg_mc_top_cor(get_egc(), k = 30)
            serialize_shiny_data(gg_mc_top_cor, "gg_mc_top_cor", dataset = dataset, cache_dir = cache_dir)
        } else {
            cli_alert_info("Skipping calculation of top 30 correlated and anti-correlated genes for each gene. Some features in the app would not be available")
        }
    }

    # by blocks of genes; the rest of the import doesn't need mc_mat
    egc_stats <- purrr::map(gene_blocks(nrow(mc_mat), ncol(mc_mat)), ~ {
        egc <- mc_mat[.x, , drop = FALSE] / rep(as.vector(mc_sum), each = length(.x))
        list(mean = rowMeans(egc), max = matrixStats::rowMaxs(egc))
    })
    mean_egc <- unlist(purrr::map(egc_stats, "mean"))
    max_egc <- unlist(purrr::map(egc_stats, "max"))
    rm(mc_mat, egc_stats)
    gc()

    # cell metadata
    if (!is.null(cell_metadata)) {
        import_cell_metadata(project, dataset, cell_metadata, cell_to_metacell)
    }

    if (!is.null(outliers_anndata_file)) {
        load_outliers(outliers_anndata_file, project, dataset, gene_names = gene_names)
    }

    mc_qc_metadata <- adata$obs %>%
        rownames_to_column("metacell") %>%
        select(metacell, umis = total_umis, cells = grouped)

    if ("inner_fold" %in% names(adata$layers)) {
        # the matrix is without the noisy genes
        max_inner_fold <- col_maxs(inner_fold_mat) %>%
            tibble::enframe(name = "metacell", value = "max_inner_fold")
        max_inner_fold_no_lateral <- col_maxs(inner_fold_mat[!(rownames(inner_fold_mat) %in% lateral_genes), , drop = FALSE]) %>%
            tibble::enframe(name = "metacell", value = "max_inner_fold_no_lateral")
        mc_qc_metadata <- mc_qc_metadata %>%
            left_join(max_inner_fold, by = "metacell") %>%
            left_join(max_inner_fold_no_lateral, by = "metacell")
    }

    if ("inner_stdev_log" %in% names(adata$layers)) {
        max_inner_stdev_log <- col_maxs(inner_stdev_mat) %>%
            tibble::enframe(name = "metacell", value = "max_inner_stdev_log")
        mc_qc_metadata <- mc_qc_metadata %>%
            left_join(max_inner_stdev_log, by = "metacell")
    }

    inner_fold_mat <- inner_stdev_mat <- NULL # not needed any more

    if ("zeros" %in% names(adata$layers) && has_name(adata$obs, "__zeros_downsample_umis")) {
        fractions <- adata$X
        if (methods::is(fractions, "sparseMatrix")) {
            fractions <- methods::as(fractions, "CsparseMatrix") # columns of a dgRMatrix are slow to extract
        }
        gc()
        obs_zeros <- adata$layers[["zeros"]]
        gc()
        zero_folds <- calc_zero_folds(obs_zeros, fractions, adata$obs$`__zeros_downsample_umis`, adata$obs$grouped, genes = which(!noisy))
        rm(obs_zeros, fractions)
        gc()
        gene_avgs <- log2(mean_egc + 1e-5)

        gene_zero_fold_df <- zero_folds$genes %>%
            mutate(gene = modify_gene_names(gene, gene_names)) %>%
            mutate(avg = gene_avgs[gene], .after = zero_fold) %>%
            mutate(
                type = case_when(
                    (gene %in% lateral_genes) & (gene %in% noisy_genes) ~ "lateral, noisy",
                    gene %in% noisy_genes ~ "noisy",
                    gene %in% lateral_genes ~ "lateral",
                    TRUE ~ "other"
                )
            ) %>%
            arrange(desc(zero_fold))

        serialize_shiny_data(gene_zero_fold_df, "gene_zero_fold", dataset = dataset, cache_dir = cache_dir)

        mc_qc_metadata <- mc_qc_metadata %>%
            mutate(zero_fold = zero_folds$metacells[metacell])
    }

    if (has_name(adata$obs, "projected_correlation")) {
        mc_qc_metadata <- mc_qc_metadata %>%
            mutate(projected_correlation = adata$obs$projected_correlation)
    }

    serialize_shiny_data(mc_qc_metadata, "mc_qc_metadata", dataset = dataset, cache_dir = cache_dir)

    qc_stats <- list(
        n_outliers = uns$outliers,
        n_cells = sum(mc_qc_metadata$cells),
        n_umis = sum(mc_qc_metadata$umis),
        median_umis_per_metacell = median(mc_qc_metadata$umis, na.rm = TRUE),
        median_cells_per_metacell = median(mc_qc_metadata$cells, na.rm = TRUE)
    )
    serialize_shiny_data(qc_stats, "qc_stats", dataset = dataset, cache_dir = cache_dir)

    if (has_name(adata$var, "gene")) {
        cli::cli_abort("A column named {.field 'gene'} already exists in the var slot of the anndata object. Please rename it to avoid conflicts.")
    }

    gene_var <- adata$var %>%
        rownames_to_column("gene") %>%
        mutate(gene = modify_gene_names(gene, gene_names))

    gene_qc <- gene_var %>%
        select(gene) %>%
        mutate(max_expr = max_egc) %>%
        mutate(type = case_when(
            (gene %in% lateral_genes) & (gene %in% noisy_genes) ~ "lateral, noisy",
            gene %in% noisy_genes ~ "noisy",
            gene %in% lateral_genes ~ "lateral",
            TRUE ~ "other"
        ))

    # genes QC
    if (has_name(adata$var, "significant_inner_folds_count")) {
        gene_qc <- gene_qc %>%
            mutate(significant_inner_folds_count = adata$var$significant_inner_folds_count) %>%
            arrange(desc(significant_inner_folds_count)) %>%
            as_tibble()
    }

    if (has_name(adata$var, "correction_factor")) {
        gene_qc <- gene_qc %>%
            left_join(gene_var %>% select(gene, correction_factor), by = "gene")
    }

    if (any(grepl("^fitted_gene", colnames(adata$var)))) {
        gene_qc <- gene_qc %>%
            left_join(gene_var %>% select(gene, starts_with("fitted_gene")), by = "gene")
    }

    serialize_shiny_data(gene_qc, "gene_qc", dataset = dataset, cache_dir = cache_dir)

    if (!is.null(atlas_dataset) && is.null(atlas_project)) {
        cli_abort("Please provide {.code atlas_project} if you provide {.code atlas_dataset}")
    }

    if (!is.null(atlas_project)) {
        if (is.null(atlas_dataset)) {
            cli_abort("Please provide {.code atlas_dataset}")
        }

        if (is.null(projection_weights_file)) {
            cli_abort("Please provide {.code projection_weights_file}")
        }

        if (!is.null(gene_names)) {
            cli_warn("Use {.field gene_names} with atlas only if you are sure that the atlas and the dataset use the same gene names. Otherwise, the atlas will not be imported correctly.")
        }

        import_atlas(adata, atlas_project, atlas_dataset, projection_weights_file, dataset = dataset, cache_dir = cache_dir, copy_atlas = copy_atlas, gene_names = gene_names)
    }

    # after everything the heatmaps read was saved
    cli_alert_info("Clustering the metacells of the default heatmaps")
    default_clusterings <- tryCatch(
        calc_default_clusterings(dataset, cache_dir),
        error = function(e) {
            cli_warn("Could not cluster the default heatmaps (the app will cluster them on first use): {conditionMessage(e)}")
            NULL
        }
    )
    if (length(default_clusterings) > 0) {
        serialize_shiny_data(default_clusterings, "default_clusterings", dataset = dataset, cache_dir = cache_dir)
    }

    verify_qs2_files(import_dir)
    if (!is.null(atlas_project)) { # a project that was created without an atlas doesn't have them
        purrr::walk(setdiff(c("Projection QC", "Query", "Atlas", "Projected-fold"), yaml::read_yaml(project_config_file(project))$tabs), add_tab, project)
    }
    replace_dataset_dir(import_dir, dataset_dir, overwrite = overwrite)
    dataset <- dataset_name

    # write the version of the package
    writeLines(
        as.character(utils::packageVersion("MCView")),
        project_version_file(project)
    )
    cli::cli_alert_info("MCView version: {.field {utils::packageVersion('MCView')}}")

    if (!is.null(uns$metacells_algorithm)) {
        writeLines(
            as.character(uns$metacells_algorithm),
            project_metacells_algorithm_file(project)
        )
        cli::cli_alert_info("Metacells algorithm version: {.field {uns$metacells_algorithm}}")
    }

    # Add app.R file to make the project ready for direct deployment
    add_app_file(project)

    if (inherits(anndata_file, "AnnDataR6")) {
        if (copy_source_file) {
            # a link of a previous import: writing through it would overwrite the file it is linked to
            if (fs::link_exists(source_metacells_file_path(project))) {
                fs::link_delete(source_metacells_file_path(project))
            }
            anndata::write_h5ad(adata, source_metacells_file_path(project))
            cli::cli_alert_info("Copying the source anndata file to the project directory: {.file {source_metacells_file_path(project)}}")
        }
    } else {
        # Add metacells file symlink
        add_metacells_file(project, anndata_file, copy_source_file)
    }

    save_function_call(command_file_path(project), add_details = TRUE, project = project)
    cli::cli_alert_info("Saving the command to {.file {command_file_path(project)}}")

    cli_alert_success("{.field {dataset}} dataset imported succesfully to {.path {project}} project")
    cli::cli_ul("You can now run the app using: {.field run_app(\"{project}\")}")
    cli::cli_ul("The project is deployment-ready. Just copy the entire project directory to a Shiny server.")
    cli::cli_ul("For more advanced deployment options, you can create a bundle using: {.field create_bundle(\"{project}\", name = \"name_of_bundle\")}")
    invisible(adata)
}

#' Remove a dataset from a project
#'
#' @param project path to the project directory
#' @param dataset name of the dataset to remove
#'
#' @examples
#' \dontrun{
#' dataset_rm("PBMC", "PBMC163k")
#' }
#'
#' @export
dataset_rm <- function(project, dataset) {
    missing_datasets <- setdiff(dataset, dataset_ls(project))
    if (length(missing_datasets) > 0) {
        cli_abort("Dataset {.field {missing_datasets}} doesn't exist in project {.field {project}}.")
    }
    purrr::walk(fs::path(project_cache_dir(project), dataset), delete_dataset_dir)
}

# The fraction of the UMIs of each metacell in some of the genes (rows of mc_mat), filled in place: large matrices are
# not copied more than once
metacell_fractions <- function(mc_mat, mc_sum, genes = TRUE) {
    egc <- mc_mat[genes, , drop = FALSE]
    for (j in seq_len(ncol(egc))) {
        egc[, j] <- egc[, j] / mc_sum[[j]]
    }
    egc
}

# Blocks of genes, to go over a large matrix without copying it whole
gene_blocks <- function(n_genes, n_metacells) {
    unname(split(seq_len(n_genes), ceiling(seq_len(n_genes) / marker_block_size(n_metacells))))
}

# The largest log ratio between the observed and the expected number of cells without UMIs, for some of the genes (with
# the metacell where it is found) and for each metacell. The matrices have a row for each metacell. By blocks of genes,
# so that the fractions, the expected zeros and the folds are never dense for all the genes at once.
calc_zero_folds <- function(obs_zeros, fractions, downsample_umis, n_cells, genes) {
    metacells_max <- rep(-Inf, nrow(obs_zeros))
    blocks <- purrr::map(gene_blocks(length(genes), nrow(obs_zeros)), function(i) {
        zeros <- as.matrix(obs_zeros[, genes[i], drop = FALSE])
        # expected number of zeros assuming a poisson distribution: e^(-T * lambda)*N where T is the number of UMIs (downsampled), lambda is the average number of UMIs per cell and N is the number of cells
        expected <- exp(-as.matrix(fractions[, genes[i], drop = FALSE]) * downsample_umis) * n_cells
        zero_fold <- log(zeros + 1) - log(expected + 1)
        metacells_max <<- pmax(metacells_max, matrixStats::rowMaxs(zero_fold, useNames = FALSE))
        idx <- unname(apply(zero_fold, 2, which.max))
        at <- cbind(idx, seq_along(idx))
        tibble(gene = colnames(zeros), zero_fold = matrixStats::colMaxs(zero_fold, useNames = FALSE), obs = zeros[at], exp = expected[at], metacell = rownames(zeros)[idx])
    })
    list(genes = bind_rows(blocks), metacells = stats::setNames(metacells_max, rownames(obs_zeros)))
}

# The number of positive values in each row of a sparse or dense matrix, as double (Matrix counts in integers)
count_positive_by_row <- function(mat) {
    counts <- Matrix::rowSums(mat > 0)
    storage.mode(counts) <- "double"
    counts
}

# The maximum of each column of a sparse or dense matrix, ignoring missing values, without a dense copy
col_maxs <- function(mat) {
    if (!methods::is(mat, "sparseMatrix")) {
        return(matrixStats::colMaxs(mat, na.rm = TRUE, useNames = TRUE))
    }
    mat <- methods::as(mat, "CsparseMatrix")
    maxs <- vapply(seq_len(ncol(mat)), function(j) {
        n <- mat@p[j + 1] - mat@p[j]
        values <- mat@x[seq.int(mat@p[j] + 1, length.out = n)]
        # -Inf when all the values are missing, as matrixStats::colMaxs()
        max(-Inf, values, if (n < nrow(mat)) 0, na.rm = TRUE)
    }, numeric(1))
    stats::setNames(maxs, colnames(mat))
}

# Delete the matrices that the import doesn't use from an anndata object that was read from a file, in place. They can
# be larger than those it uses: umap_distances has a value for each pair of metacells, and layers such as total_umis
# are dense.
drop_unused_matrices <- function(adata) {
    used <- list(
        layers = c("inner_fold", "inner_stdev_log", "zeros", "corrected_fraction", "projected_fraction", "projected_fold"),
        obsp = "obs_outgoing_weights",
        varp = "var_similarity"
    )
    tryCatch(
        {
            # the python object: the fields of the R object are converted copies
            py_adata <- adata$.__enclos_env__$private$.anndata
            for (slot in names(used)) {
                for (field in setdiff(as.character(names(py_adata[[slot]])), used[[slot]])) {
                    py_adata[[slot]]$pop(field)
                }
            }
        },
        error = function(e) cli_alert_verbose("Could not delete the unused matrices: {conditionMessage(e)}")
    )
    invisible(adata)
}

is_dataset_dir <- function(dir) {
    fs::dir_exists(dir) || fs::link_exists(dir)
}

# Delete a dataset's directory if it exists. When it is a link (e.g. to a dataset of another project), only the link
# is deleted.
delete_dataset_dir <- function(dir) {
    if (fs::link_exists(dir)) {
        fs::link_delete(dir)
    } else if (fs::dir_exists(dir)) {
        fs::dir_delete(dir)
    }
}

# qs2::qs_save() doesn't fail when the disk is full: read the files back
verify_qs2_files <- function(dir) {
    purrr::walk(fs::dir_ls(dir, glob = "*.qs2"), function(file) {
        tryCatch(
            muffle_no_tbb(invisible(qs2::qs_read(file, validate_checksum = TRUE, nthreads = 8))),
            error = function(e) cli_abort("{.file {basename(file)}} was not written completely. Is the disk full?", parent = e)
        )
    })
}

# Move new_dir to dataset_dir, and then delete the dataset that was there.
replace_dataset_dir <- function(new_dir, dataset_dir, overwrite = TRUE) {
    old_dir <- NULL
    suspendInterrupts({
        if (is_dataset_dir(dataset_dir)) {
            if (!overwrite) { # written by another import in the meantime
                cli_abort("Dataset {.file {dataset_dir}} already exists. If you want to overwrite it, set {.field overwrite=TRUE}.")
            }
            old_dir <- tempfile(paste0(".", basename(dataset_dir), ".old-"), tmpdir = dirname(dataset_dir))
            if (!file.rename(dataset_dir, old_dir)) {
                cli_abort("Could not replace the existing dataset {.file {dataset_dir}}. Do you have write permissions?")
            }
        }
        if (!file.rename(new_dir, dataset_dir)) {
            if (!is.null(old_dir)) {
                file.rename(old_dir, dataset_dir)
            }
            cli_abort("Could not write the dataset {.file {dataset_dir}}. Is another import of it running?")
        }
    })
    if (!is.null(old_dir)) {
        tryCatch(
            delete_dataset_dir(old_dir),
            error = function(e) cli_warn("Could not delete {.file {old_dir}}, which holds the previous dataset: {conditionMessage(e)}")
        )
    }
}

#' List datasets in a project
#'
#' @param project path to the project directory
#'
#' @return names of the existing datasets in the project
#'
#' @examples
#' \dontrun{
#' dataset_ls("PBMC")
#' }
#'
#' @export
dataset_ls <- function(project) {
    basename(fs::dir_ls(project_cache_dir(project), type = c("directory", "symlink")))
}

#' calculate the k top correlated and anti correlated genes for each gene
#'
#' @param egc egc matrix (normalized metacell counts per gene)
#'
#' @noRd
calc_gg_mc_top_cor <- function(egc, k = 30, egc_epsilon = 1e-5) {
    lfp <- t(log2(egc + egc_epsilon))

    cm <- tgs_cor(lfp, y = lfp, pairwise.complete.obs = TRUE, spearman = FALSE)

    top_cor <- tgs_knn(cm, knn = k, diag = FALSE) %>%
        rename(gene1 = col1, gene2 = col2, cor = val) %>%
        mutate(type = "pos")
    anti_cor <- tgs_knn(-cm, knn = k, diag = FALSE) %>%
        rename(gene1 = col1, gene2 = col2, cor = val) %>%
        mutate(cor = -cor) %>%
        mutate(type = "neg")

    gg_mc_top_cor <- bind_rows(top_cor, anti_cor)

    gg_mc_top_cor <- gg_mc_top_cor %>%
        filter(!is.na(cor))

    return(gg_mc_top_cor)
}

# feat_mat: the marker genes the cell types are colored by. Not evaluated when the 3D umap is pre-calculated.
color_cell_types <- function(adata, metacell_types, feat_mat) {
    cli_alert_info("Generating cell type colors using {.pkg chameleon} package.")
    # the metacells in the order of metacell_types, as their groups below
    metacells <- as.character(metacell_types$metacell)

    if (all(c("u", "v", "w") %in% colnames(adata$obs))) {
        cli_alert_info("Coloring using pre-calculated 3D umap")
        umap_data <- adata$obs[metacells, c("u", "v", "w")]
        color_of_clusters <- chameleon::data_colors(umap_data, groups = metacell_types$cell_type, run_umap = FALSE)
    } else {
        cli_alert_info("Coloring using umap on feature matrix")
        color_of_clusters <- chameleon::data_colors(t(feat_mat[, metacells]), groups = metacell_types$cell_type)
    }

    # the default order: natural, so that cell types named by numbers are ordered 1, 2, 10 and not 1, 10, 2
    cell_type_colors <- enframe(color_of_clusters, name = "cell_type", value = "color") %>%
        slice(natural_order_cell_types(cell_type)) %>%
        mutate(order = 1:n())

    return(cell_type_colors)
}

cli_alert_verbose <- function(...) {
    verbose <- !is.null(getOption("MCView.verbose")) && getOption("MCView.verbose")
    if (verbose) {
        cli_alert_info(...)
    }
}

cli_alert_success_verbose <- function(...) {
    verbose <- !is.null(getOption("MCView.verbose")) && getOption("MCView.verbose")
    if (verbose) {
        cli_alert_success(...)
    }
}

cli_abort_compute_for_mcview <- function(field) {
    cli_abort("{.field {field}} is missing from the h5ad file. Did you remember to run {.code compute_for_mcview} using the metacells python package?")
}
