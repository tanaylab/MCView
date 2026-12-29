verify_config_file <- function(config) {
    required_fields <- c(
        "title",
        "tabs"
    )

    for (field in required_fields) {
        if (!(field %in% names(config))) {
            cli_abort("The field {.field {field}} does not exist in the config file.")
        }
    }

    # TODO: verify datasets config

    invisible(TRUE)
}


#' Initialize application config file
#'
#' @param project path of the project to initialize
#'
#' @noRd
init_config <- function(project, profile = FALSE) {
    config_file <- project_config_file(project)
    project <<- project
    cache_dir <<- project_cache_dir(project)

    config <<- yaml::read_yaml(config_file)
    verify_config_file(config)
    if (is.null(config$light_version)) {
        config$light_version <<- FALSE
    }

    verify_app_cache(project)

    if (file.exists(project_metacells_algorithm_file(project))) {
        metacells_version <- readLines(project_metacells_algorithm_file(project))
        config$metacells_version <<- metacells_version
    }
    config$profile <<- profile
}

init_defs <- function() {
    egc_epsilon <<- 1e-5
    options(spinner.type = 6)

    theme_set(theme_classic())

    init_tab_defs()

    # Choosing the default genes reads the expression matrices (the project's and the atlas's) when
    # the config doesn't set them, which took seconds for large projects: do it when a tab first uses
    # them instead of at startup. (init_selected_genes() replaces both bindings.)
    # The state of the files now, before the matrix is read: the project may be imported again before a tab uses them.
    files <- default_genes_files(dataset_ls(project)[1])
    delayedAssign("default_gene1", {
        init_selected_genes(files)
        default_gene1
    }, assign.env = globalenv())
    delayedAssign("default_gene2", {
        init_selected_genes(files)
        default_gene2
    }, assign.env = globalenv())

    expr_breaks <<- c(1e-5, 2e-5, 4e-5, 1e-4, 2e-4, 4e-4, 1e-3, 2e-3, 4e-3, 1e-2, 2e-2, 4e-2, 1e-1, 2e-1, 4e-1, 1)
}

# The files of a dataset that its default genes are chosen by, with their sizes and times
default_genes_files <- function(dataset) {
    dir <- fs::path(project_cache_dir(project), dataset)
    files <- list.files(c(dir, fs::path(dir, "atlas")), pattern = "^(mc_mat|mc_sum|lateral_genes|noisy_genes|marker_genes|metacell_types)\\.", full.names = TRUE)
    info <- file.info(files)
    list(files = basename(files), size = info$size, mtime = as.numeric(info$mtime))
}

# The default genes that a previous process of the app chose for a dataset, or NULL when there are none or the
# dataset changed since. They are kept in a hidden file, which is not loaded with the dataset's files.
stored_default_genes <- function(dataset) {
    file <- fs::path(project_cache_dir(project), dataset, ".default_genes.qs2")
    if (!file.exists(file)) {
        return(NULL)
    }
    stored <- tryCatch(qs2::qs_read(file, validate_checksum = TRUE), error = function(e) NULL)
    if (is.list(stored) && identical(stored$files, default_genes_files(dataset))) stored$genes
}

# files: the state of the dataset's files (default_genes_files) not later than when its matrix was read
init_selected_genes <- function(files = default_genes_files(dataset_ls(project)[1])) {
    force(files)
    # if selected genes are not set - choose them from the first dataset
    if (is.null(config$selected_gene1) || is.null(config$selected_gene2)) {
        dataset <- dataset_ls(project)[1]
        genes <- stored_default_genes(dataset)
        if (is.null(genes)) {
            genes <- choose_default_genes(dataset)
            dir <- app_files_dir(dataset)
            if (!is.null(dir)) {
                write_app_file(list(genes = genes, files = files), dir, ".default_genes.qs2")
            }
        }
    }

    # (when the config sets one of them, the other one isn't the same gene)
    default_gene1 <<- config$selected_gene1 %||% setdiff(genes, config$selected_gene2)[1]
    default_gene2 <<- config$selected_gene2 %||% tail(setdiff(genes, config$selected_gene1), n = 1)[1]
}

# The two genes of the first gene plots: genes with a clear range of expression over many of the metacells, which
# separate cell types, and the second different from the first.
choose_default_genes <- function(dataset) {
    mc_mat <- get_mc_data(dataset, "mc_mat")
    metacell_types <- if (has_mc_data(dataset, "metacell_types")) get_mc_data(dataset, "metacell_types")

    genes <- setdiff(rownames(mc_mat), c(get_mc_data(dataset, "lateral_genes"), get_mc_data(dataset, "noisy_genes")))
    if (has_atlas(dataset)) {
        genes <- intersect(genes, gene_names(dataset, atlas = TRUE))
    }

    # Choose from the 200 genes that are markers of the most metacells. metacell_types has the first two markers of each
    # metacell, for datasets without the marker genes.
    markers <- get_mc_data(dataset, "marker_genes")$gene %||% c(metacell_types[["top1_gene"]], metacell_types[["top2_gene"]])
    markers <- markers[markers %in% genes]
    candidates <- unique(markers)
    candidates <- head(candidates[order(-tabulate(match(markers, candidates)))], n = 200)
    if (length(candidates) < 2) {
        candidates <- head(genes[order(-matrixStats::rowMaxs(mc_mat, rows = match(genes, rownames(mc_mat)), na.rm = TRUE))], n = 200)
    }

    # the log expression (metacells x genes). Metacells without UMIs have no expression.
    egc <- t(get_mc_egc(dataset, genes = candidates))
    egc[is.na(egc)] <- 0
    egc <- log2(egc + 1e-5)
    # Its mean in each cell type (with the number of metacells of the type as its weight), so that a gene that differs
    # only between metacells of the same type, e.g. of males and females, isn't chosen
    types <- metacell_types$cell_type[match(rownames(egc), metacell_types$metacell)]
    types[is.na(types)] <- "(Missing)"
    n <- rep(1, nrow(egc))
    if (length(unique(types)) > 1) {
        egc <- rowsum(egc, types)
        n <- as.vector(table(types)[rownames(egc)])
        egc <- egc / n
    }
    egc <- (egc - rep(colSums(egc * n) / sum(n), each = nrow(egc))) * sqrt(n)

    # first the gene with the largest variance, then the one with the largest variance that the first doesn't explain
    variance <- colSums(egc^2)
    first <- which.max(variance)
    unexplained <- variance - colSums(egc * egc[, first])^2 / max(variance[first], .Machine$double.eps)
    unexplained[first] <- -Inf
    colnames(egc)[c(first, which.max(unexplained))]
}


init_tab_defs <- function() {
    tab_defs <<- list(
        "About" = list(
            title = "About",
            module_name = "about",
            icon = "info"
        ),
        "QC" = list(
            title = "QC",
            module_name = "qc",
            icon = "check"
        ),
        "Projection QC" = list(
            title = "Projection QC",
            module_name = "projection_qc",
            icon = "clipboard-check"
        ),
        "Manifold" = list(
            title = "Manifold",
            module_name = "manifold",
            icon = "project-diagram"
        ),
        "Genes" = list(
            title = "Genes",
            module_name = "gene_mc",
            icon = "wind"
        ),
        "Markers" = list(
            title = "Markers",
            module_name = "markers",
            icon = "map-marker"
        ),
        "Diff. Expression" = list(
            title = "Diff. Expression",
            module_name = "mc_mc",
            icon = "chart-bar"
        ),
        "Gene modules" = list(
            title = "Gene modules",
            module_name = "gene_modules",
            icon = "layer-group"
        ),
        "Cell types" = list(
            title = "Cell types",
            module_name = "cell_type",
            icon = "bacteria"
        ),
        "Annotate" = list(
            title = "Annotate",
            module_name = "annotate",
            icon = "pen"
        ),
        "Inner-fold" = list(
            title = "Inner-fold",
            module_name = "inner_fold",
            icon = "cloud-sun-rain"
        ),
        "Stdev-fold" = list(
            title = "Stdev-fold",
            module_name = "stdev_fold",
            icon = "cloud-sun-rain"
        ),
        "Outliers" = list(
            title = "Outliers",
            module_name = "outliers",
            icon = "user-astronaut"
        ),
        "Projected-fold" = list(
            title = "Projected-fold",
            module_name = "proj_fold",
            icon = "cloud-moon-rain"
        ),
        "Flow" = list(
            title = "Flow",
            module_name = "flow",
            icon = "water"
        ),
        "Samples" = list(
            title = "Samples",
            module_name = "samples",
            icon = "vials"
        ),
        "Query" = list(
            title = "Query",
            module_name = "query",
            icon = "video"
        ),
        "Atlas" = list(
            title = "Atlas",
            module_name = "atlas",
            icon = "atlas"
        ),
        "Gene correlation" = list(
            title = "Gene correlation",
            module_name = "gene_correlation",
            icon = "exchange-alt"
        ),
        "Spatial" = list(
            title = "Spatial",
            module_name = "spatial",
            icon = "puzzle-piece"
        ),
        "ST flow" = list(
            title = "ST flow",
            module_name = "st_flow",
            icon = "arrows-split-up-and-left"
        ),
        "Beatle flow" = list(
            title = "Beatle flow",
            module_name = "beatle_flow",
            icon = "puzzle-piece"
        ),
        "Stf view" = list(
            title = "Stf view",
            module_name = "Stf_view",
            icon = "puzzle-piece"
        )
    )

    default_tabs <- c("About", "Genes", "Diff. Expression")

    cur_config <- config

    if (!is.null(cur_config$tabs)) {
        cur_config$original_tabs <- cur_config$tabs
        cur_config$tabs[cur_config$tabs == "Metacells"] <- "Diff. Expression" # here for backward compatibility
        cur_config$tabs <- cur_config$tabs[config$tabs != "Metadata"] # ignore "Metadata" for backward compatibility
        for (.x in cur_config$tabs) {
            if (!(.x %in% names(tab_defs))) {
                cli_warn("{.x} is not a valid tab name. Update `tabs` in your configuration file.")
                cur_config$tabs <- cur_config$tabs[cur_config$tabs != .x]
            }
        }
    } else {
        cur_config$tabs <- default_tabs
    }

    if (!is.null(config$light_version) && config$light_version) {
        # exclude Gene correlation tab in light version (before the excluded tabs are removed below)
        cur_config$excluded_tabs <- unique(c(cur_config$excluded_tabs, "Gene correlation"))
    }

    if (!is.null(cur_config$excluded_tabs)) {
        tab_defs <<- tab_defs[!(names(tab_defs) %in% cur_config$excluded_tabs)]
        cur_config$tabs <- cur_config$tabs[!(cur_config$tabs %in% cur_config$excluded_tabs)]
    }

    if (!rmarkdown::pandoc_available() && "About" %in% cur_config$tabs) {
        warning("pandoc is not available, removing 'About' tab'")
        cur_config$tabs <- cur_config$tabs[cur_config$tabs != "About"]
    }

    if (!is.null(config$light_version) && config$light_version) {
        # make the About tab first if exists
        if ("About" %in% cur_config$tabs) {
            cur_config$tabs <- c("About", cur_config$tabs[cur_config$tabs != "About"])
        }
    }

    config <<- cur_config
}

# The tabs of datasets with spatial data
spatial_tabs <- c("Spatial", "ST flow", "Beatle flow", "Stf view")

order_tabs <- function(tabs) {
    tabs_order <- c("QC", "Projection QC", "Manifold", spatial_tabs, "Genes", "Query", "Atlas", "Markers", "Gene modules", "Gene correlation", "Projected-fold", "Diff. Expression", "Samples", "Cell types", "Annotate")

    # order the tabs according to the order in tabs_order. Tabs that are not in tabs_order will be added at the end
    new_tabs <- c(tabs_order[tabs_order %in% tabs], tabs[!(tabs %in% tabs_order)])

    if ("About" %in% tabs) {
        new_tabs <- c(setdiff(new_tabs, "About"), "About")
    }

    return(new_tabs)
}

# without reading mc_mat when the dataset has mc_dimnames (see get_mc_dimnames())
gene_names <- function(dataset, atlas = FALSE) {
    get_mc_dimnames(dataset, atlas = atlas)$genes
}

gene_names_label <- function(dataset, atlas = FALSE, gene_modules = NULL) {
    gene_names <- gene_names(dataset, atlas)
    if (is.null(gene_names)) {
        return(gene_names)
    }
    names(gene_names) <- gene_label(gene_names, dataset, gene_modules)
    return(gene_names)
}


#' Access files in the current app
#'
#' @param ... Character vector specifying directory and or file to
#'     point to inside the current package.
#'
#' @noRd
app_sys <- function(...) {
    system.file(..., package = "MCView")
}
