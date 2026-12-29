# Read a legacy pre-qs2 cache file. New projects are serialized with qs2; `qs` is
# archived from CRAN and kept only as an optional (Suggests) dependency, so guard
# its use and tell the user how to recover when it isn't installed.
read_legacy_qs <- function(qs_file, name = fs::path_file(qs_file)) {
    if (!requireNamespace("qs", quietly = TRUE)) {
        cli_abort(c(
            "Found a legacy {.file .qs} cache for {.field {name}}, but the {.pkg qs} package is not installed.",
            "i" = "Re-import this project with the current MCView (it serializes with {.pkg qs2}), or install the archived {.pkg qs} package to read the old cache."
        ))
    }
    # decompress with several threads: ~3x faster on large matrices
    qs::qread(qs_file, nthreads = 4)
}

# Without the warning of a qs2 that was built without TBB (e.g. from source, by default), which uses one thread
muffle_no_tbb <- function(expr) {
    withCallingHandlers(expr, warning = function(w) if (grepl("TBB not available", conditionMessage(w))) invokeRestart("muffleWarning"))
}

serialize_shiny_data <- function(object, name, dataset, cache_dir, df2mat = FALSE, flat = FALSE, ...) {
    dataset_dir <- fs::path(cache_dir, dataset)

    if (!fs::dir_exists(dataset_dir)) {
        fs::dir_create(dataset_dir)
    }

    if (df2mat) {
        object <- as.data.frame(object) %>% rownames_to_column("__rowname__")
    }

    if (flat) {
        fwrite(object, fs::path(dataset_dir, glue("{name}.tsv")), sep = "\t")
    } else {
        # the number of threads doesn't change the file: a mc_mat of 15K metacells takes 11 s with one and 1.8 s with 8
        muffle_no_tbb(qs2::qs_save(object, fs::path(dataset_dir, glue("{name}.qs2")), nthreads = 8, ...))
    }

    # every writer of mc_mat (import, import of metacell1 projects) also writes its names
    if (name == "mc_mat") {
        qs2::qs_save(mc_dimnames_of(object), fs::path(dataset_dir, "mc_dimnames.qs2"))
    }

    cli_alert_success_verbose("saved {.field {name}}")
}

# The gene and metacell names of mc_mat are also stored in a small file (mc_dimnames, ~140 KB for 33K genes and
# 5K metacells), so that the app gets them without reading the matrix (1.4 GB in memory, seconds to read): at
# startup, in the QC tab and wherever only the names of genes or metacells are needed.
mc_dimnames_of <- function(mc_mat) {
    list(genes = rownames(mc_mat), metacells = colnames(mc_mat))
}

is_mc_dimnames <- function(x) {
    is.list(x) && all(c("genes", "metacells") %in% names(x))
}

# Write mc_dimnames to `dir` for the next processes of the app, when the project's directory is writable
write_mc_dimnames <- function(dimnames, dir) {
    write_app_file(dimnames, dir, "mc_dimnames.qs2")
}

# Write a file of a dataset from a running app: to a hidden temporary file first, renamed to `name`, so that another
# process never reads a partial file (hidden files are not loaded, nor part of the shiny cache key). Returns whether
# it was written; never fails.
write_app_file <- function(object, dir, name) {
    tryCatch(
        {
            file <- fs::path(dir, name)
            tmp <- tempfile(paste0(".", sub("^\\.", "", name), "-"), tmpdir = dir)
            on.exit(unlink(tmp), add = TRUE)
            qs2::qs_save(object, tmp)
            # readable by whoever can read the dataset: "Run locally" and create_bundle() copy also the hidden files
            mc_mat_file <- list.files(dir, pattern = "^mc_mat\\.", full.names = TRUE)
            if (length(mc_mat_file) > 0) {
                Sys.chmod(tmp, file.mode(mc_mat_file[1]), use_umask = FALSE)
            }
            file.rename(tmp, file)
        },
        error = function(e) FALSE,
        warning = function(w) FALSE
    )
}

# Whether `dir` is `root` or under it, following links
is_inside_dir <- function(dir, root) {
    tryCatch(
        {
            real <- fs::path_real(dir)
            root <- fs::path_real(root)
            real == root || startsWith(real, paste0(root, "/"))
        },
        error = function(e) FALSE
    )
}

# The directory of a dataset, for the files that the running app keeps there for its next processes, or NULL when it
# can't be written or is linked from outside the project
app_files_dir <- function(dataset) {
    cache_dir <- project_cache_dir(project)
    dir <- fs::path(cache_dir, dataset)
    if (is_inside_dir(dir, cache_dir) && file.access(dir, 2) == 0) dir
}

# Once mc_mat of a dataset's environment `env` was read from `dir`: if the names stored for it are missing or
# differ, the matrix wins: keep its names in memory and try to write them, unless `dir` is linked from outside
# the project's cache directory `cache_dir` (e.g. an atlas linked from its own project). Returns mc_mat.
sync_mc_dimnames <- function(mc_mat, env, dir, cache_dir) {
    dimnames <- mc_dimnames_of(mc_mat)
    if (!identical(stored_mc_dimnames(env), dimnames)) {
        assign("mc_dimnames", dimnames, envir = env)
        if (is_inside_dir(dir, cache_dir)) {
            write_mc_dimnames(dimnames, dir)
        }
    }
    mc_mat
}

# mc_dimnames of a dataset's environment, read from its file if it wasn't yet, or NULL. An unreadable file is
# dropped, so that it isn't read again.
stored_mc_dimnames <- function(env) {
    if (!exists("mc_dimnames", envir = env, inherits = FALSE)) {
        return(NULL)
    }
    dimnames <- tryCatch(env[["mc_dimnames"]], error = function(e) NULL)
    if (!is_mc_dimnames(dimnames)) {
        rm("mc_dimnames", envir = env)
        return(NULL)
    }
    dimnames
}

# The gene and metacell names of a dataset's mc_mat (list(genes =, metacells =)), or NULL without mc_mat. From
# mc_dimnames when the dataset has it, otherwise from mc_mat (projects imported before mc_dimnames existed), which
# also writes mc_dimnames for the next processes.
get_mc_dimnames <- function(dataset, atlas = FALSE) {
    env <- if (atlas) mc_data[[dataset]]$atlas else mc_data[[dataset]]
    if (is.null(env)) {
        return(NULL)
    }
    if (!is.environment(env)) { # a list of the dataset's objects (tests)
        return(env[["mc_dimnames"]] %||% (if (!is.null(env[["mc_mat"]])) mc_dimnames_of(env[["mc_mat"]])))
    }
    dimnames <- stored_mc_dimnames(env)
    if (!is.null(dimnames)) {
        return(dimnames)
    }
    if (!exists("mc_mat", envir = env, inherits = FALSE)) {
        return(NULL)
    }
    # reading mc_mat stores its names (see lazy_load_files())
    dimnames <- mc_dimnames_of(env[["mc_mat"]])
    assign("mc_dimnames", dimnames, envir = env)
    dimnames
}

dataset_metacell_names <- function(dataset, atlas = FALSE) {
    get_mc_dimnames(dataset, atlas = atlas)$metacells
}

load_shiny_data <- function(name, dataset, cache_dir, atlas = FALSE) {
    if (atlas) {
        cache_dir <- fs::path(cache_dir, dataset, "atlas")
    } else {
        cache_dir <- fs::path(cache_dir, dataset)
    }

    flat_file <- fs::path(cache_dir, glue("{name}.tsv"))
    if (fs::file_exists(flat_file)) {
        # the app doesn't use the names of the cells, which take most of the time and memory of reading their metadata
        object <- fread_ids(flat_file, drop = if (name == "cell_metadata") "cell_id")
        if (name == "metadata" && has_mc_data(dataset, "metadata_colors", atlas = atlas)) {
            # categories that are numbers are read as numbers
            for (field in names(purrr::keep(get_mc_data(dataset, "metadata_colors", atlas = atlas), is_category_colors))) {
                if (is_numeric_field(object, field)) {
                    object[[field]] <- as.character(object[[field]])
                }
            }
        }
    } else {
        qs2_file <- fs::path(cache_dir, glue("{name}.qs2"))
        qs_file <- fs::path(cache_dir, glue("{name}.qs"))
        if (fs::file_exists(qs2_file)) {
            # decompress with several threads: reading a 30K metacells mc_mat takes 8 s with one
            # thread and 1.6 s with 8
            object <- muffle_no_tbb(qs2::qs_read(qs2_file, nthreads = 8))
        } else if (fs::file_exists(qs_file)) {
            object <- read_legacy_qs(qs_file, name)
        } else {
            cli_abort("Cannot find {.file {name}} in {.file {cache_dir}} (looked for .qs2 and .qs files)")
        }
    }

    if (is.data.frame(object) && rlang::has_name(object, "__rowname__")) {
        object <- object %>%
            remove_rownames() %>%
            column_to_rownames("__rowname__") %>%
            as.matrix()
    }

    # Projects imported with older versions store some sparse matrices (e.g. inner_fold_mat) as triplets (dgTMatrix),
    # which Matrix converts whole on every row or column subset (~0.4 s and 200 MB of temporary memory for a gene of
    # a 33K x 5.3K matrix): convert them once.
    if (methods::is(object, "TsparseMatrix")) {
        object <- methods::as(object, "CsparseMatrix")
    }

    # projects imported before the projected matrix was stored dense
    if (name == "projected_mat") {
        object <- densify_if_mostly_nonzero(object)
    }

    # projects imported with MCView 0.2.7 to 0.2.9 (2023)
    if (name == "mc_qc_metadata") {
        if (!has_name(object, "metacell")) {
            object <- rownames_to_column(as.data.frame(object), "metacell")
        }
        # the QC tab shows the max inner-fold without lateral and noisy genes by default
        if (has_name(object, "max_inner_fold") && !has_name(object, "max_inner_fold_no_lateral") && has_mc_data(dataset, "inner_fold_mat", atlas = atlas)) {
            mat <- get_mc_data(dataset, "inner_fold_mat", atlas = atlas)
            excluded <- c(get_mc_data(dataset, "lateral_genes", atlas = atlas), get_mc_data(dataset, "noisy_genes", atlas = atlas))
            mat <- mat[!(rownames(mat) %in% excluded), , drop = FALSE]
            object$max_inner_fold_no_lateral <- unname(col_maxs(mat))[match(object$metacell, colnames(mat))]
        }
    }
    if (name == "gene_zero_fold" && !atlas && !has_name(object, "type")) {
        object$type <- annotate_genes(object$gene, dataset)
        if (!has_name(object, "avg")) { # log2 of the gene's mean fraction over the metacells, as import_dataset() computes it
            mc_mat <- get_mc_data(dataset, "mc_mat")
            avg <- log2(as.vector(mc_mat %*% (1 / get_mc_sum(dataset))) / ncol(mc_mat) + 1e-5)
            object$avg <- avg[match(object$gene, rownames(mc_mat))]
        }
    }

    return(object)
}

# A dgCMatrix that is mostly non-zero (e.g. the projected matrix) as a dense matrix: above 2/3
# non-zeros it takes less memory (8 bytes per value instead of 12 per non-zero), and reading a
# gene from it takes ~1ms instead of ~0.5s.
densify_if_mostly_nonzero <- function(x) {
    if (methods::is(x, "dgCMatrix") && length(x@x) > 2 / 3 * prod(dim(x))) {
        x <- as.matrix(x)
    }
    x
}

# Bind each cache file to a promise (delayedAssign) in `env`, so a file is read only
# when its object is first accessed and objects that are never used are never read.
# - Never read an unread object inside a forked process (future_promise, mclapply): read it
#   in the parent first. qs2 reads with TBB threads, which can't start after a fork, and the
#   object would be read again in every fork.
# - A running app reads a file when the object is first used, possibly long after it started,
#   so it can mix files from before and after a re-import or an update_*() call: restart the
#   app after those.
lazy_load_files <- function(env, files, dataset, cache_dir, atlas = FALSE) {
    # load_shiny_data() reads the .qs2 when a .qs of the same name exists (e.g. after
    # dev/convert_qs_to_qs2.R), so drop the .qs: without the qs package the check below
    # would otherwise read the whole .qs2 at startup
    files <- files[!(grepl("\\.qs$", files) & paste0(files, "2") %in% files)]
    # mc_dimnames older than mc_mat is stale (e.g. a new mc_mat copied over an older cache): ignore it,
    # so that the names are taken from mc_mat (and written again)
    dir <- if (atlas) fs::path(cache_dir, dataset, "atlas") else fs::path(cache_dir, dataset)
    mat_file <- intersect(c("mc_mat.qs2", "mc_mat.qs", "mc_mat.tsv"), files)[1]
    if ("mc_dimnames.qs2" %in% files && !is.na(mat_file) &&
        isTRUE(file.mtime(fs::path(dir, "mc_dimnames.qs2")) < file.mtime(fs::path(dir, mat_file)))) {
        files <- setdiff(files, "mc_dimnames.qs2")
    }
    for (fn in files) {
        local({
            var_name <- basename(fn) %>%
                sub("\\.(qs2|qs)$", "", .) %>%
                sub("\\.tsv$", "", .)
            if (grepl("\\.qs$", fn) && !requireNamespace("qs", quietly = TRUE)) {
                # fail at startup, as before, unless a .tsv of the same name exists (a .qs with a
                # .qs2 next to it was dropped above)
                load_shiny_data(var_name, dataset, cache_dir, atlas = atlas)
            }
            if (var_name == "mc_mat") {
                delayedAssign(var_name, sync_mc_dimnames(load_shiny_data(var_name, dataset, cache_dir, atlas = atlas), env, dir, cache_dir), assign.env = env)
            } else if (var_name == "default_markers_dist") {
                # 8 * n * (n - 1) / 2 bytes (2.5 GB for 25K metacells), and used only to cluster the Markers heatmap,
                # which is then cached: read it on each use and don't keep it
                makeActiveBinding(var_name, function() load_shiny_data(var_name, dataset, cache_dir, atlas = atlas), env)
            } else {
                delayedAssign(var_name, load_shiny_data(var_name, dataset, cache_dir, atlas = atlas), assign.env = env)
            }
        })
    }
}

load_all_mc_data_atlas <- function(dataset, cache_dir) {
    atlas_dir <- fs::path(cache_dir, dataset, "atlas")
    if (fs::dir_exists(atlas_dir)) {
        files <- list.files(atlas_dir, pattern = "*\\.(qs2|qs|tsv|csv)")

        if (is.null(mc_data[[dataset]])) {
            mc_data[[dataset]] <<- new.env(parent = emptyenv())
        }

        if (is.null(mc_data[[dataset]]$atlas)) {
            mc_data[[dataset]]$atlas <<- new.env(parent = emptyenv())
        }

        lazy_load_files(mc_data[[dataset]]$atlas, files, dataset, cache_dir, atlas = TRUE)
    }
}

load_all_mc_data <- function(dataset, cache_dir) {
    atlas_dir <- fs::path(cache_dir, dataset, "atlas")
    if (fs::dir_exists(atlas_dir)) {
        load_all_mc_data_atlas(dataset, cache_dir)
    }

    files <- list.files(fs::path(cache_dir, dataset), pattern = "*\\.(qs2|qs|tsv|csv)")

    if (is.null(mc_data[[dataset]])) {
        mc_data[[dataset]] <<- new.env(parent = emptyenv())
    }

    lazy_load_files(mc_data[[dataset]], files, dataset, cache_dir)
}

verify_app_cache <- function(project, required_files = c("mc_mat", "mc_sum", "mc2d", "metacell_types", "cell_type_colors"), datasets = NULL) {
    cache_dir <- project_cache_dir(project)
    if (is.null(datasets)) {
        datasets <- dataset_ls(project)
    }

    for (dataset in datasets) {
        dataset_dir <- fs::path(cache_dir, dataset)
        for (file in required_files) {
            extensions <- c(".qs2", ".qs", ".tsv", ".csv")
            found <- any(purrr::map_lgl(extensions, ~ fs::file_exists(fs::path(dataset_dir, paste0(file, .x)))))
            if (!found) {
                cli_abort("The file {.file {file}} is missing in {.file {dataset_dir}}. Did you forget to import?")
            }
        }
    }
}

load_all_data <- function(cache_dir, datasets = NULL) {
    if (is.null(datasets)) {
        datasets <- dataset_ls(project)
    }

    mc_data <<- list()

    purrr::walk(datasets, ~ load_all_mc_data(dataset = .x, cache_dir = cache_dir))
}

get_cell_type_data <- function(dataset, atlas = FALSE) {
    if (atlas) {
        cell_type_colors <- mc_data[[dataset]]$atlas[["cell_type_colors"]]
    } else {
        cell_type_colors <- mc_data[[dataset]][["cell_type_colors"]]
    }

    cell_type_colors <- cell_type_colors %>%
        filter(!is.na(cell_type)) %>%
        mutate(cell_type = as.character(cell_type)) %>%
        # a cell type with two colors (e.g. "Doublet" of the atlas) would duplicate its metacells when they are joined
        distinct(cell_type, .keep_all = TRUE)

    # the rows of an imported file can be in another order than its order field
    if (rlang::has_name(cell_type_colors, "order")) {
        cell_type_colors <- cell_type_colors %>% arrange(order)
    }

    # Projects imported before the default order was natural have cell types named by numbers in the order
    # of sort() (1, 10, 11, ..., 2): show them as 1, 2, ..., 10. Any other order is the user's and is kept.
    ord <- cell_types_display_order(cell_type_colors$cell_type)
    if (!identical(ord, seq_along(ord))) {
        cell_type_colors <- cell_type_colors[ord, , drop = FALSE]
        if (rlang::has_name(cell_type_colors, "order")) {
            cell_type_colors$order <- seq_len(nrow(cell_type_colors))
        }
    }
    return(cell_type_colors)
}

get_metacell_types_data <- function(dataset, atlas = FALSE) {
    if (atlas) {
        metacell_types <- mc_data[[dataset]]$atlas[["metacell_types"]]
    } else {
        metacell_types <- mc_data[[dataset]][["metacell_types"]]
    }

    if (!is.factor(metacell_types$cell_type)) {
        metacell_types$cell_type <- factor(metacell_types$cell_type)
    }
    metacell_types <- metacell_types %>%
        mutate(cell_type = as.character(forcats::fct_na_value_to_level(cell_type, "(Missing)"))) %>%
        mutate(metacell = as.character(metacell))

    cell_type_colors <- get_cell_type_data(dataset, atlas = atlas)

    metacell_types <- metacell_types %>%
        left_join(cell_type_colors %>% select(cell_type, mc_col = color), by = "cell_type")

    return(metacell_types)
}

get_mc_color_key <- function(dataset) {
    get_metacell_types_data(dataset) %>%
        distinct(cell_type, mc_col) %>%
        rename(group = cell_type, color = mc_col) %>%
        as.data.frame()
}

get_metadata <- function(dataset, atlas = FALSE) {
    if (atlas) {
        return(mc_data[[dataset]]$atlas[["metadata"]])
    } else {
        metadata <- mc_data[[dataset]][["metadata"]]
    }

    if (!is.null(metadata)) {
        # get_metadata() is called dozens of times per session, so join only once
        if (!is.null(mc_data[[dataset]][["metadata_with_qc"]])) {
            return(mc_data[[dataset]][["metadata_with_qc"]])
        }
        mc_qc_metadata <- mc_data[[dataset]][["mc_qc_metadata"]]
        if (!is.null(mc_qc_metadata)) {
            same_colnames <- intersect(colnames(mc_qc_metadata), colnames(metadata))
            same_colnames <- same_colnames[same_colnames != "metacell"]

            mc_qc_metadata <- mc_qc_metadata %>%
                select(-any_of(same_colnames))

            if (!is.null(mc_qc_metadata)) {
                metadata <- metadata %>%
                    left_join(mc_qc_metadata, by = "metacell")
            }
        }
        mc_data[[dataset]][["metadata_with_qc"]] <<- metadata
    }


    return(metadata)
}

get_mc_data <- function(dataset, var_name, atlas = FALSE) {
    if (var_name == "metacell_types") {
        return(get_metacell_types_data(dataset, atlas = atlas))
    } else if (var_name == "cell_type_colors") {
        return(get_cell_type_data(dataset, atlas = atlas))
    } else if (var_name == "metadata") {
        return(get_metadata(dataset, atlas = atlas))
    }

    if (atlas) {
        return(mc_data[[dataset]]$atlas[[var_name]])
    } else {
        return(mc_data[[dataset]][[var_name]])
    }
}

get_mc_config <- function(dataset, var_name) {
    if (is.null(config$datasets)) {
        return(NULL)
    }
    if (is.null(config$datasets[[dataset]])) {
        return(NULL)
    }
    config$datasets[[dataset]][[var_name]]
}

# Check that an object exists without reading it from disk
has_mc_data <- function(dataset, var_name, atlas = FALSE) {
    env <- if (atlas) mc_data[[dataset]]$atlas else mc_data[[dataset]]
    !is.null(env) && exists(var_name, envir = env, inherits = FALSE)
}

has_network <- function(dataset) {
    has_mc_data(dataset, "mc_network")
}

has_time <- function(dataset) {
    has_mc_data(dataset, "time_annot")
}

has_metadata <- function(dataset, atlas = FALSE) {
    has_mc_data(dataset, "metadata", atlas = atlas)
}

has_cell_metadata <- function(dataset) {
    has_mc_data(dataset, "cell_metadata")
}

has_samples <- function(dataset) {
    if (!has_cell_metadata(dataset)) {
        return(FALSE)
    }
    # read only the header of the (one row per cell) table, which is otherwise loaded at the
    # first session just for this check
    tsv <- fs::path(project_cache_dir(project), dataset, "cell_metadata.tsv")
    if (fs::file_exists(tsv)) {
        return("samp_id" %in% names(fread(tsv, nrows = 0)))
    }
    cell_md <- get_mc_data(dataset, "cell_metadata")
    return(rlang::has_name(cell_md, "samp_id"))
}

has_projection <- function(dataset) {
    has_mc_data(dataset, "query_md")
}

has_corrected <- function(dataset) {
    has_mc_data(dataset, "mc_mat_corrected")
}

has_atlas <- function(dataset) {
    !is.null(mc_data[[dataset]]$atlas)
}

any_has_atlas <- function(project) {
    any(purrr::map_lgl(dataset_ls(project), has_atlas))
}

calc_samp_mc_count <- function(dataset) {
    metadata <- get_mc_data(dataset, "cell_metadata")
    metadata <- metadata[which(metadata$metacell != -1 & !is.na(metadata$samp_id)), c("samp_id", "metacell")]
    samples <- sort(unique(metadata$samp_id))
    metacells <- sort(unique(metadata$metacell))
    # the index of each cell's sample and metacell in the matrix
    idxs <- match(metadata$samp_id, samples) + length(samples) * (match(metadata$metacell, metacells) - 1L)
    samp_mc_count <- matrix(
        as.double(tabulate(idxs, length(samples) * length(metacells))),
        nrow = length(samples),
        dimnames = list(as.character(samples), as.character(metacells))
    )
    mc_data[[dataset]][["samp_mc_count"]] <<- samp_mc_count
    return(samp_mc_count)
}

get_samp_mc_count <- function(dataset) {
    return(get_mc_data(dataset, "samp_mc_count") %||% calc_samp_mc_count(dataset))
}

calc_samp_mc_frac <- function(dataset) {
    metadata <- get_mc_data(dataset, "cell_metadata")
    samp_mc_count <- get_samp_mc_count(dataset)
    samp_mc_frac <- samp_mc_count / rowSums(samp_mc_count)
    mc_data[[dataset]][["samp_mc_frac"]] <<- samp_mc_frac
    return(samp_mc_frac)
}

get_samp_mc_frac <- function(dataset) {
    return(get_mc_data(dataset, "samp_mc_frac") %||% calc_samp_mc_frac(dataset))
}

calc_samp_metadata <- function(dataset) {
    metadata <- get_mc_data(dataset, "cell_metadata") %>% select(-any_of(c("metacell", "cell_id", "outlier")))
    samp_columns <- metadata %>%
        group_by(samp_id) %>%
        summarise_all(n_distinct)
    samp_columns <- colnames(samp_columns)[purrr::map_lgl(colnames(samp_columns), ~ all(samp_columns[[.x]] == 1))]
    samp_md <- metadata %>%
        select(samp_id, samp_columns) %>%
        arrange(samp_id) %>%
        distinct(samp_id, .keep_all = TRUE)

    mc_data[[dataset]][["samp_metadata"]] <<- samp_md
    return(samp_md)
}

get_samp_metadata <- function(dataset) {
    if (!has_cell_metadata(dataset)) {
        return(NULL)
    }
    return(get_mc_data(dataset, "samp_metadata") %||% calc_samp_metadata(dataset))
}

calc_samples_list <- function(dataset) {
    if (!has_cell_metadata(dataset)) {
        return(NULL)
    }
    samp_md <- get_samp_metadata(dataset)
    samp_list <- natural_sort_cell_types(unique(stats::na.omit(samp_md$samp_id)))
    mc_data[[dataset]][["samp_list"]] <<- samp_list
    return(samp_list)
}

get_samples_list <- function(dataset) {
    get_mc_data(dataset, "samp_list") %||% calc_samples_list(dataset)
}

dataset_metadata_fields <- function(dataset, atlas = FALSE) {
    metadata <- get_mc_data(dataset, "metadata", atlas = atlas)
    if (is.null(metadata)) {
        return(c())
    }
    fields <- colnames(metadata)
    fields <- fields[fields != "metacell"]
    fields <- fields[!(fields %in% c("samp_id", "cell_id"))]
    fields <- fields[!grepl("samp_id: ", fields)]
    return(fields)
}

dataset_metadata_fields_numeric <- function(dataset, atlas = FALSE) {
    fields <- dataset_metadata_fields(dataset, atlas = atlas)
    df <- get_mc_data(dataset, "metadata", atlas = atlas)
    numeric_f <- purrr::map_lgl(fields, ~ is_numeric_field(df, .x))
    return(fields[numeric_f])
}

dataset_metadata_fields_categorical <- function(dataset, atlas = FALSE) {
    fields <- dataset_metadata_fields(dataset, atlas = atlas)
    df <- get_mc_data(dataset, "metadata", atlas = atlas)

    if (is.null(df) || length(fields) == 0) {
        return(c())
    }

    # Filter to non-numeric fields first
    numeric_f <- purrr::map_lgl(fields, ~ is_numeric_field(df, .x))
    categorical_fields <- fields[!numeric_f]

    # Filter out fields with only one unique non-empty value (nothing to filter)
    filterable_fields <- purrr::keep(categorical_fields, function(field) {
        values <- df[[field]]
        # Remove NULL, NA, and empty strings
        clean_values <- values[!is.na(values) & !is.null(values) & values != ""]
        unique_values <- unique(clean_values)
        length(unique_values) > 1
    })

    return(filterable_fields)
}

dataset_cell_metadata_fields <- function(dataset, atlas = FALSE) {
    metadata <- get_mc_data(dataset, "cell_metadata", atlas = atlas)
    if (is.null(metadata)) {
        return(c())
    }
    fields <- colnames(metadata)
    fields <- fields[!(fields %in% c("samp_id", "cell_id"))]
    fields <- fields[!grepl("samp_id: ", fields)]

    return(fields)
}

dataset_cell_metadata_fields_numeric <- function(dataset, atlas = FALSE) {
    fields <- dataset_cell_metadata_fields(dataset, atlas = atlas)
    df <- get_mc_data(dataset, "cell_metadata")
    numeric_f <- purrr::map_lgl(fields, ~ is_numeric_field(df, .x))
    return(fields[numeric_f])
}

dataset_cell_metadata_fields_categorical <- function(dataset, atlas = FALSE) {
    fields <- dataset_cell_metadata_fields(dataset, atlas = atlas)
    df <- get_mc_data(dataset, "cell_metadata")
    numeric_f <- purrr::map_lgl(fields, ~ is_numeric_field(df, .x))
    return(fields[!numeric_f])
}

is_numeric_field <- function(df, field) {
    if (is.null(df)) {
        return(FALSE)
    }

    if (is.null(field)) {
        return(FALSE)
    }

    if (is.character(df[[field]])) {
        return(FALSE)
    }

    if (is.logical(df[[field]])) {
        return(FALSE)
    }

    if (is.numeric(df[[field]])) {
        return(TRUE)
    }

    return(FALSE)
}

get_metacell_ids <- function(project, dataset) {
    colnames(load_shiny_data("mc_mat", dataset, project_cache_dir(project)))
}

has_gg_mc_top_cor <- function(project, dataset) {
    has_mc_data(dataset, "gg_mc_top_cor")
}

# The rows of each gene in gg_mc_top_cor (a list named by gene1), or NULL without gg_mc_top_cor. Finding the rows of a
# gene in the table (~1M rows) takes ~10 ms, and the selectors of correlated genes do it several times per render,
# so index the table once per dataset.
get_gg_mc_top_cor_index <- function(dataset, atlas = FALSE) {
    env <- if (atlas) mc_data[[dataset]]$atlas else mc_data[[dataset]]
    if (is.null(env)) {
        return(NULL)
    }
    index <- env[["gg_mc_top_cor_index"]]
    if (is.null(index)) {
        gg_mc_top_cor <- get_mc_data(dataset, "gg_mc_top_cor", atlas = atlas)
        if (is.null(gg_mc_top_cor)) {
            return(NULL)
        }
        index <- split(seq_len(nrow(gg_mc_top_cor)), gg_mc_top_cor$gene1)
        if (is.environment(env)) {
            assign("gg_mc_top_cor_index", index, envir = env)
        }
    }
    return(index)
}

# The UMIs of each metacell, which its counts in mc_mat are divided by (corrected: in mc_mat_corrected).
# A dataset that was projected on an atlas has in "mc_sum" only the UMIs of the genes that the atlas also has: these are
# the sums of the corrected counts, but mc_mat has the UMIs of all the genes.
get_mc_sum <- function(dataset, atlas = FALSE, corrected = FALSE) {
    env <- if (atlas) mc_data[[dataset]]$atlas else mc_data[[dataset]]
    if (!corrected && is.environment(env) && exists("mc_mat_corrected", envir = env, inherits = FALSE)) {
        if (!exists("mc_mat_sum", envir = env, inherits = FALSE)) {
            assign("mc_mat_sum", unname(Matrix::colSums(get_mc_data(dataset, "mc_mat", atlas = atlas))), envir = env)
        }
        mc_sum <- env$mc_mat_sum
    } else {
        mc_sum <- get_mc_data(dataset, "mc_sum", atlas = atlas)
    }
    names(mc_sum) <- dataset_metacell_names(dataset, atlas = atlas)

    return(mc_sum)
}

get_gene_qc <- function(dataset) {
    gene_qc <- get_mc_data(dataset, "gene_qc")
    if (is.null(gene_qc)) {
        gene_qc <- get_mc_data(dataset, "gene_inner_fold")
    }

    return(gene_qc)
}
