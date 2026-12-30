#' calculate the top k marker genes for each metacell
#'
#' @param mc_egc egc matrix (normalized metacell counts per gene)
#' @param minimal_max_log_fraction take only genes with at least one value
#' (in log fraction units - normalized egc) above this threshold
#' @param minimal_relative_log_fraction take only genes with relative
#' log fraction (mc_fp) above this this value
#' @param use_abs take top k that are both enriched and anti-enriched
#'
#' @useDynLib MCView, .registration = TRUE
#' @noRd
calc_marker_genes <- function(mc_egc,
                              genes_per_metacell = 2,
                              minimal_max_log_fraction = -13,
                              minimal_relative_log_fraction = 2,
                              fold_change_reg = 0.1,
                              use_abs = TRUE) {
    if (nrow(mc_egc) == 0) {
        cli_abort("No genes with at least one value above the {.field minimal_max_log_fraction} threshold ({.val {.value minimal_max_log_fraction}})")
    }

    # The same values in one compiled pass over the genes (in parallel with OpenMP), with the same skip of the genes
    # far below minimal_max_log_fraction as below. NULL when the egc has a missing, infinite or negative value.
    if (is.matrix(mc_egc) && is.double(mc_egc) && ncol(mc_egc) > 0 && isTRUE(genes_per_metacell >= 1)) {
        top <- .Call(
            top_marker_folds, mc_egc, genes_per_metacell, 1e-5, 2^(minimal_max_log_fraction - 1e-3),
            minimal_max_log_fraction, minimal_relative_log_fraction, fold_change_reg, use_abs
        )
        if (!is.null(top)) {
            return(top_folds_tibble(
                top,
                head_rows = list(top$head),
                n_rows = length(top$rows),
                gene_names = rownames(mc_egc)[top$rows],
                n_cols = ncol(mc_egc),
                metacells = colnames(mc_egc),
                has_gene_names = !is.null(rownames(mc_egc)),
                genes_per_metacell = genes_per_metacell,
                minimal_relative_log_fraction = minimal_relative_log_fraction
            ))
        }
    }

    # A gene is used when its largest log2(egc + 1e-5) is at least minimal_max_log_fraction. Skip the genes far
    # below that before taking logs (the margin covers the rounding of log2), and test the others exactly: the log,
    # the median and the fold of a gene depend only on its own row. Genes with a missing value stay, as before
    # (as rows of NAs).
    row_max <- matrixStats::rowMaxs(mc_egc)
    candidates <- which(is.na(row_max) | row_max + 1e-5 >= 2^(minimal_max_log_fraction - 1e-3))

    # by blocks of genes, so that the logs and folds of all the genes are never in memory at once
    blocks <- split(candidates, ceiling(seq_along(candidates) / marker_block_size(ncol(mc_egc))))
    select_top_folds_by_blocks(
        length(blocks),
        function(i) {
            mc_lfp <- log2(mc_egc[blocks[[i]], , drop = FALSE] + 1e-5)
            interesting <- matrixStats::rowMaxs(mc_lfp) >= minimal_max_log_fraction
            mc_lfp <- mc_lfp - matrixStats::rowMedians(mc_lfp, na.rm = TRUE)
            mc_lfp[interesting, , drop = FALSE] + fold_change_reg
        },
        n_cols = ncol(mc_egc),
        metacells = colnames(mc_egc),
        has_gene_names = !is.null(rownames(mc_egc)),
        genes_per_metacell = genes_per_metacell,
        minimal_relative_log_fraction = minimal_relative_log_fraction,
        use_abs = use_abs
    )
}

# get_mc_egc(dataset, metacells = metacells) without genes that calc_marker_genes would skip anyway (their largest
# egc is below 2^minimal_max_log_fraction), so it returns the same markers without a dense copy of all the genes:
# the egc of a gene is at most its largest count over the smallest total of the metacells.
get_marker_candidates_egc <- function(dataset, metacells, minimal_max_log_fraction = -13) {
    mc_mat <- get_mc_data(dataset, "mc_mat")
    cols <- which(colnames(mc_mat) %in% metacells)
    if (length(cols) == 0 || is.null(rownames(mc_mat)) || anyDuplicated(rownames(mc_mat)) > 0) {
        return(get_mc_egc(dataset, metacells = metacells))
    }
    # a matrix of doubles takes two compiled passes over the counts (in parallel with OpenMP), without get_mc_egc's
    # copies of the counts
    compiled <- is.matrix(mc_mat) && is.double(mc_mat)
    max_count <- if (compiled) .Call(row_maxs_at, mc_mat, cols) else matrixStats::rowMaxs(mc_mat, cols = cols)
    mc_sum <- get_mc_sum(dataset)
    min_sum <- min(mc_sum[cols])
    rows <- which(is.na(max_count) | is.na(min_sum) | max_count / min_sum + 1e-5 >= 2^(minimal_max_log_fraction - 1e-3))
    genes <- rownames(mc_mat)[rows]

    # get_mc_egc's metacells and sums; names it can't subset by, or sums that don't match the metacells, take get_mc_egc
    egc_metacells <- intersect(metacells, colnames(mc_mat))
    sums <- as.double(unname(mc_sum[intersect(metacells, names(mc_sum))]))
    names_ok <- !anyNA(c(genes, egc_metacells)) && all(nzchar(c(genes, egc_metacells)))
    if (!compiled || !names_ok || length(sums) != length(egc_metacells)) {
        return(get_mc_egc(dataset, genes = genes, metacells = metacells))
    }
    egc_cols <- match(egc_metacells, colnames(mc_mat))
    egc <- .Call(egc_at, mc_mat, rows, egc_cols, sums)
    dn <- dimnames(mc_mat)
    dn[[1]] <- dn[[1]][rows]
    dn[[2]] <- dn[[2]][egc_cols]
    dimnames(egc) <- dn
    egc
}

# The top genes_per_metacell genes of each metacell by fold (by absolute fold when use_abs) among the folds of at
# least minimal_relative_log_fraction (after adding fold_change_reg). A metacell with fewer such genes gets the
# first genes (in the order of the rows) that are below the threshold, with an NA fold, to make up
# genes_per_metacell, and if the matrix has fewer than genes_per_metacell rows, NA genes.
select_top_fold_genes_per_metacell <- function(fold_matrix, genes_per_metacell = 2, minimal_relative_log_fraction = 2, fold_change_reg = 0.1, use_abs = TRUE) {
    blocks <- split(seq_len(nrow(fold_matrix)), ceiling(seq_len(nrow(fold_matrix)) / marker_block_size(ncol(fold_matrix))))
    select_top_folds_by_blocks(
        length(blocks),
        function(i) as.matrix(fold_matrix[blocks[[i]], , drop = FALSE]) + fold_change_reg, # folds can be sparse
        n_cols = ncol(fold_matrix),
        metacells = colnames(fold_matrix),
        has_gene_names = !is.null(rownames(fold_matrix)),
        genes_per_metacell = genes_per_metacell,
        minimal_relative_log_fraction = minimal_relative_log_fraction,
        use_abs = use_abs
    )
}

# number of rows of a block of a matrix with n_cols columns (~64MB of doubles)
marker_block_size <- function(n_cols) {
    max(1, floor(2^23 / max(1, n_cols)))
}

# select_top_fold_genes_per_metacell on the matrix made of the blocks of rows get_block(1), ..., get_block(n_blocks)
# (folds with fold_change_reg added), without the matrix: keep the top genes of each metacell among the folds above
# the threshold (one radix order per block, instead of an order of every column) and the first rows (to make up the
# metacells with fewer genes above the threshold). The rows, ties and NAs as order(-abs(fold)) per column puts them.
select_top_folds_by_blocks <- function(n_blocks, get_block, n_cols, metacells, has_gene_names, genes_per_metacell, minimal_relative_log_fraction, use_abs) {
    k <- genes_per_metacell
    n_rows <- 0L
    gene_names <- list()
    head_rows <- list() # the first k rows of the matrix
    n_head <- 0L
    top <- list(row = integer(0), col = integer(0), fp = numeric(0))

    for (i in seq_len(n_blocks)) {
        block <- get_block(i)
        gene_names[[i]] <- rownames(block)
        if (n_head < k && nrow(block) > 0) {
            head_rows[[i]] <- block[seq_len(min(nrow(block), k - n_head)), , drop = FALSE]
            n_head <- n_head + nrow(head_rows[[i]])
        }
        above <- which(block >= minimal_relative_log_fraction)
        if (length(above) > max(2 * k * ncol(block), length(block) / 4) && nrow(block) > k) {
            # most folds above the threshold (e.g. all of them, in atlas projections): drop those with at least k
            # better ones in their column of the block before ordering, by the k-th best key of each column (ties
            # are kept)
            key <- if (use_abs) -abs(block) else -block
            key[!(block >= minimal_relative_log_fraction) | is.na(block)] <- Inf
            kth <- matrixStats::colOrderStats(key, which = k, useNames = FALSE)
            above <- above[key[above] <= kth[(above - 1) %/% nrow(block) + 1]]
            rm(key)
        }
        if (length(above) > 0) {
            top <- top_folds_per_column(
                row = c(top$row, n_rows + as.integer((above - 1) %% nrow(block)) + 1L),
                col = c(top$col, as.integer((above - 1) %/% nrow(block)) + 1L),
                fp = c(top$fp, block[above]),
                k = k,
                use_abs = use_abs
            )
        }
        n_rows <- n_rows + nrow(block)
        rm(block)
    }

    top_folds_tibble(top, head_rows, n_rows, gene_names, n_cols, metacells, has_gene_names, genes_per_metacell, minimal_relative_log_fraction)
}

# The tibble of select_top_folds_by_blocks from the top folds of each metacell (top: row, col and fp, ordered by
# column and rank), the first genes_per_metacell rows of the fold matrix (head_rows: a list of matrices to rbind), its
# number of rows and its gene names (gene_names: a list of vectors to concatenate)
top_folds_tibble <- function(top, head_rows, n_rows, gene_names, n_cols, metacells, has_gene_names, genes_per_metacell, minimal_relative_log_fraction) {
    k <- genes_per_metacell
    if (n_rows == 0) {
        cli_abort("No genes with at least one value above the {.field minimal_relative_log_fraction} threshold ({.val {.value minimal_relative_log_fraction}})")
    }

    # the top genes of each metacell, by rank
    top_ind <- matrix(NA_integer_, nrow = k, ncol = n_cols)
    top_fp <- matrix(NA_real_, nrow = k, ncol = n_cols)
    rank <- seq_along(top$col) - match(top$col, top$col) + 1L # top is ordered by column and rank
    top_ind[cbind(rank, top$col)] <- top$row
    top_fp[cbind(rank, top$col)] <- top$fp

    # metacells with fewer than k genes above the threshold: the first rows below it (order() puts the NAs last, in
    # the order of the rows), with their fold if it was NA or NaN and NA otherwise
    n_top <- tabulate(top$col, nbins = n_cols)
    if (any(n_top < k)) {
        head_rows <- do.call(rbind, head_rows)
        below <- which(!(head_rows >= minimal_relative_log_fraction) | is.na(head_rows))
        below_col <- as.integer((below - 1) %/% nrow(head_rows)) + 1L
        slot <- n_top[below_col] + seq_along(below) - match(below_col, below_col) + 1L
        keep <- slot <= k
        below_fp <- head_rows[below[keep]]
        below_fp[!is.na(below_fp)] <- NA_real_
        top_ind[cbind(slot[keep], below_col[keep])] <- as.integer((below[keep] - 1) %% nrow(head_rows)) + 1L
        top_fp[cbind(slot[keep], below_col[keep])] <- below_fp
    }

    genes <- NULL
    if (has_gene_names) {
        genes <- unlist(gene_names, use.names = FALSE)[top_ind]
    }
    mc_top_genes <- tibble(
        metacell = rep(metacells, each = genes_per_metacell),
        gene = genes,
        rank = rep(seq_len(genes_per_metacell), n_cols),
        fp = stats::setNames(as.vector(top_fp), genes)
    ) %>%
        arrange(metacell, rank)

    return(mc_top_genes)
}

# The entries (row, col, fp) of the top k rows of each column by -abs(fp) (or -fp), ties by row, ordered by column
# and rank
top_folds_per_column <- function(row, col, fp, k, use_abs) {
    key <- if (use_abs) -abs(fp) else -fp
    ord <- order(col, key, row, method = "radix")
    col <- col[ord]
    in_top <- seq_along(ord) - match(col, col) + 1L <= k
    keep <- ord[in_top]
    list(row = row[keep], col = col[in_top], fp = fp[keep])
}

choose_markers <- function(marker_genes, max_markers, dataset = NULL) {
    if (has_name(marker_genes, "metacell")) {
        n_metacells <- length(unique(marker_genes$metacell))
        genes_per_metacell <- min(10, max(1, round(max_markers / n_metacells)))

        # the first genes_per_metacell rows of each metacell, the metacells in the order of group_by() (C locale),
        # as group_by(metacell) %>% slice(1:genes_per_metacell) takes them, which is ~50x slower
        ord <- order(marker_genes$metacell, method = "radix")
        metacells <- marker_genes$metacell[ord]
        row_in_metacell <- seq_along(ord) - match(metacells, metacells) + 1L
        markers <- unique(marker_genes$gene[ord[row_in_metacell <= genes_per_metacell]])
    } else {
        markers <- unique(marker_genes$gene)
    }

    # make sure we do not have more than max markers
    if (length(markers) > max_markers) {
        markers <- markers[1:max_markers]
    } else if (length(markers) < max_markers) {
        more_genes <- marker_genes %>%
            filter(!(gene %in% markers)) %>%
            arrange(desc(fp)) %>%
            slice(1:(max_markers - length(markers))) %>%
            pull(gene) %>%
            unique()
        markers <- c(markers, more_genes)
    }

    markers <- sort(unique(markers))

    return(markers)
}

filter_markers_mat <- function(gene_folds) {
    good_marks <- unique(as.vector(unlist(
        apply(
            gene_folds,
            2,
            function(x) {
                names(head(sort(-x[x > 0.5]), n = 10))
            }
        )
    )))

    if (is.null(good_marks) | length(good_marks) < 4) {
        good_marks <- rownames(gene_folds)
    }

    return(gene_folds[good_marks, , drop = FALSE])
}

get_top_marks <- function(feat, notify_var_genes = TRUE) {
    feat <- feat[, !is.nan(colSums(feat)), drop = FALSE] # metacells without UMIs have no folds
    g_ncover <- apply(feat > 1, 1, sum)
    main_mark <- names(g_ncover)[which.max(g_ncover)]
    f <- feat[main_mark, , drop = FALSE] < 0.25
    if (sum(f) > 0.2 * ncol(feat)) {
        g_score <- apply(feat[, f, drop = FALSE] > 1, 1, sum)
    } else {
        g_score <- -apply(feat, 1, cor, feat[main_mark, ])
    }
    second_mark <- names(g_score)[which.max(g_score)]
    if (notify_var_genes) {
        cli_alert_info("Ordering metacells based on {.file {main_mark}} vs {.file {second_mark}}")
    }

    return(c(main_mark, second_mark))
}

#' Cluster the metacells, and order the branches of the clustering by 2 genes (see get_top_marks)
#'
#' @noRd
#' @return named vector with metacell order
order_mc_by_most_var_genes <- function(gene_folds, marks = NULL, filter_markers = FALSE, force_cell_type = FALSE, metacell_types = NULL, order_each_cell_type = FALSE, epsilon = 0, notify_var_genes = FALSE, log_transform = TRUE, cached_dist = NULL, secondary_order = NULL, precomputed_clusterings = NULL, clusterings_dir = NULL, on_clustered = NULL) {
    if (filter_markers) {
        gene_folds <- filter_markers_mat(gene_folds)
    }

    if (log_transform) {
        feat <- log2(gene_folds + epsilon)
    } else {
        feat <- gene_folds
    }


    if (is.null(marks)) {
        marks <- get_top_marks(feat, notify_var_genes = notify_var_genes)
        main_mark <- marks[1]
        second_mark <- marks[2]
    } else {
        main_mark <- marks[1]
        second_mark <- marks[2]
    }

    if (ncol(feat) == 1) {
        return(1)
    }

    zero_mcs <- is.nan(colSums(feat)) | colSums(abs(feat) > 0, na.rm = TRUE) < 2
    if (ncol(feat) - sum(zero_mcs) < 2) { # nothing to cluster: keep the order of the metacells
        zero_mcs[] <- TRUE
    }
    if (any(zero_mcs)) {
        feat_all <- feat
        feat <- feat_all[, !zero_mcs, drop = FALSE]
        feat_zero <- feat_all[, zero_mcs, drop = FALSE]
    }

    # The key of the clustering in the app cache and in the clusterings stored with the dataset (calc_default_clusterings).
    # The app can run on another machine than the one that stored them, so the key must not depend on the versions of
    # R and rlang (rlang::hash() changed in rlang 1.3.0), the math library or the locale: it is a hash of the serialized
    # features without the header (which has the R version), taken before the log and with the genes in a fixed order
    # (choose_markers sorts them by the locale).
    # Stored and shared clusterings are looked up by this key, so:
    # - bump the "cluster_metacells" tag (e.g. to "cluster_metacells_v2") when the clustering method changes,
    #   or the apps will keep using clusterings made by the old method.
    # - keep serialize(version = 2) and dropping its 14-byte header (the format, the serialization version, the
    #   version of R that wrote it and the minimal version that reads it), the only part that depends on the R
    #   version. Version 3 adds the native encoding to the header. Changing either changes every key, which
    #   invalidates all the stored and shared clusterings.
    if (ncol(feat) > 0) {
        key <- list("cluster_metacells", gene_folds[order(rownames(gene_folds), method = "radix"), , drop = FALSE], epsilon, log_transform, !is.null(cached_dist))
        key <- qs2::xxhash_raw(serialize(key, NULL, xdr = FALSE, version = 2)[-(1:14)])
        hc <- cluster_metacells(feat, key, cached_dist, precomputed_clusterings, clusterings_dir, on_clustered)
        ord <- reorder_clustering(hc, feat, main_mark, second_mark, key)
    } else {
        ord <- integer(0)
    }

    # after the clustering, which can stop here to continue in the background
    if (notify_var_genes && !is_new_look()) {
        # (one at a time: an update can order the metacells more than once)
        showNotification(glue("Ordering metacells based on {main_mark} vs {second_mark}"), id = "ordering_metacells")
    }

    if (any(zero_mcs)) {
        mc_order <- c(colnames(feat)[ord], colnames(feat_zero))
        feat <- feat_all
        # positions in the full matrix: the caller orders all the metacells by them
        ord <- match(mc_order, colnames(feat))
    } else {
        mc_order <- colnames(feat)[ord]
    }


    if (force_cell_type) {
        ord_df <- tibble(metacell = colnames(feat)) %>%
            mutate(orig_ord = seq_len(n())) %>%
            left_join(
                tibble(metacell = mc_order) %>% mutate(glob_ord = seq_len(n())),
                by = "metacell"
            ) %>%
            left_join(
                metacell_types %>% select(metacell, cell_type),
                by = "metacell"
            )

        ord_inside_cell_type <- function(x) {
            if (nrow(x) == 1) {
                ct_ord <- 1
            } else {
                ct_ord <- suppressWarnings(order_mc_by_most_var_genes(gene_folds[, x$metacell, drop = FALSE], epsilon = epsilon, log_transform = log_transform, notify_var_genes = FALSE))
                ct_ord <- order(ct_ord) # the position of each metacell, not the metacell at each position
            }

            tibble(
                metacell = x$metacell,
                orig_ord = x$orig_ord,
                glob_ord = x$glob_ord,
                ct_ord = ct_ord,
                rand = x$rand
            )
        }

        # sample a random small number for each cell type and left_join it to ord_df
        ord_df <- ord_df %>% left_join(ord_df %>%
            distinct(cell_type) %>%
            mutate(rand = runif(n(), 0, 1e-5)), by = "cell_type")
        if (order_each_cell_type) {
            ord <- ord_df %>%
                group_by(cell_type) %>%
                do(ord_inside_cell_type(.)) %>%
                mutate(glob_ord = mean(glob_ord) + rand) %>%
                ungroup() %>%
                arrange(glob_ord, ct_ord) %>%
                pull(orig_ord)
        } else { # only order according to the global markers
            ord <- ord_df %>%
                mutate(orig_ord = 1:n()) %>%
                group_by(cell_type) %>%
                mutate(ct_ord = mean(glob_ord) + rand) %>%
                ungroup()
            if (!is.null(secondary_order)) {
                ord <- ord %>%
                    left_join(tibble(metacell = secondary_order, sec_ord = seq_along(secondary_order)), by = "metacell") %>%
                    arrange(ct_ord, sec_ord) %>%
                    pull(orig_ord)
            } else {
                ord <- ord %>%
                    arrange(ct_ord, glob_ord) %>%
                    pull(orig_ord)
            }
        }
    }

    return(ord)
}

# The clustering is the slow part of the heatmaps and depends only on the features, while the
# heatmap is recomputed on every zoom / annotation / ordering change. Keep it in the app cache
# (shared by all sessions) when running inside shiny.
# key: identifies the features (see order_mc_by_most_var_genes).
# cached_dist: NULL, or a function returning the distances between the metacells to cluster by instead of the
# features. It is called only when the clustering is neither cached nor stored, since reading them is slow.
# precomputed_clusterings: clusterings stored with the dataset (calc_default_clusterings), by key.
# clusterings_dir: NULL, or the directory where the app keeps the clusterings it computes (see stored_clustering).
# on_clustered: NULL, or a function for clustering many metacells in a background process: a clustering that has to be
# computed then stops with a "clustering_running" condition, and on_clustered is called when it is time to try again
# (see cluster_in_background).
cluster_metacells <- function(feat, key, cached_dist = NULL, precomputed_clusterings = NULL, clusterings_dir = NULL, on_clustered = NULL) {
    cache <- shiny::getShinyOption("cache")
    if (!is.null(cache)) {
        hc <- cache$get(key)
        if (!cachem::is.key_missing(hc)) {
            return(hc)
        }
    }

    if (!is.null(precomputed_clusterings[[key]])) {
        return(precomputed_clusterings[[key]])
    }

    # Clusterings shared by all the apps that set MCVIEW_CLUSTERING_CACHE_DIR (e.g. on a server), across processes
    # and restarts, for projects that don't store their own (the key identifies the features, not the project).
    shared <- NULL
    if (nzchar(Sys.getenv("MCVIEW_CLUSTERING_CACHE_DIR"))) {
        shared <- tryCatch(cachem::cache_disk(Sys.getenv("MCVIEW_CLUSTERING_CACHE_DIR"), max_size = 10 * 1024^3), error = function(e) NULL)
        hc <- tryCatch(shared$get(key), error = function(e) cachem::key_missing())
        if (!cachem::is.key_missing(hc)) {
            if (!is.null(cache)) {
                cache$set(key, hc)
            }
            return(hc)
        }
    }

    if (!is.null(clusterings_dir)) {
        hc <- stored_clustering(clusterings_dir, key, ncol(feat))
        if (!is.null(hc)) {
            if (!is.null(cache)) {
                cache$set(key, hc)
            }
            return(hc)
        }
    }

    keep <- function(hc) {
        if (!is.null(cache)) {
            cache$set(key, hc)
        }
        if (!is.null(shared)) {
            try(shared$set(key, hc), silent = TRUE)
        }
        if (!is.null(clusterings_dir)) {
            store_clustering(hc, clusterings_dir, key)
        }
    }

    if (!is.null(on_clustered) && !is.null(cache) && ncol(feat) >= background_clustering_min_metacells) {
        # returns only when the clustering should be computed here
        cluster_in_background(feat, key, cached_dist, on_clustered, function(hc) {
            keep(hc)
            !cachem::is.key_missing(cache$get(key))
        })
    }

    hc <- compute_clustering(feat, cached_dist)
    keep(hc)
    return(hc)
}

compute_clustering <- function(feat, cached_dist = NULL) {
    if (!is.null(cached_dist)) {
        fastcluster::hclust(subset_dist(cached_dist(), colnames(feat)), method = "ward.D2")
    } else {
        fastcluster::hclust(cor_dist(feat), method = "ward.D2")
    }
}

# Below this number of metacells the clustering takes less than starting an R process (~1 s: with 4 threads, 0.3 s for
# 5K metacells, 0.8 s for 8K, 1.3 s for 10K and 5.5 s for 25K), so it is computed in place.
background_clustering_min_metacells <- 8000

# Each one takes 8 * n^2 bytes at its peak (5 GB for 25K metacells)
max_background_clusterings <- 2

# running: the background clusterings by key. waiting: the functions to call when any of them ends.
# failed: why a background clustering has no result ("killed" or "failed"), by key, until it is asked for again.
clustering_jobs <- new.env(parent = emptyenv())
clustering_jobs$running <- list()
clustering_jobs$waiting <- list()
clustering_jobs$failed <- list()

# Compute a clustering in another R process, so that the sessions of the app keep responding, and stop with a
# condition of class "clustering_running" (a silent error, like req(FALSE, cancelOutput = "progress")). When a background
# clustering ends, its result is kept (keep: a function that returns whether it can be found again), and all the
# functions that wait (on_clustered) are called once: they should ask for their matrix again, which finds the clustering,
# waits for one that still runs (sessions that need the same one share it), or starts one that waited for its turn.
# A clustering that nobody needs anymore is therefore not started, and one that nobody waits for is kept for the next time.
# It is a new process and not a forked one, since a multithreaded BLAS can hang after a fork (MKL with GNU OpenMP does),
# and since it works on all the platforms.
# Returns when the clustering should be computed in place: without a way to start a process, or after it failed.
cluster_in_background <- function(feat, key, cached_dist, on_clustered, keep) {
    failed <- clustering_jobs$failed[[key]]
    clustering_jobs$failed[[key]] <- NULL
    dist_file <- attr(cached_dist, "file")
    if (identical(failed, "killed")) {
        # probably by the system, out of memory: computing it here could stop the app
        # (a validate() message, which observers ignore)
        stop(structure(
            class = c("clustering_killed", "validation", "shiny.silent.error", "error", "condition"),
            list(message = "The clustering of the metacells was stopped, probably because the server is out of memory. Please try \"Update Heatmap\" later.", call = NULL)
        ))
    }
    if (!is.null(failed) || (!is.null(cached_dist) && is.null(dist_file))) {
        return(invisible())
    }

    if (is.null(clustering_jobs$running[[key]]) && length(clustering_jobs$running) < max_background_clusterings) {
        job <- tryCatch(start_clustering(feat, dist_file), error = function(e) {
            cli_alert_warning("Can't cluster in a background process: {conditionMessage(e)}")
            NULL
        })
        if (is.null(job)) {
            return(invisible())
        }
        clustering_jobs$running[[key]] <- job
        watch_clustering(job, key, keep)
    }

    if (!any(purrr::map_lgl(clustering_jobs$waiting, identical, on_clustered))) {
        clustering_jobs$waiting <- c(clustering_jobs$waiting, on_clustered)
    }
    stop(structure(
        class = c("clustering_running", "shiny.output.progress", "shiny.silent.error", "error", "condition"),
        list(message = "", call = NULL, n_metacells = ncol(feat))
    ))
}

# Start an R process that writes the clustering of feat (see compute_clustering) to a file, or the message of its error.
# The file is created when it starts, so an empty file means that the process was killed. It gets the functions it
# needs in the file of its input, since it can't load MCView when the app was loaded from its sources.
# processx is one of the dependencies of pkgload.
start_clustering <- function(feat, dist_file = NULL) {
    dir <- tempfile("clustering-")
    dir.create(dir)
    env <- new.env(parent = globalenv())
    for (name in c("compute_clustering", "cor_dist", "tgs_dist_method", "subset_dist")) {
        assign(name, `environment<-`(get(name), env), envir = env)
    }
    run <- function(job, output) {
        file.create(output)
        res <- tryCatch(
            {
                .libPaths(job$lib_paths)
                library(tgstat)
                options(job$options)
                cached_dist <- if (!is.null(job$dist_file)) {
                    function() if (grepl("\\.qs2$", job$dist_file)) qs2::qs_read(job$dist_file, nthreads = 8) else qs::qread(job$dist_file, nthreads = 4)
                }
                compute_clustering(job$feat, cached_dist)
            },
            error = conditionMessage
        )
        saveRDS(res, output)
    }
    environment(run) <- env
    job <- list(feat = feat, dist_file = dist_file, run = run, lib_paths = .libPaths(), options = options()[startsWith(names(options()), "tgs_")])
    input <- fs::path(dir, "input.rds")
    output <- fs::path(dir, "output.rds")
    log <- fs::path(dir, "log")
    tryCatch(
        {
            saveRDS(job, input, compress = FALSE)
            process <- processx::process$new(
                fs::path(R.home("bin"), "Rscript"),
                c("--no-init-file", "-e", "a <- commandArgs(TRUE); job <- readRDS(a[1]); job$run(job, a[2])", input, output),
                stdout = NULL, stderr = log
            )
        },
        error = function(e) {
            unlink(dir, recursive = TRUE)
            stop(e)
        }
    )
    # ~20 times what it takes, in case that it hangs
    list(process = process, dir = dir, output = output, log = log, timeout = Sys.time() + 120 * max(1, (ncol(feat) / 25000)^2))
}

# Check on a background clustering until it ends, whether or not the session that started it is still there
watch_clustering <- function(job, key, keep) {
    observer <- shiny::observe(domain = NULL, {
        timed_out <- FALSE
        if (job$process$is_alive()) {
            if (Sys.time() < job$timeout) {
                shiny::invalidateLater(100, session = NULL)
                return()
            }
            timed_out <- TRUE
            job$process$kill_tree()
        }
        observer$destroy()
        res <- tryCatch(suppressWarnings(readRDS(job$output)), error = function(e) NULL)
        if (!inherits(res, "hclust") || !isTRUE(tryCatch(keep(res), error = function(e) FALSE))) {
            killed <- is.null(res) && !timed_out && file.exists(job$output)
            clustering_jobs$failed[[key]] <- if (killed) "killed" else "failed"
            reason <- if (is.character(res)) res else tryCatch(paste(utils::tail(suppressWarnings(readLines(job$log)), 5), collapse = " "), error = function(e) "")
            cli_alert_warning("A clustering in a background process {if (timed_out) 'timed out' else if (killed) 'was killed' else 'failed'}. {reason}")
        }
        unlink(job$dir, recursive = TRUE)
        clustering_jobs$running[[key]] <- NULL
        waiting <- clustering_jobs$waiting
        clustering_jobs$waiting <- list()
        for (on_clustered in waiting) {
            try(on_clustered(), silent = TRUE)
        }
    })
}

# An app cache that doesn't keep the heatmaps that wait for a clustering (or whose clustering was killed): bindCache()
# keeps also the errors of what it caches, and would return this one after the clustering is done.
without_running_clusterings <- function(cache) {
    set <- cache$set
    cache$set <- function(key, value) {
        if (is.list(value) && inherits(value$value, c("clustering_running", "clustering_killed"))) {
            return(invisible(TRUE))
        }
        set(key, value)
    }
    cache
}

# A running app keeps the last clusterings it computed (seconds for 25K metacells) in the dataset's directory, when it
# is writable, for its next processes: a hidden file per clustering, ~0.5 MB for 25K metacells. Files and not a
# directory: the owner of the project can remove files of the user that runs the app.
clustering_file_name <- function(key) {
    paste0(".clustering-", key, ".qs2")
}

stored_clustering <- function(dir, key, n_metacells) {
    file <- fs::path(dir, clustering_file_name(key))
    if (!file.exists(file)) {
        return(NULL)
    }
    hc <- tryCatch(qs2::qs_read(file, validate_checksum = TRUE), error = function(e) NULL)
    if (inherits(hc, "hclust") && length(hc$order) == n_metacells) hc
}

store_clustering <- function(hc, dir, key, max_files = 20) {
    if (write_app_file(hc, dir, clustering_file_name(key))) {
        files <- list.files(dir, pattern = "^\\.clustering-.*\\.qs2$", all.files = TRUE, full.names = TRUE)
        unlink(files[order(file.mtime(files), decreasing = TRUE)][-seq_len(max_files)])
    }
}

# The leaves of the clustering hc ordered by the difference between the main and the second mark, as
# vegan::reorder.hclust orders them. That takes ~0.05 s for 5K metacells, on every recompute of the heatmap: keep it in
# the app cache next to the clustering, under a key derived from the key of the clustering (which identifies the
# features, and so the clustering) and the marks. The orders are neither stored with the dataset nor shared with
# other apps: calc_default_clusterings() keeps only the clusterings.
reorder_clustering <- function(hc, feat, main_mark, second_mark, key) {
    cache <- shiny::getShinyOption("cache")
    if (!is.null(cache)) {
        order_key <- qs2::xxhash_raw(serialize(list("reorder_clustering", key, main_mark, second_mark), NULL, xdr = FALSE, version = 2)[-(1:14)])
        ord <- cache$get(order_key)
        if (!cachem::is.key_missing(ord)) {
            return(ord)
        }
    }

    wts <- as.numeric(feat[main_mark, ] - feat[second_mark, ])
    # reorder_uwmean (src/reorder.cpp) computes reorder.hclust's order in one pass, without its recursion along the
    # tree. It returns NULL for trees deeper than 128 (a Ward clustering of 25K metacells is about 25 deep), far below
    # the depth at which reorder.hclust's recursion fails (about 4600 with R 4.4.1's defaults, never more than
    # options("expressions")), and for weights it does not take: reorder.hclust orders those as before.
    ord <- .Call(reorder_uwmean, hc$merge, wts, 128L, capabilities("long.double"))
    if (is.null(ord)) {
        reorder.hclust <- utils::getFromNamespace("reorder.hclust", "vegan")
        # reorder.hclust recurses along the tree, so a very deep tree (e.g. from many exactly tied distances) can
        # overflow the stack: keep the clustering's own order then
        ord <- tryCatch(
            reorder.hclust(hc, wts, agglo.FUN = "uwmean")$order,
            error = function(e) hc$order
        )
    }

    if (!is.null(cache)) {
        cache$set(order_key, ord)
    }
    return(ord)
}

# Cluster the metacells of the default view of each heatmap tab whose data exist, since clustering is the slowest
# part of their first render. The result is keyed like the app cache (order_mc_by_most_var_genes), so the app uses
# a clustering only when the heatmap features are unchanged (e.g. not after editing gene modules).
# Reads the dataset from cache_dir as the app does, and returns the clusterings by key.
calc_default_clusterings <- function(dataset, cache_dir) {
    # the heatmap code reads the data through the global mc_data, and stores the clusterings in the shiny cache
    prev_mc_data <- get0("mc_data", envir = globalenv())
    assign("mc_data", list(), envir = globalenv())
    prev_cache <- shiny::getShinyOption("cache")
    cache <- cachem::cache_mem(max_size = Inf)
    shiny::shinyOptions(cache = cache)
    on.exit({
        shiny::shinyOptions(cache = prev_cache)
        if (is.null(prev_mc_data)) {
            rm("mc_data", envir = globalenv())
        } else {
            assign("mc_data", prev_mc_data, envir = globalenv())
        }
    })

    load_all_mc_data(dataset, cache_dir)
    if (has_mc_data(dataset, "default_clusterings")) { # recompute them
        rm("default_clusterings", envir = mc_data[[dataset]])
    }

    # the inputs each tab starts with (see app_server, heatmap_reactives, mod_gene_modules and mod_outliers)
    metacell_types <- get_metacell_types_data(dataset)
    cell_type_colors <- get_cell_type_data(dataset)
    gene_modules <- get_mc_data(dataset, "gene_modules")
    if (!is.null(gene_modules)) {
        gene_modules <- gene_modules %>%
            filter(gene %in% gene_names(dataset)) %>%
            mutate(gene = as.character(gene), module = factor(module))
    }

    # the data each heatmap needs (without marker_genes the Markers tab computes and saves them, which we leave to the app)
    needs <- c("Markers" = "marker_genes", "Gene modules" = "gene_modules", "Inner" = "inner_fold_mat", "Stdev" = "inner_stdev_mat", "Proj" = "projected_fold", "Outliers" = "deviant_fold_mat")
    for (mode in names(needs)[purrr::map_lgl(needs, ~ has_mc_data(dataset, .x))]) {
        tryCatch(
            {
                mode_metacell_types <- metacell_types
                if (mode == "Outliers") {
                    mode_metacell_types <- get_mc_data(dataset, "outliers_metadata") %>%
                        select(cell_id, metacell = most_similar) %>%
                        mutate(metacell = as.character(metacell)) %>%
                        left_join(metacell_types, by = "metacell") %>%
                        mutate(most_similar_metacell = metacell) %>%
                        select(-metacell) %>%
                        rename(metacell = cell_id)
                }
                cell_types <- cell_type_colors %>%
                    filter(cell_type %in% mode_metacell_types$cell_type) %>%
                    pull(cell_type)
                if (mode == "Gene modules") {
                    modules <- levels(gene_modules$module)
                    markers <- modules[modules %in% gene_modules$module]
                } else {
                    markers <- choose_markers(get_marker_genes(dataset, mode = mode), 100, dataset = dataset)
                }
                cli_alert_info("Clustering the metacells of the {.field {mode}} heatmap")
                get_marker_matrix(dataset, markers, cell_types, mode_metacell_types, cell_type_colors, gene_modules, mode = mode)
            },
            error = function(e) {
                cli_alert_warning("Could not cluster the {.field {mode}} heatmap (the app will cluster it on first use): {conditionMessage(e)}")
            }
        )
    }

    keys <- cache$keys()
    # only the clusterings: the cache also has the orders of their leaves (reorder_clustering)
    clusterings <- stats::setNames(lapply(keys, cache$get), keys)
    return(clusterings[purrr::map_lgl(clusterings, ~ inherits(.x, "hclust"))])
}

#' Store the clusterings of the default heatmaps
#'
#' Cluster the metacells of the heatmap that each heatmap tab (Markers, Gene modules, Inner-fold, Stdev-fold,
#' Projected-fold and Outliers) starts with, and store the clusterings in the project, so that the app doesn't
#' cluster them the first time a tab is opened, which takes minutes for large datasets.
#' \code{import_dataset} already does this. Use this function for projects imported with an older version of
#' MCView, or after changing the gene modules with \code{update_gene_modules}.
#'
#' A running app also keeps the last clusterings that it computed in the project, when it can write there, for the
#' next time it starts.
#'
#' Under the hood - MCView writes a file named "default_clusterings.qs2" under \code{project/cache/dataset}, and
#' skips datasets whose directory is a symlink to outside the project.
#' When that directory isn't writable and the environment variable \code{MCVIEW_CLUSTERING_CACHE_DIR} is set, the
#' clusterings are stored in that directory instead. Apps that set the variable (e.g. all the apps of a shiny
#' server) also store there every clustering they compute and look for clusterings there, so each clustering is
#' computed once per server rather than once per app process. (\code{MCVIEW_SHINY_CACHE_DIR} keeps the apps' plots and
#' tables across restarts in the same way, see \code{\link{run_app}}.)
#'
#' @param project path to the project directory
#' @param overwrite recompute the clusterings of datasets that already have them
#'
#' @examples
#' \dontrun{
#' update_default_clusterings("PBMC")
#' }
#'
#' @export
update_default_clusterings <- function(project, overwrite = FALSE) {
    project <- init_project_dir(project)
    cache_dir <- project_cache_dir(project)
    project_real <- fs::path_real(project)
    for (dataset in dataset_ls(project)) {
        dataset_dir <- fs::path(cache_dir, dataset)
        # a dataset linked from another project: that project may be served by an older MCView
        dataset_real <- fs::path_real(dataset_dir)
        if (!fs::path_has_parent(dataset_real, project_real)) {
            cli_alert_info("{.field {dataset}} is a symlink to {.file {dataset_real}}, outside the project, skipping it (update that project instead)")
            next
        }
        if (!overwrite && any(fs::file_exists(fs::path(dataset_dir, c("default_clusterings.qs2", "default_clusterings.qs"))))) {
            cli_alert_info("{.field {dataset}} already has default_clusterings, skipping it (use {.code overwrite = TRUE} to recompute them)")
            next
        }
        # a project we can't write to (e.g. another user's) can use the directory shared by the apps instead
        shared_dir <- Sys.getenv("MCVIEW_CLUSTERING_CACHE_DIR")
        writable <- file.access(dataset_dir, 2) == 0
        if (!writable && !nzchar(shared_dir)) {
            cli_alert_warning("Can't write to {.file {dataset_dir}}, skipping {.field {dataset}} (set MCVIEW_CLUSTERING_CACHE_DIR to store its clusterings in a directory shared by the apps)")
            next
        }
        cli_alert_info("Clustering the metacells of the default heatmaps of {.field {dataset}}")
        clusterings <- tryCatch(calc_default_clusterings(dataset, cache_dir), error = function(e) {
            cli_alert_warning(conditionMessage(e))
            list()
        })
        if (length(clusterings) == 0) {
            cli_alert_warning("Could not cluster any heatmap of {.field {dataset}}")
            next
        }
        if (!writable) {
            shared <- cachem::cache_disk(shared_dir, max_size = 10 * 1024^3)
            purrr::iwalk(clusterings, function(hc, key) shared$set(key, hc))
            cli_alert_success("Saved the clusterings of {length(clusterings)} heatmap{?s} of {.field {dataset}} in {.file {shared_dir}}")
            next
        }
        # write to a temporary file and rename it, so that an app that starts meanwhile doesn't read a partial file,
        # and read it back first (some file systems, e.g. FUSE mounts, drop qs2's final write)
        tmp <- tempfile(".default_clusterings.qs2-", tmpdir = dataset_dir) # hidden: MCView doesn't list it
        written <- tryCatch(
            {
                qs2::qs_save(clusterings, tmp)
                identical(qs2::qs_read(tmp, validate_checksum = TRUE), clusterings)
            },
            error = function(e) FALSE
        )
        if (!written) {
            unlink(tmp)
            cli_alert_warning("Could not write the clusterings of {.field {dataset}} to {.file {dataset_dir}}, skipping it")
            next
        }
        fs::file_move(tmp, fs::path(dataset_dir, "default_clusterings.qs2"))
        cli_alert_success("Saved the clusterings of {length(clusterings)} heatmap{?s} of {.field {dataset}}")
    }
}

# The "method" attribute tgs_dist gives its result: "euclidian" in some tgstat versions, so cor_dist copies it rather
# than assuming "euclidean".
tgs_dist_method <- function() {
    attr(tgs_dist(matrix(0, nrow = 2, ncol = 2)), "method")
}

# Same as tgs_dist(tgs_cor(feat, pairwise.complete.obs = TRUE)): the euclidean distances between the rows of
# the metacell correlation matrix, without computing it. With z the standardized columns of feat, the correlation
# matrix is t(z) %*% z, so the dot products of its rows are t(z) %*% w with w = z %*% t(z) %*% z. That costs
# n^2 * nrow(feat) instead of n^3 for n metacells.
cor_dist <- function(feat) {
    # With 1 or 2 features all the correlations are +-1, so the distances below are exactly tied and hclust builds
    # a chain thousands of merges deep. tgs_dist(tgs_cor()) gives the trees the app had before.
    if (nrow(feat) <= 2) {
        return(tgs_dist(tgs_cor(feat, pairwise.complete.obs = TRUE)))
    }
    z <- scale(feat) / sqrt(nrow(feat) - 1)
    if (!all(is.finite(z))) { # missing values or constant metacells
        return(tgs_dist(tgs_cor(feat, pairwise.complete.obs = TRUE)))
    }
    if (nrow(z) < ncol(z) && isTRUE(getOption("tgs_use.blas"))) {
        # The distance between rows i and j of the correlation matrix is |t(z) %*% (z_i - z_j)| = |M^(1/2) %*% (z_i - z_j)|
        # with M = z %*% t(z), i.e. the distance between columns i and j of y = M^(1/2) %*% z, which tgs_dist computes
        # faster than the loop below when it uses BLAS (and slower when it doesn't).
        e <- eigen(tcrossprod(z), symmetric = TRUE)
        y <- e$vectors %*% (sqrt(pmax(e$values, 0)) * crossprod(e$vectors, z))
        d <- tgs_dist(t(y))
        attributes(d) <- list(Size = ncol(z), Labels = colnames(feat), Diag = FALSE, Upper = FALSE, method = tgs_dist_method(), class = "dist")
        return(d)
    }
    w <- tcrossprod(z) %*% z
    sq <- colSums(z * w)
    # the squared distance sq_i + sq_j - 2 * z_i . w_j as a single matrix product
    z <- rbind(z, sq, 1)
    w <- rbind(-2 * w, 1, sq)
    n <- ncol(z)
    d <- numeric(n * (n - 1) / 2)
    pos <- 0
    # by blocks of columns, filling d in place
    for (js in split(seq_len(n - 1), ceiling(seq_len(n - 1) / 200))) {
        d2 <- crossprod(z[, js[1]:n, drop = FALSE], w[, js, drop = FALSE])
        # d(i, j) for i > j, in the column-major order of a dist object
        d2 <- d2[lower.tri(d2)]
        d2[d2 < 0] <- 0 # rounding errors
        d[(pos + 1):(pos + length(d2))] <- sqrt(d2)
        pos <- pos + length(d2)
    }
    attributes(d) <- list(Size = n, Labels = colnames(feat), Diag = FALSE, Upper = FALSE, method = tgs_dist_method(), class = "dist")

    return(d)
}

# Same as as.dist(as.matrix(d)[labels, labels]) without expanding d to a full n x n matrix
subset_dist <- function(d, labels) {
    idx <- match(labels, attr(d, "Labels"))
    n <- attr(d, "Size")
    if (length(idx) == n && identical(idx, seq_len(n))) {
        return(d)
    }
    k <- length(idx)
    if (k < 2 || anyNA(idx) || is.unsorted(idx, strictly = TRUE)) {
        return(as.dist(as.matrix(d)[labels, labels]))
    }
    # d(i, j) for i < j is stored at n * (i - 1) - i * (i - 1) / 2 + j - i
    i <- as.numeric(idx[-k])
    offset <- n * (i - 1) - i * (i - 1) / 2 - i
    pos <- unlist(lapply(seq_len(k - 1), function(a) offset[a] + idx[(a + 1):k]))
    structure(d[pos], Size = k, Labels = labels, Diag = FALSE, Upper = FALSE, class = "dist")
}

get_markers <- function(dataset) {
    marker_genes <- get_mc_data(dataset, "marker_genes")
    if (!is.null(marker_genes)) {
        return(marker_genes)
    }

    marker_genes <- calc_marker_genes(get_mc_egc(dataset), 20)
    # keep the markers for this process even when they can't be saved (e.g. a read-only cache dir)
    mc_data[[dataset]][["marker_genes"]] <<- marker_genes
    tryCatch(
        serialize_shiny_data(marker_genes, "marker_genes", dataset = dataset, cache_dir = cache_dir),
        error = function(e) {
            try(unlink(fs::path(cache_dir, dataset, "marker_genes.qs2")), silent = TRUE) # don't leave a partial file
            cli_alert_warning("Could not save {.field marker_genes}: {conditionMessage(e)}")
        }
    )

    return(marker_genes)
}

get_marker_matrix <- function(dataset, markers, cell_types = NULL, metacell_types = NULL, cell_type_colors = NULL, gene_modules = NULL, force_cell_type = TRUE, mode = "Markers", notify_var_genes = FALSE, metadata_order = NULL, cell_type_metadata_order = NULL, recalc = FALSE, metacells = NULL, on_clustered = NULL) {
    cached_dist <- NULL
    if (mode == "Inner") {
        mc_fp <- get_mc_data(dataset, "inner_fold_mat")
        req(mc_fp)
        mc_fp <- as.matrix(mc_fp[intersect(markers, genes_with_folds(mc_fp, markers)), , drop = FALSE])
        epsilon <- 1e-5
        log_transform <- FALSE
    } else if (mode == "Stdev") {
        mc_fp <- get_mc_data(dataset, "inner_stdev_mat")
        req(mc_fp)
        mc_fp <- as.matrix(mc_fp[intersect(markers, genes_with_folds(mc_fp, markers)), , drop = FALSE])
        epsilon <- 1e-5
        log_transform <- FALSE
    } else if (mode == "Proj") {
        mc_fp <- get_mc_data(dataset, "projected_fold")
        req(mc_fp)
        mc_fp <- as.matrix(mc_fp[intersect(markers, rownames(mc_fp)[Matrix::rowSums(mc_fp != 0) > 0]), , drop = FALSE]) # signed folds: any non-zero fold, not a non-zero sum
        epsilon <- 1e-5
        log_transform <- FALSE
    } else if (mode == "Markers") {
        if (recalc) {
            if (!is.null(cell_types)) {
                ct_metacells <- metacell_types %>%
                    filter(cell_type %in% cell_types) %>%
                    pull(metacell)
                if (!is.null(metacells)) {
                    metacells <- intersect(metacells, ct_metacells)
                } else {
                    metacells <- ct_metacells
                }
            }
            mc_fp <- get_mc_fp(dataset, markers, metacells = metacells)
        } else {
            mc_fp <- get_mc_fp(dataset, markers)
        }

        epsilon <- 0
        log_transform <- TRUE
        default_markers <- get_mc_data(dataset, "default_markers")
        if (!is.null(default_markers) && all(markers %in% default_markers) && is.null(metacells) && has_mc_data(dataset, "default_markers_dist")) {
            cached_dist <- function() get_mc_data(dataset, "default_markers_dist")
            if (!is.null(on_clustered)) { # the file, for a background process
                files <- fs::path(project_cache_dir(project), dataset, paste0("default_markers_dist.", c("qs2", "qs")))
                files <- files[file.exists(files)]
                attr(cached_dist, "file") <- if (length(files) > 0) files[1]
            }
        }
    } else if (mode == "Gene modules") {
        mc_fp <- get_mc_gene_modules_fp(dataset, markers, gene_modules)
        epsilon <- 0
        log_transform <- TRUE
    } else if (mode == "Outliers") {
        mc_fp <- get_mc_data(dataset, "deviant_fold_mat")
        req(mc_fp)
        mc_fp <- as.matrix(mc_fp[intersect(markers, genes_with_folds(mc_fp, markers)), , drop = FALSE])
        epsilon <- 1e-5
        log_transform <- FALSE
    } else {
        stop("unknown mode")
    }

    req(dim(mc_fp))
    req(nrow(mc_fp) > 0)

    if (!is.null(cell_types)) {
        mat <- filter_mat_by_cell_types(mc_fp, cell_types, metacell_types)
    } else {
        mat <- mc_fp
    }

    if (ncol(mat) > 1) {
        # order cell types
        cell_type_order <- NULL
        if (force_cell_type && !is.null(cell_type_metadata_order) && cell_type_metadata_order != "" && cell_type_metadata_order != "Hierarchical-Clustering" && cell_type_metadata_order %in% c(dataset_metadata_fields_numeric(dataset), "Colors table")) {
            req(!is.null(metacell_types))
            req(!is.null(cell_type_colors))
            if (cell_type_metadata_order == "Colors table") {
                cell_type_order <- cell_type_colors$cell_type
            } else {
                cell_type_order <- get_mc_data(dataset, "metadata") %>%
                    left_join(metacell_types, by = "metacell") %>%
                    group_by(cell_type) %>%
                    summarise(ord_mean = mean(!!sym(cell_type_metadata_order), na.rm = TRUE)) %>%
                    arrange(ord_mean) %>%
                    pull(cell_type)
            }
        }

        # order within cell types (if force_cell_type) / global (if !force_cell_type), by a numeric field here and by a
        # categorical one below, after the clustering, which orders the metacells of each category
        secondary_order <- NULL
        if (!is.null(metadata_order) && metadata_order != "" && metadata_order != "Hierarchical-Clustering" && metadata_order %in% dataset_metadata_fields_numeric(dataset)) {
            secondary_order <- get_mc_data(dataset, "metadata") %>%
                arrange(!!sym(metadata_order)) %>%
                pull(metacell)
            if (!any(secondary_order %in% colnames(mat))) { # e.g. the columns of the Outliers heatmap are cells
                secondary_order <- NULL
            }
        }
        by_category <- !is.null(metadata_order) && metadata_order %in% dataset_metadata_fields_categorical(dataset)

        if (!is.null(secondary_order) && !force_cell_type) {
            mc_order <- union(intersect(secondary_order, colnames(mat)), colnames(mat))
            # transform to match the order of mat
            mc_order <- match(mc_order, colnames(mat))
        } else {
            mc_order <- order_mc_by_most_var_genes(mat, force_cell_type = force_cell_type, metacell_types = metacell_types, epsilon = epsilon, notify_var_genes = notify_var_genes, log_transform = log_transform, cached_dist = cached_dist, secondary_order = secondary_order, precomputed_clusterings = tryCatch(get_mc_data(dataset, "default_clusterings"), error = function(e) NULL), clusterings_dir = if (shiny::isRunning()) app_files_dir(dataset), on_clustered = on_clustered) # stored clusterings only save time: if they can't be read, cluster

            if (!is.null(cell_type_order)) {
                mc_order_names <- tibble(metacell = colnames(mat)[mc_order]) %>%
                    left_join(metacell_types, by = "metacell") %>%
                    mutate(cell_type = factor(cell_type, levels = cell_type_order)) %>%
                    arrange(cell_type) %>%
                    pull(metacell)
                mc_order <- match(mc_order_names, colnames(mat))
            }
        }

        if (by_category) {
            # (order() keeps the order above within each category, and puts the metacells without a category last)
            metacells <- colnames(mat)[mc_order]
            metadata <- get_mc_data(dataset, "metadata")
            category <- match(metadata[[metadata_order]][match(metacells, metadata$metacell)], metadata_category_order(dataset, metadata_order))
            cell_type <- if (force_cell_type) metacell_types$cell_type[match(metacells, metacell_types$metacell)] else rep(1, length(metacells))
            mc_order <- mc_order[order(match(cell_type, unique(cell_type)), category)]
        }
        mat <- mat[, mc_order, drop = FALSE]
    }

    if (mode %in% c("Markers", "Gene modules")) {
        mat <- log2(mat)
    }

    gene_ord <- order(apply(mat, 1, which.max))
    mat <- mat[gene_ord, , drop = FALSE]

    return(mat)
}

add_genes_to_marker_matrix <- function(mat, genes, dataset) {
    genes_fp <- log2(get_mc_fp(dataset, genes))[, colnames(mat), drop = FALSE]
    genes_fp <- genes_fp[rev(rownames(genes_fp)), , drop = FALSE]
    m <- rbind(genes_fp, mat)
    return(m)
}

# The genes of a matrix that have a fold other than 0 in some metacell (the folds can be negative)
genes_with_folds <- function(mat, genes = rownames(mat)) {
    genes <- intersect(genes, rownames(mat))
    genes[Matrix::rowSums(mat[genes, , drop = FALSE] != 0, na.rm = TRUE) > 0]
}

# The genes of a matrix of inner folds or deviant folds, those with a high fold in the most metacells (or outlier cells)
# first, and by their highest fold among genes with the same number. min_fold is the fold that metacells calls significant.
# fp is the number of metacells.
top_fold_genes <- function(mat, min_fold = 3) {
    mat <- mat[genes_with_folds(mat), , drop = FALSE]
    tibble(
        gene = rownames(mat),
        fp = as.double(Matrix::rowSums(mat >= min_fold, na.rm = TRUE)),
        max_fold = unname(col_maxs(Matrix::t(mat)))
    ) %>%
        arrange(desc(fp), desc(max_fold))
}

# computed from the folds and not read from the cache: projects that were imported before 0.2.73 have a list that misses
# genes and is in another order
get_top_fold_genes <- function(dataset, name, min_fold = 3) {
    key <- paste0("top_genes_", name)
    if (is.null(mc_data[[dataset]][[key]])) {
        genes <- top_fold_genes(get_mc_data(dataset, name), min_fold)
        mc_data[[dataset]][[key]] <<- genes
    }
    mc_data[[dataset]][[key]]
}

get_marker_genes <- function(dataset, mode = "Markers") {
    if (mode == "Inner") {
        if (!has_mc_data(dataset, "inner_fold_mat")) {
            if ("Inner-fold" %in% config$original_tabs) {
                showNotification(glue("Inner-fold matrix was not computed. Please compute it in python using the metacells package and rerun the import"), type = "error")
            }
            req(FALSE)
        }
        return(get_top_fold_genes(dataset, "inner_fold_mat"))
    } else if (mode == "Stdev") {
        if (!has_mc_data(dataset, "inner_stdev_mat")) {
            if ("Stdev-fold" %in% config$original_tabs) {
                showNotification(glue("Inner-stdev matrix was not computed. Please compute it in python using the metacells package and rerun the import"), type = "error")
            }
            req(FALSE)
        }
        return(get_top_fold_genes(dataset, "inner_stdev_mat", min_fold = 1)) # (a standard deviation of 1 is large)
    } else if (mode == "Proj") {
        if (!has_mc_data(dataset, "projected_fold")) {
            if ("Projected-fold" %in% config$original_tabs) {
                showNotification(glue("Projected-fold matrix was not computed. Please compute it in python using the metacells package and rerun the import"), type = "error")
            }
            req(FALSE)
        }
        return(get_mc_data(dataset, "marker_genes_projected"))
    } else if (mode == "Outliers") {
        if (!has_mc_data(dataset, "deviant_fold_mat")) {
            if ("Outliers" %in% config$original_tabs) {
                showNotification(glue("Outliers matrix was not imported. Please use outliers_anndata_file paramter to import it and re-run the app"), type = "error")
            }
            req(FALSE)
        }
        return(get_top_fold_genes(dataset, "deviant_fold_mat"))
    } else {
        return(get_markers(dataset))
    }

    return(get_markers(dataset))
}
