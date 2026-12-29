get_cell_type_colors <- function(dataset, cell_type_colors = NULL, na_color = "gray", atlas = FALSE) {
    if (is.null(cell_type_colors)) {
        cell_type_colors <- get_mc_data(dataset, "cell_type_colors", atlas = atlas)
    }

    if (!("(Missing)" %in% cell_type_colors$cell_type)) {
        res <- bind_rows(
            tibble(cell_type = "(Missing)", color = na_color),
            cell_type_colors %>%
                distinct(cell_type, color) %>%
                select(cell_type, color)
        ) %>%
            deframe()
    } else {
        res <- cell_type_colors %>%
            distinct(cell_type, color) %>%
            select(cell_type, color) %>%
            deframe()
    }

    return(res)
}

# The stored top correlations of gene. rows: its rows in gg_mc_top_cor (get_gg_mc_top_cor_index), instead of
# looking for them in the whole table.
get_cached_cor <- function(gg_mc_top_cor, gene, type, exclude = NULL, rows = NULL) {
    if (is.null(rows)) {
        rows <- which(gg_mc_top_cor$gene1 == gene)
    }

    gene2 <- gg_mc_top_cor$gene2[rows]
    keep <- gg_mc_top_cor$gene1[rows] != gene2
    if (type %in% c("pos", "neg")) {
        keep <- keep & gg_mc_top_cor$type[rows] == type
    }
    if (!is.null(exclude)) {
        keep <- keep & !(gene2 %in% exclude)
    }
    # slice() as filter() does
    return(dplyr::slice(gg_mc_top_cor, rows[which(keep)]))
}

# The top correlations of a gene or a data vector (gene module, metadata field) with all the genes take ~0.1-0.5 s,
# and the selectors of correlated genes compute them on every render (four selectors in the Genes tab, again on every
# change of the selected cell types), in every session. Keep them with the data of the dataset, shared by all the
# sessions and dropped when the data are loaded again, under a key of everything else they depend on.
calc_top_cors <- function(dataset, gene, type, data_vec, metacell_filter, exclude, atlas = FALSE, n = 30) {
    cache <- top_cors_cache(dataset, atlas = atlas)
    if (is.null(cache)) {
        return(calc_top_cors_uncached(dataset, gene, type, data_vec, metacell_filter, exclude, atlas = atlas, n = n))
    }
    key <- top_cors_key(dataset, gene, type, data_vec, metacell_filter, exclude, atlas = atlas, n = n)
    res <- cache$get(key)
    if (cachem::is.key_missing(res)) {
        res <- calc_top_cors_uncached(dataset, gene, type, data_vec, metacell_filter, exclude, atlas = atlas, n = n)
        cache$set(key, res)
    }
    return(res)
}

# The cache of calc_top_cors in the environment of the data of the dataset, or NULL when the data aren't in one
top_cors_cache <- function(dataset, atlas = FALSE) {
    env <- if (atlas) mc_data[[dataset]]$atlas else mc_data[[dataset]]
    if (!is.environment(env)) {
        return(NULL)
    }
    if (is.null(env[["top_cors_cache"]])) {
        assign("top_cors_cache", cachem::cache_mem(max_size = 50e6), envir = env)
    }
    return(env[["top_cors_cache"]])
}

# The gene is used only without a data vector
top_cors_key <- function(dataset, gene, type, data_vec, metacell_filter, exclude, atlas = FALSE, n = 30) {
    rlang::hash(list(
        dataset = dataset, atlas = atlas, gene = if (is.null(data_vec)) gene, data_vec = data_vec, type = type,
        exclude = exclude, metacell_filter = metacell_filter, n = n, egc_epsilon = egc_epsilon
    ))
}

calc_top_cors_uncached <- function(dataset, gene, type, data_vec, metacell_filter, exclude, atlas = FALSE, n = 30) {
    mc_mat <- get_mc_data(dataset, "mc_mat", atlas = atlas)

    genes <- rownames(mc_mat)
    if (!is.null(exclude)) {
        genes <- genes[!(genes %in% exclude)]
    }

    metacells <- colnames(mc_mat)
    if (!is.null(metacell_filter)) {
        req(metacell_filter %in% metacells)
        metacells <- metacell_filter
    }

    if (!is.null(data_vec)) {
        req(!atlas)
        x <- data_vec[metacells]
    } else {
        x <- log2(mc_mat[gene, metacells] / get_mc_sum(dataset, atlas = atlas)[metacells] + egc_epsilon)
    }

    cors <- cor_log_egc(dataset, as.matrix(x), genes, metacells, atlas = atlas)[, 1]

    return(select_top_cors(cors, type, n = n))
}

# Pearson correlations of each column of x (a row per metacell) with log2(egc + egc_epsilon) of every gene
# in `genes`, over `metacells`, skipping metacells with missing values in x. Computed in blocks of genes
# (in parallel with OpenMP, up to 4 threads), so the full genes x metacells log2 egc matrix is never built.
# Returns a genes x ncol(x) matrix.
cor_log_egc <- function(dataset, x, genes, metacells, atlas = FALSE) {
    stopifnot(nrow(x) == length(metacells))
    mc_mat <- get_mc_data(dataset, "mc_mat", atlas = atlas)
    mc_sum <- get_mc_sum(dataset, atlas = atlas)

    complete <- rowSums(is.na(x)) == 0
    cols <- match(metacells[complete], colnames(mc_mat))
    x <- x[complete, , drop = FALSE]
    # A constant column (e.g. a gene without counts) has no correlations (NaN, as stats::cor gives NA). Zero it
    # explicitly: scale() centers by colMeans(), which sums in double precision where long double is the same as
    # double (e.g. ARM64 macOS), so a constant column keeps a residual of ~1e-14 that gives noise correlations.
    constant <- nrow(x) > 0 & matrixStats::colMins(x) == matrixStats::colMaxs(x)
    x <- scale(x, scale = FALSE)
    x[, constant] <- 0
    x_norm <- sqrt(colSums(x^2))
    rows <- match(genes, rownames(mc_mat))
    stopifnot(!anyNA(rows), !anyNA(cols))
    if (!is.matrix(mc_mat) || !is.double(mc_mat)) { # imports store a matrix of doubles
        mc_mat <- as.matrix(mc_mat)
        storage.mode(mc_mat) <- "double"
    }
    # log(egc / egc_epsilon + 1), i.e. log2(egc + egc_epsilon) shifted and scaled, which doesn't change the
    # correlation. Zero counts are exactly 0, so all-zero genes get NaN.
    mc_scale <- as.double(1 / (unname(mc_sum[cols]) * egc_epsilon))
    cors <- .Call(cor_log1p, mc_mat, rows, cols, mc_scale, x, as.double(x_norm))
    dimnames(cors) <- list(genes, colnames(x))

    return(cors)
}

# The n highest and/or lowest correlations. With both, a gene is returned once also when there are fewer than 2 * n.
select_top_cors <- function(cors, type, n = 30) {
    if (type == "pos") {
        cors <- head(sort(cors, decreasing = TRUE), n = n)
    } else if (type == "neg") {
        cors <- head(sort(cors), n = n)
    } else {
        highest <- head(order(cors, decreasing = TRUE, na.last = NA), n = n)
        lowest <- head(order(cors, na.last = NA), n = n)
        cors <- cors[union(highest, lowest)]
    }
    # not enframe(): c() of two empty vectors drops their names, and enframe() then numbers the rows
    df <- tibble(gene2 = names(cors) %||% character(0), cor = unname(cors))

    return(df)
}

get_top_cor_gene <- function(dataset, gene, type = "pos", atlas = FALSE, data_vec = NULL, exclude = NULL, metacell_filter = NULL) {
    rows <- NULL
    if (is.null(data_vec) && is.null(metacell_filter)) {
        rows <- get_gg_mc_top_cor_index(dataset, atlas = atlas)[[gene]]
    }
    if (length(rows) > 0) {
        df <- get_cached_cor(get_mc_data(dataset, "gg_mc_top_cor", atlas = atlas), gene, type, exclude = exclude, rows = rows)
    } else {
        # (as the stored correlations: without the gene itself)
        df <- calc_top_cors(dataset, gene, type, data_vec, metacell_filter, c(exclude, if (is.null(data_vec)) gene), atlas = atlas)
    }

    res <- df %>%
        mutate(
            gene2 = as.character(gene2),
            gene_name = gene_label(gene2, dataset),
            label = glue("{gene_name} ({cr})", cr = round(cor, digits = 2))
        ) %>%
        select(label, gene2) %>%
        tibble::deframe()

    return(res)
}

# Correlation export utility functions

#' Calculate correlations for multiple genes individually
#'
#' @param dataset Dataset name
#' @param genes Vector of gene names
#' @param n_top Number of top positive and of top negative correlations to return per gene
#' @param cell_type_filter Optional vector of cell types to filter metacells
#' @param threshold Minimum correlation threshold to include
#' @param metacell_types Metacell annotation to take the cell types from (default: the stored annotation)
#' @return Data frame with correlation results
calc_individual_correlations <- function(dataset, genes, n_top = 30, cell_type_filter = NULL, threshold = 0, atlas = FALSE, metacell_types = NULL) {
    # Get available genes to validate input
    available_genes <- gene_names(dataset, atlas = atlas)
    valid_genes <- genes[genes %in% available_genes]

    if (length(valid_genes) == 0) {
        stop("No valid genes found in dataset")
    }

    # Calculate metacell filter if cell types specified
    metacell_filter <- NULL
    if (!is.null(cell_type_filter)) {
        metacell_types <- metacell_types %||% get_mc_data(dataset, "metacell_types")
        if (!is.null(metacell_types)) {
            metacell_filter <- metacell_types %>%
                filter(cell_type %in% cell_type_filter) %>%
                pull(metacell)
        }
    }

    # Correlate all input genes at once, in a single pass over the genes
    mc_mat <- get_mc_data(dataset, "mc_mat", atlas = atlas)
    metacells <- colnames(mc_mat)
    if (!is.null(metacell_filter)) {
        req(metacell_filter %in% metacells)
        metacells <- metacell_filter
    }
    x <- log2(t(mc_mat[valid_genes, metacells, drop = FALSE]) / get_mc_sum(dataset, atlas = atlas)[metacells] + egc_epsilon)
    all_cors <- cor_log_egc(dataset, x, rownames(mc_mat), metacells, atlas = atlas)

    # For each input gene, the rows (genes) of its n_top highest positive and n_top lowest negative correlations
    # with an absolute value of at least threshold, ordered by absolute value. Ties keep the order of the genes in
    # mc_mat. A gene without counts has only NaN correlations: as 0, which neither direction keeps.
    all_cors[is.na(all_cors)] <- 0
    all_cors[cbind(match(valid_genes, rownames(all_cors)), seq_along(valid_genes))] <- 0 # the gene itself
    n_top <- max(0L, as.integer(n_top))
    # only the correlations from the n_top-th highest (lowest) up (down) need to be ordered
    if (n_top > 0 && n_top < nrow(all_cors)) {
        hi <- matrixStats::colOrderStats(all_cors, which = nrow(all_cors) - n_top + 1)
        lo <- matrixStats::colOrderStats(all_cors, which = n_top)
    } else {
        hi <- rep(-Inf, ncol(all_cors))
        lo <- rep(Inf, ncol(all_cors))
    }
    hi <- pmax(hi, threshold)
    lo <- pmin(lo, -threshold)
    rows <- lapply(seq_along(valid_genes), function(j) {
        cors <- all_cors[, j]
        pos <- which(cors >= hi[j])
        pos <- pos[cors[pos] > 0]
        pos <- pos[order(cors[pos], decreasing = TRUE, method = "radix")[seq_len(min(n_top, length(pos)))]]
        neg <- which(cors <= lo[j])
        neg <- neg[cors[neg] < 0]
        neg <- neg[order(cors[neg], method = "radix")[seq_len(min(n_top, length(neg)))]]
        top <- c(pos, neg)
        top[order(abs(cors[top]), decreasing = TRUE, method = "radix")]
    })
    n_rows <- lengths(rows)
    rows <- unlist(rows, use.names = FALSE)
    cors <- all_cors[cbind(rows, rep(seq_along(valid_genes), n_rows))]

    results <- tibble(
        gene2 = rownames(all_cors)[rows],
        cor = cors,
        input_gene = rep(valid_genes, n_rows),
        rank = sequence(n_rows),
        correlation_type = if_else(cors > 0, "positive", "negative")
    )

    return(results)
}

#' Calculate correlations for genes as a module/anchor
#'
#' @param dataset Dataset name
#' @param genes Vector of gene names to treat as module
#' @param n_top Number of top correlations to return
#' @param cell_type_filter Optional vector of cell types to filter metacells
#' @param threshold Minimum correlation threshold to include
#' @param metacell_types Metacell annotation to take the cell types from (default: the stored annotation)
#' @return Data frame with correlation results
calc_module_correlations <- function(dataset, genes, n_top = 30, cell_type_filter = NULL, threshold = 0, atlas = FALSE, metacell_types = NULL) {
    available_genes <- rownames(get_mc_data(dataset, "mc_mat", atlas = atlas))
    valid_genes <- genes[genes %in% available_genes]

    if (length(valid_genes) == 0) {
        stop("No valid genes found in dataset")
    }

    if (length(valid_genes) == 1) {
        # Fall back to individual correlation for single gene
        return(calc_individual_correlations(dataset, valid_genes, n_top, cell_type_filter, threshold, atlas, metacell_types = metacell_types))
    }

    # Calculate metacell filter if cell types specified
    metacell_filter <- NULL
    if (!is.null(cell_type_filter)) {
        metacell_types <- metacell_types %||% get_mc_data(dataset, "metacell_types")
        if (!is.null(metacell_types)) {
            metacell_filter <- metacell_types %>%
                filter(cell_type %in% cell_type_filter) %>%
                pull(metacell)
        }
    }

    # Calculate module expression as mean of constituent genes
    module_expr <- colMeans(get_mc_egc(dataset, genes = valid_genes, atlas = atlas), na.rm = TRUE)

    # Use calc_top_cors with the module expression vector. The top 30 in each direction at least, so that the
    # top n_top * 2 by absolute value below are as before for n_top <= 30, and n_top per direction for more.
    cors <- calc_top_cors(dataset, "module", "both", module_expr, metacell_filter, valid_genes, atlas = atlas, n = max(30, n_top))

    # Format results with truncated gene list for display
    gene_display <- if (length(valid_genes) <= 3) {
        paste(valid_genes, collapse = ",")
    } else {
        paste0(paste(head(valid_genes, 3), collapse = ","), ",...")
    }

    results <- cors %>%
        filter(abs(cor) >= threshold) %>%
        arrange(desc(abs(cor))) %>%
        head(n_top * 2) %>%
        mutate(
            input_gene = paste0("Module(", gene_display, ")"),
            rank = row_number(),
            correlation_type = ifelse(cor > 0, "positive", "negative")
        )

    return(results)
}

#' Calculate gene-gene correlations (correlation between input genes)
#'
#' @param dataset Dataset name
#' @param genes Vector of gene names
#' @param cell_type_filter Optional vector of cell types to filter metacells
#' @param threshold Minimum correlation threshold to include
#' @param metacell_types Metacell annotation to take the cell types from (default: the stored annotation)
#' @return Data frame with gene-gene correlation results
calc_gene_gene_correlations <- function(dataset, genes, cell_type_filter = NULL, threshold = 0, atlas = FALSE, metacell_types = NULL) {
    # Get expression matrix
    mc_egc <- get_mc_egc(dataset, genes = genes, atlas = atlas)
    available_genes <- rownames(mc_egc)
    valid_genes <- genes[genes %in% available_genes]

    if (length(valid_genes) < 2) {
        stop("Need at least 2 valid genes for gene-gene correlation")
    }

    # Calculate metacell filter if cell types specified
    metacell_filter <- NULL
    if (!is.null(cell_type_filter)) {
        metacell_types <- metacell_types %||% get_mc_data(dataset, "metacell_types")
        if (!is.null(metacell_types)) {
            metacell_filter <- metacell_types %>%
                filter(cell_type %in% cell_type_filter) %>%
                pull(metacell)
        }
    }

    # Filter metacells if needed
    expr_data <- mc_egc[valid_genes, , drop = FALSE]
    if (!is.null(metacell_filter)) {
        metacell_filter <- intersect(metacell_filter, colnames(expr_data))
        expr_data <- expr_data[, metacell_filter, drop = FALSE]
    }

    # Calculate all pairwise correlations between genes
    cor_matrix <- cor(t(expr_data), use = "pairwise.complete.obs")

    # Convert to long format, excluding self-correlations. expand.grid varies input_gene fastest, as the
    # column-major order of cor_matrix (rows and columns in the order of valid_genes) does.
    results <- expand.grid(
        input_gene = valid_genes,
        gene2 = valid_genes,
        stringsAsFactors = FALSE
    )
    results$cor <- as.vector(cor_matrix)
    results <- results %>%
        filter(input_gene != gene2) %>%
        mutate(correlation_type = ifelse(cor > 0, "positive", "negative")) %>%
        filter(abs(cor) >= threshold) %>%
        mutate(
            rank = ave(abs(cor), input_gene, FUN = function(x) rank(-x))
        ) %>%
        arrange(input_gene, desc(abs(cor)))

    return(results)
}

#' Create correlation heatmap for multiple genes
#'
#' @param correlation_results Data frame from calc_individual_correlations
#' @param input_genes Vector of input gene names
#' @param dataset Dataset name
#' @param cluster Whether to cluster genes
#' @param max_genes Maximum number of genes to include in heatmap
#' @param mask_low_correlations Show the absolute correlations below 0.3 as neutral
#' @param correlation_mode "individual" or "module": how the input genes are labelled
#' @param metacells Metacells to compute the correlations on (default: all)
plot_correlation_heatmap <- function(correlation_results, input_genes, dataset,
                                     cluster = TRUE, max_genes = 50, mask_low_correlations = FALSE,
                                     correlation_mode = "individual", metacells = NULL) {
    # Get top correlated genes across all input genes
    top_genes <- correlation_results %>%
        arrange(desc(abs(cor))) %>%
        head(max_genes) %>%
        pull(gene2)

    # Combine input genes and top correlated genes
    # In module mode, always include all the individual module genes in the heatmap
    if (correlation_mode == "module") {
        all_genes <- unique(c(input_genes, top_genes))
    } else {
        all_genes <- unique(c(input_genes, top_genes))
    }

    # Get expression matrix for these genes
    mc_egc <- get_mc_egc(dataset, genes = all_genes, metacells = metacells)
    genes_in_data <- intersect(all_genes, rownames(mc_egc))

    if (length(genes_in_data) < 2) {
        # Create simple message plot
        plot.new()
        text(0.5, 0.5, "Not enough genes for heatmap\n(need at least 2 genes)",
            cex = 1.5, adj = c(0.5, 0.5)
        )
        return()
    }

    # Calculate correlation matrix
    expr_subset <- mc_egc[genes_in_data, , drop = FALSE]
    cor_matrix <- cor(t(expr_subset), use = "pairwise.complete.obs")

    # Check if we have enough genes for heatmap
    if (length(genes_in_data) < 2) {
        plot.new()
        text(0.5, 0.5, "Not enough genes for heatmap\n(need at least 2 genes)",
            cex = 1.5, adj = c(0.5, 0.5)
        )
        return()
    }

    # Keep the correlation matrix as-is for display
    cor_matrix_display <- cor_matrix

    # Create annotation for input genes
    if (correlation_mode == "module") {
        gene_annotation <- data.frame(
            Gene_Type = ifelse(genes_in_data %in% input_genes, "Module", "Correlated"),
            row.names = genes_in_data
        )
    } else {
        gene_annotation <- data.frame(
            Gene_Type = ifelse(genes_in_data %in% input_genes, "Input", "Correlated"),
            row.names = genes_in_data
        )
    }

    # Safety check - ensure matrix is suitable for clustering
    if (cluster) {
        # Check if we have enough non-NA values for clustering
        min_complete_pairs <- apply(cor_matrix_display, 1, function(x) sum(!is.na(x)))
        if (any(min_complete_pairs < 2)) {
            cluster <- FALSE
            warning("Disabled clustering due to insufficient complete correlation pairs")
        }
    }

    # Color palette
    col_fun <- circlize::colorRamp2(
        breaks = c(-1, -0.5, 0, 0.5, 1),
        colors = c("#313695", "#74ADD1", "white", "#F46D43", "#A50026")
    )
    if (mask_low_correlations) { # only the colors, so that the clustering uses all the correlations
        breaks <- c(-1, -0.5, -0.3, -0.3 + 1e-6, 0.3 - 1e-6, 0.3, 0.5, 1)
        colors <- col_fun(breaks)
        colors[4:5] <- "white"
        col_fun <- circlize::colorRamp2(breaks = breaks, colors = colors)
    }

    # Annotation colors
    if (correlation_mode == "module") {
        ann_colors <- list(
            Gene_Type = c("Module" = "#FF7F00", "Correlated" = "#1F78B4")
        )
    } else {
        ann_colors <- list(
            Gene_Type = c("Input" = "#E31A1C", "Correlated" = "#1F78B4")
        )
    }

    # Create heatmap
    if (requireNamespace("ComplexHeatmap", quietly = TRUE)) {
        # Use ComplexHeatmap if available
        # the names of neighboring genes don't overlap: the heatmap takes about 0.7 of the height of the plot
        fontsize <- max(3, min(10, 0.7 * 72 * grDevices::dev.size("in")[2] / length(genes_in_data)))
        ComplexHeatmap::Heatmap(
            cor_matrix_display,
            name = "Correlation",
            col = col_fun,
            cluster_rows = cluster,
            cluster_columns = cluster,
            show_row_names = TRUE,
            show_column_names = TRUE,
            row_names_gp = grid::gpar(fontsize = fontsize),
            column_names_gp = grid::gpar(fontsize = fontsize),
            left_annotation = ComplexHeatmap::rowAnnotation(
                df = gene_annotation,
                col = ann_colors,
                width = unit(0.5, "cm")
            ),
            top_annotation = ComplexHeatmap::columnAnnotation(
                df = gene_annotation,
                col = ann_colors,
                show_legend = FALSE, # the same as of the left annotation
                height = unit(0.5, "cm")
            ),
            heatmap_legend_param = list(
                title = "Correlation",
                legend_direction = "vertical"
            )
        )
    } else {
        # Fallback to pheatmap
        if (requireNamespace("pheatmap", quietly = TRUE)) {
            pheatmap::pheatmap(
                cor_matrix_display,
                color = col_fun(seq(-0.99, 0.99, length.out = 100)),
                breaks = seq(-1, 1, length.out = 101),
                na_col = "grey90",
                cluster_rows = cluster,
                cluster_cols = cluster,
                annotation_row = gene_annotation,
                annotation_col = gene_annotation,
                annotation_colors = ann_colors,
                main = "Gene Correlations",
                fontsize = 10,
                fontsize_row = 8,
                fontsize_col = 8
            )
        } else {
            # Simple base R heatmap
            heatmap(cor_matrix_display,
                main = "Gene Correlations",
                scale = "none",
                zlim = c(-1, 1),
                col = col_fun(seq(-0.99, 0.99, length.out = 100))
            )
        }
    }
}

#' Create correlation barplot for single gene
#'
#' @param correlation_results Data frame from correlation calculations
#' @param gene Gene name to plot
plot_correlation_barplot <- function(correlation_results, gene) {
    # Filter and prepare data
    plot_data <- correlation_results %>%
        filter(input_gene == gene | grepl("Module", input_gene)) %>%
        arrange(desc(abs(cor))) %>%
        head(30) %>%
        mutate(
            gene2 = factor(gene2, levels = gene2[order(cor)]),
            cor_direction = ifelse(cor > 0, "Positive", "Negative")
        )

    if (nrow(plot_data) == 0) {
        # Create empty plot with message
        p <- ggplot() +
            annotate("text",
                x = 0.5, y = 0.5,
                label = "No correlations found",
                size = 5
            ) +
            xlim(0, 1) +
            ylim(0, 1) +
            theme_void()
        return(plotly::ggplotly(p))
    }

    # Create ggplot
    p <- ggplot(plot_data, aes(
        x = gene2, y = cor, fill = cor_direction,
        text = paste(
            "Gene:", gene2, "<br>",
            "Correlation:", round(cor, 3), "<br>",
            "Rank:", rank
        )
    )) +
        geom_col(alpha = 0.8) +
        coord_flip() +
        scale_fill_manual(
            values = c("Positive" = "#E31A1C", "Negative" = "#1F78B4"),
            name = "Direction"
        ) +
        labs(
            title = paste("Top Correlations with", gene),
            x = "Gene",
            y = "Correlation Coefficient"
        ) +
        theme_minimal() +
        theme(
            axis.text.y = element_text(size = 10),
            plot.title = element_text(size = 14, hjust = 0.5),
            legend.position = "bottom"
        )

    # Convert to plotly with custom tooltip
    plotly::ggplotly(p, tooltip = "text") %>%
        plotly::config(displayModeBar = TRUE, displaylogo = FALSE)
}
