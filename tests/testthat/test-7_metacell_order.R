# The order of the metacells in the heatmaps, against references written from the definitions: Ward clustering
# (stats::hclust) of the euclidean distances between the correlations of the metacells (stats::cor), with the two
# children of every merge ordered by their weight

# The leaves of a clustering, the child with the lower weight first at every merge. The weight of a metacell is its
# value in w, and that of a merge the mean of the weights of its two children (whatever their sizes).
ref_reorder <- function(merge, w) {
    order_of <- vector("list", nrow(merge))
    weight_of <- numeric(nrow(merge))
    for (i in seq_len(nrow(merge))) {
        kids <- lapply(merge[i, ], function(m) if (m < 0) list(leaves = -m, w = w[[-m]]) else list(leaves = order_of[[m]], w = weight_of[m]))
        if (kids[[2]]$w < kids[[1]]$w) {
            kids <- rev(kids)
        }
        order_of[[i]] <- c(kids[[1]]$leaves, kids[[2]]$leaves)
        weight_of[i] <- (kids[[1]]$w + kids[[2]]$w) / 2
    }
    order_of[[nrow(merge)]]
}

ref_order <- function(feat, main_mark, second_mark, d = stats::dist(stats::cor(feat))) {
    hc <- stats::hclust(d, method = "ward.D2")
    ref_reorder(hc$merge, feat[main_mark, ] - feat[second_mark, ])
}

# folds of metacells in groups, each group with a gene profile of its own plus noise, the metacells in no particular
# order (the groups are far apart, and the noise within them makes near ties between distances unlikely, so the
# clusterings do not depend on the rounding of the distances)
grouped_folds <- function(seed, n_genes = 12, group_sizes = c(6, 6, 6)) {
    set.seed(seed)
    groups <- rep(seq_along(group_sizes), group_sizes)
    profiles <- matrix(stats::rnorm(n_genes * length(group_sizes), sd = 2), n_genes, length(group_sizes))
    feat <- profiles[, groups] + stats::rnorm(n_genes * length(groups), sd = 0.5)
    perm <- sample(length(groups))
    feat <- feat[, perm]
    dimnames(feat) <- list(paste0("g", seq_len(n_genes)), paste0("M", seq_along(groups)))
    list(folds = 2^feat, group = groups[perm])
}

test_that("ref_reorder orders a clustering made by hand by the unweighted means of the children", {
    # ((1, 2), 3) and (4, 5): (2, 1, 3) weighs (0.5 + 9) / 2 = 4.75, more than (4, 5) with 3.5 (by the mean of the
    # metacells it would weigh 10 / 3, less)
    merge <- rbind(c(-1L, -2L), c(1L, -3L), c(-4L, -5L), c(2L, 3L))
    expect_identical(ref_reorder(merge, c(1, 0, 9, 3, 4)), c(4L, 5L, 2L, 1L, 3L))
})

test_that("order_mc_by_most_var_genes orders by the Ward clustering of the correlations, reordered by the marks", {
    for (seed in c(3, 8, 21)) {
        x <- grouped_folds(seed)
        feat <- log2(x$folds)
        ord <- order_mc_by_most_var_genes(x$folds, marks = c("g3", "g7"))
        expect_identical(as.integer(ord), ref_order(feat, "g3", "g7"))
        # the groups are not split
        expect_identical(rle(x$group[ord])$lengths, c(6L, 6L, 6L))
        # other marks: the same clustering, ordered otherwise
        expect_identical(as.integer(order_mc_by_most_var_genes(x$folds, marks = c("g7", "g3"))), ref_order(feat, "g7", "g3"))
        # the marks of get_top_marks by default
        marks <- get_top_marks(feat, notify_var_genes = FALSE)
        expect_identical(as.integer(order_mc_by_most_var_genes(x$folds)), ref_order(feat, marks[1], marks[2]))
    }

    # more metacells than features, and more than 200 (cor_dist computes the distances by blocks of 200)
    x <- grouped_folds(5, n_genes = 40, group_sizes = c(90, 70, 81))
    feat <- log2(x$folds)
    ord <- order_mc_by_most_var_genes(x$folds, marks = c("g1", "g2"))
    expect_identical(as.integer(ord), ref_order(feat, "g1", "g2"))
    expect_length(rle(x$group[ord])$lengths, 3)
})

test_that("order_mc_by_most_var_genes takes the log of the folds plus epsilon, or the folds as they are", {
    x <- grouped_folds(13)
    folds <- x$folds
    folds[cbind(c(2, 5, 9), c(1, 7, 12))] <- 0
    expect_identical(as.integer(order_mc_by_most_var_genes(folds, marks = c("g2", "g4"), epsilon = 1e-5)), ref_order(log2(folds + 1e-5), "g2", "g4"))
    # inner, stdev and projected folds are not logged
    feat <- log2(x$folds)
    expect_identical(as.integer(order_mc_by_most_var_genes(feat, marks = c("g2", "g4"), log_transform = FALSE, epsilon = 1e-5)), ref_order(feat, "g2", "g4"))
})

test_that("order_mc_by_most_var_genes puts the metacells with fewer than 2 non-zero features last", {
    x <- grouped_folds(17)
    feat <- log2(x$folds)
    feat[, c(11, 4)] <- 0
    feat[5, 11] <- 1.5 # one non-zero feature
    nonzero <- setdiff(seq_len(18), c(4, 11))
    expected <- c(nonzero[ref_order(feat[, nonzero], "g1", "g6")], 4L, 11L)
    expect_identical(as.integer(order_mc_by_most_var_genes(feat, marks = c("g1", "g6"), log_transform = FALSE)), expected)
    # the same through the log
    expect_identical(as.integer(order_mc_by_most_var_genes(2^feat, marks = c("g1", "g6"))), expected)

    # all of them, or a single metacell: the order as given
    expect_identical(order_mc_by_most_var_genes(feat[, c(4, 11)], marks = c("g1", "g6"), log_transform = FALSE), 1:2)
    expect_equal(order_mc_by_most_var_genes(x$folds[, 3, drop = FALSE], marks = c("g1", "g6")), 1)
})

test_that("order_mc_by_most_var_genes keeps each cell type together, at the mean position of its metacells", {
    x <- grouped_folds(29, group_sizes = c(7, 6, 8))
    n <- ncol(x$folds)
    set.seed(2)
    # cell types that mix the groups
    metacell_types <- tibble(metacell = colnames(x$folds), cell_type = sample(c("T1", "T2", "T3", "T4"), n, replace = TRUE))
    glob <- order_mc_by_most_var_genes(x$folds, marks = c("g4", "g9"))
    pos <- match(seq_len(n), glob)
    ct_mean <- tapply(pos, metacell_types$cell_type, mean)
    expect_false(anyDuplicated(ct_mean) > 0) # no ties between the cell types
    ct_mean <- ct_mean[metacell_types$cell_type]

    expect_identical(
        as.integer(order_mc_by_most_var_genes(x$folds, marks = c("g4", "g9"), force_cell_type = TRUE, metacell_types = metacell_types)),
        order(ct_mean, pos)
    )

    # within a cell type, by a secondary order; the metacells not in it last
    secondary <- sample(colnames(x$folds))[1:15]
    sec_pos <- match(colnames(x$folds), secondary)
    expect_identical(
        as.integer(order_mc_by_most_var_genes(x$folds, marks = c("g4", "g9"), force_cell_type = TRUE, metacell_types = metacell_types, secondary_order = secondary)),
        order(ct_mean, sec_pos)
    )

    # metacells with too few non-zero features take their place by their position at the end
    folds <- x$folds
    folds[, 2] <- 1
    glob <- order_mc_by_most_var_genes(folds, marks = c("g4", "g9"))
    expect_identical(glob[n], 2L)
    pos <- match(seq_len(n), glob)
    ct_mean <- tapply(pos, metacell_types$cell_type, mean)
    expect_false(anyDuplicated(ct_mean) > 0)
    expect_identical(
        as.integer(order_mc_by_most_var_genes(folds, marks = c("g4", "g9"), force_cell_type = TRUE, metacell_types = metacell_types)),
        order(ct_mean[metacell_types$cell_type], pos)
    )
})

test_that("order_mc_by_most_var_genes can order the metacells of each cell type by their own clustering", {
    x <- grouped_folds(29, group_sizes = c(7, 6, 8))
    n <- ncol(x$folds)
    set.seed(2)
    metacell_types <- tibble(metacell = colnames(x$folds), cell_type = sample(c("T1", "T2", "T3", "T4"), n, replace = TRUE))
    glob <- order_mc_by_most_var_genes(x$folds, marks = c("g4", "g9"))
    ct_mean <- tapply(match(seq_len(n), glob), metacell_types$cell_type, mean)
    ord <- order_mc_by_most_var_genes(x$folds, marks = c("g4", "g9"), force_cell_type = TRUE, metacell_types = metacell_types, order_each_cell_type = TRUE)
    expect_identical(sort(as.integer(ord)), seq_len(n))
    # the cell types at the mean position of their metacells
    expect_identical(unique(metacell_types$cell_type[ord]), names(sort(ct_mean)))
    # inside each, the order of the clustering of its metacells alone
    for (ct in names(ct_mean)) {
        mcs <- which(metacell_types$cell_type == ct)
        expect_identical(as.integer(ord[metacell_types$cell_type[ord] == ct]), mcs[order_mc_by_most_var_genes(x$folds[, mcs])], label = ct)
    }
})

test_that("order_mc_by_most_var_genes can drop the genes without high folds first", {
    x <- grouped_folds(37)
    # genes below 0.5 in every metacell: dropped by filter_markers_mat
    folds <- rbind(x$folds, low1 = seq(0.1, 0.45, length.out = 18), low2 = rev(seq(0.2, 0.5, length.out = 18)))
    kept <- rownames(filter_markers_mat(folds))
    expect_false(any(c("low1", "low2") %in% kept))
    expect_identical(as.integer(order_mc_by_most_var_genes(folds, marks = c("g1", "g3"), filter_markers = TRUE)), ref_order(log2(folds[kept, ]), "g1", "g3"))
    expect_identical(as.integer(order_mc_by_most_var_genes(folds, marks = c("g1", "g3"))), ref_order(log2(folds), "g1", "g3"))
})

test_that("order_mc_by_most_var_genes clusters by the given distances, of these metacells", {
    x <- grouped_folds(41)
    feat <- log2(x$folds)
    # distances of more metacells than the heatmap's, in another order
    extra <- cbind(feat, X1 = stats::rnorm(12), X2 = stats::rnorm(12))
    extra <- extra[, sample(ncol(extra))]
    d <- stats::dist(t(extra))
    mcs <- colnames(feat)
    expect_identical(
        as.integer(order_mc_by_most_var_genes(x$folds, marks = c("g2", "g5"), cached_dist = function() d)),
        ref_order(feat, "g2", "g5", d = stats::as.dist(as.matrix(d)[mcs, mcs]))
    )
})

test_that("order_mc_by_most_var_genes notifies the marks it orders by", {
    x <- grouped_folds(3)
    notes <- character(0)
    local_mocked_bindings(showNotification = function(ui, ...) notes <<- c(notes, as.character(ui)))
    marks <- get_top_marks(log2(x$folds), notify_var_genes = FALSE)
    out <- cli::cli_fmt(ord <- order_mc_by_most_var_genes(x$folds, notify_var_genes = TRUE))
    expect_identical(notes, paste0("Ordering metacells based on ", marks[1], " vs ", marks[2]))
    expect_match(paste(out, collapse = " "), paste0(marks[1], ".* vs .*", marks[2]))
    expect_identical(ord, order_mc_by_most_var_genes(x$folds))
})

test_that("the clusterings are kept under a key of the folds, whatever the order of the genes", {
    cache <- cachem::cache_mem()
    shiny::shinyOptions(cache = cache)
    withr::defer(shiny::shinyOptions(cache = NULL))
    clustering_keys <- function() purrr::keep(cache$keys(), ~ inherits(cache$get(.x), "hclust"))

    # pins the current output: clusterings stored with projects (calc_default_clusterings) are looked up by this key
    folds <- matrix(c(1, 2, 4, 8, 0.5, 3, 3, 0.25), 2, 4, dimnames = list(c("b", "a"), c("M1", "M2", "M3", "M4")))
    order_mc_by_most_var_genes(folds, marks = c("a", "b"))
    expect_identical(clustering_keys(), "5292459123390959250")

    x <- grouped_folds(43)
    ord <- order_mc_by_most_var_genes(x$folds, marks = c("g1", "g2"))
    expect_length(clustering_keys(), 2)
    expect_identical(order_mc_by_most_var_genes(x$folds[12:1, ], marks = c("g1", "g2")), ord)
    expect_length(clustering_keys(), 2)

    # a clustering stored under that key is used
    key <- setdiff(clustering_keys(), "5292459123390959250")
    cache$reset()
    hc <- stats::hclust(stats::dist(t(log2(x$folds))), method = "average")
    expect_identical(
        as.integer(order_mc_by_most_var_genes(x$folds, marks = c("g1", "g2"), precomputed_clusterings = stats::setNames(list(hc), key))),
        ref_reorder(hc$merge, log2(x$folds)["g1", ] - log2(x$folds)["g2", ])
    )
})

test_that("cluster_metacells clusters by Ward on the correlation distances, or on the given distances", {
    x <- grouped_folds(47)
    feat <- log2(x$folds)
    hc <- cluster_metacells(feat, "k47")
    ref <- stats::hclust(stats::dist(stats::cor(feat)), method = "ward.D2")
    expect_identical(hc$merge, ref$merge)
    expect_equal(hc$height, ref$height, tolerance = 1e-8)
    expect_identical(hc$labels, colnames(feat))

    d <- stats::dist(t(cbind(feat, X1 = 1:12)))
    hc <- cluster_metacells(feat[, 18:1], "k47b", cached_dist = function() d)
    ref <- stats::hclust(stats::as.dist(as.matrix(d)[colnames(feat)[18:1], colnames(feat)[18:1]]), method = "ward.D2")
    expect_identical(hc$merge, ref$merge)
    expect_equal(hc$height, ref$height, tolerance = 1e-12)
})

test_that("filter_markers_mat keeps the top 10 genes above 0.5 of each metacell, or all the genes when fewer than 4", {
    folds <- rbind(
        a = c(2, 0.1, 0.6),
        b = c(0.4, 3, 0.7),
        c = c(1, 1, 0.2),
        d = c(0.5, 0.9, 0.8),
        e = c(0.2, 0.3, 0.1)
    )
    colnames(folds) <- c("m1", "m2", "m3")
    # m1: a, c; m2: b, c, d; m3: d, b, a
    expect_identical(filter_markers_mat(folds), folds[c("a", "c", "b", "d"), ])
    # 3 genes: all of them
    expect_identical(filter_markers_mat(folds[c("a", "b", "c", "e"), ]), folds[c("a", "b", "c", "e"), ])
    # at most 10 per metacell
    many <- rbind(matrix(c(seq(1, 12), rep(0.1, 12)), 12, 2), c(0.1, 5))
    dimnames(many) <- list(paste0("h", 1:13), c("m1", "m2"))
    expect_identical(rownames(filter_markers_mat(many)), c(paste0("h", 12:3), "h13"))
})

test_that("get_top_marks takes the gene high in most metacells, and the gene high where it is low", {
    feat <- rbind(
        g1 = c(2, 2, 0, 0, 0),
        g2 = c(3, 3, 3, 0.1, 0.1),
        g3 = c(0, 0, 0, 2, 2),
        g4 = c(0, 0, 1.5, 0, 0)
    )
    colnames(feat) <- paste0("m", 1:5)
    expect_identical(get_top_marks(feat, notify_var_genes = FALSE), c("g2", "g3"))
    # the main gene is low in a single metacell (not more than a fifth of them): the gene most anti-correlated with it
    feat2 <- rbind(
        g1 = c(2, 2, 2, 2, 0.1),
        g2 = c(1, 2, 3, 4, 5),
        g3 = c(5, 3, 4, 1, 2),
        g4 = c(0.5, 0, 0.2, 0, 3)
    )
    colnames(feat2) <- paste0("m", 1:5)
    expect_identical(get_top_marks(feat2, notify_var_genes = FALSE), c("g1", "g4"))
    out <- cli::cli_fmt(get_top_marks(feat2))
    expect_match(paste(out, collapse = " "), "g1.* vs .*g4")
})

test_that("cor_dist equals the euclidean distances between the correlations of the metacells", {
    set.seed(53)
    ref <- function(feat) stats::dist(stats::cor(feat, use = "pairwise.complete.obs"))
    shapes <- list(c(30, 401), c(50, 20), c(3, 7), c(5, 2))
    for (shape in shapes) {
        feat <- matrix(stats::rnorm(shape[1] * shape[2]), shape[1], shape[2], dimnames = list(NULL, paste0("m", seq_len(shape[2]))))
        for (blas in c(TRUE, FALSE)) {
            withr::local_options(tgs_use.blas = blas)
            d <- cor_dist(feat)
            expect_equal(as.vector(d), as.vector(ref(feat)), tolerance = 1e-8)
            expect_identical(attr(d, "Size"), as.integer(shape[2]))
            expect_identical(attr(d, "Labels"), colnames(feat))
            expect_s3_class(d, "dist")
        }
    }
    # without names
    expect_null(attr(cor_dist(unname(feat)), "Labels"))

    # missing values: pairwise correlations
    feat <- matrix(stats::rnorm(20 * 9), 20, 9, dimnames = list(NULL, paste0("m", 1:9)))
    feat[3, 4] <- NA
    feat[7, 1] <- NA
    expect_equal(as.vector(cor_dist(feat)), as.vector(ref(feat)), tolerance = 1e-8)
    # (tgs_dist keeps the call it was made by)
    without_call <- function(d) {
        attr(d, "call") <- NULL
        d
    }
    expect_identical(without_call(cor_dist(feat)), without_call(tgs_dist(tgs_cor(feat, pairwise.complete.obs = TRUE))))

    # one or two features: as tgstat computes them
    for (n in 1:2) {
        few <- feat[seq_len(n), , drop = FALSE]
        expect_identical(without_call(cor_dist(few)), without_call(tgs_dist(tgs_cor(few, pairwise.complete.obs = TRUE))))
    }
})

test_that("subset_dist subsets the distances in any order of the labels", {
    set.seed(59)
    x <- matrix(stats::rnorm(40), nrow = 10, dimnames = list(paste0("m", 1:10), NULL))
    d <- stats::dist(x)
    for (labs in list(paste0("m", c(7, 3, 9)), paste0("m", c(10, 1)), paste0("m", 10:1), paste0("m", c(2, 4, 6, 8, 10)))) {
        s <- subset_dist(d, labs)
        expect_s3_class(s, "dist")
        expect_identical(attr(s, "Labels"), labs)
        expect_identical(as.matrix(s), as.matrix(d)[labs, labs])
    }
    expect_length(subset_dist(d, "m4"), 0)
    expect_error(subset_dist(d, c("m1", "x")))
})
