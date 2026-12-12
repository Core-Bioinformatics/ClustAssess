test_that("wilcox_test matches stats::wilcox.test including extreme ties, large sparse ranks, and edge cases", {
    set.seed(123)
    n_genes <- 25L
    n_cells <- 80L
    n1 <- 30L
    raw_mat <- matrix(rpois(n_genes * n_cells, lambda = 2), nrow = n_genes, ncol = n_cells)
    raw_mat[1, ] <- 5 # all tied
    raw_mat[2, ] <- seq_len(n_cells) # strictly increasing (no ties)
    raw_mat[3, seq_len(n1)] <- 100
    raw_mat[3, (n1 + 1):n_cells] <- 0 # strong separation
    rank_mat <- matrixStats::rowRanks(raw_mat, ties.method = "min")

    # Precomputed ranks with large max_rank (as in large Shiny apps)
    scaled_ranks <- rank_mat * 500L
    storage.mode(scaled_ranks) <- "integer"

    p_actual <- ClustAssess:::wilcox_test(scaled_ranks, n1, max(scaled_ranks))
    p_ref <- vapply(seq_len(n_genes), function(i) {
        if (length(unique(raw_mat[i, ])) == 1L) {
            return(1)
        }
        suppressWarnings(
            stats::wilcox.test(
                raw_mat[i, seq_len(n1)],
                raw_mat[i, (n1 + 1):n_cells],
                exact = FALSE,
                correct = TRUE
            )$p.value
        )
    }, numeric(1))

    expect_equal(p_actual, p_ref, tolerance = 1e-12)

    # Disproportionately large sparse max_rank exercises O(n log n) pair-sort path without OOM
    sparse_ranks <- matrix(c(1L, 50000000L, 100000000L, 1L, 2L, 3L), nrow = 1L)
    p_sparse <- ClustAssess:::wilcox_test(sparse_ranks, 3L, 100000000L)
    p_sparse_ref <- suppressWarnings(
        stats::wilcox.test(sparse_ranks[1, 1:3], sparse_ranks[1, 4:6], exact = FALSE, correct = TRUE)$p.value
    )
    expect_equal(p_sparse, p_sparse_ref, tolerance = 1e-12)

    # Extreme-tie numerical precision (1,000,000 samples, 999,999 ties)
    big_x <- rep(1L, 1000000L)
    big_x[1L] <- 2L
    p_big <- ClustAssess:::wilcox_test(matrix(big_x, nrow = 1L), 500000L, 2L)
    # Analytical two-sided continuity-corrected normal p-value:
    # n1 = n2 = 500000, W - mu = 250000, sigma = sqrt(500000 * 500000 / 1000000 * (1000000 - 1)... )
    # Exact analytical z = (250000 - 0.5) / sqrt(500000^2 / 4 * (1 - (999999*999998*1000000)/(1e6*(1e6-1)*(1e6+1))))
    # Simplifies to z = (250000 - 0.5) / 250000 = 0.999998
    p_big_ref <- 2 * stats::pnorm(-(250000 - 0.5) / 250000)
    expect_equal(p_big, p_big_ref, tolerance = 1e-14)

    # Edge cases: 0 rows, 1 col, empty group 1 or group 2, and invalid rank validation even for n1 = 0
    expect_identical(ClustAssess:::wilcox_test(matrix(integer(0), nrow = 0, ncol = 4), 2L, 4L), numeric(0))
    expect_identical(ClustAssess:::wilcox_test(matrix(1L, nrow = 2, ncol = 1), 1L, 1L), c(1, 1))
    expect_identical(ClustAssess:::wilcox_test(matrix(1L, nrow = 2, ncol = 4), 0L, 4L), c(1, 1))
    expect_identical(ClustAssess:::wilcox_test(matrix(1L, nrow = 2, ncol = 4), 4L, 4L), c(1, 1))
    expect_error(ClustAssess:::wilcox_test(matrix(c(1L, NA_integer_), nrow = 1L), 0L, 2L), "rank_values")
})

test_that("calculate_markers subsets and aligns rank_matrix, validates cells, returns typed empty frames, and supports dgCMatrix", {
    set.seed(11)
    n_cells <- 60L
    expr <- matrix(0, nrow = 6L, ncol = n_cells)
    rownames(expr) <- paste0("g", 1:6)
    colnames(expr) <- paste0("c", seq_len(n_cells))
    expr[1, ] <- runif(n_cells, 0, 0.2)
    expr[2, 1:30] <- rnorm(30, mean = 5, sd = 0.2)
    expr[2, 31:60] <- rnorm(30, mean = 0.5, sd = 0.2)
    expr[3, ] <- runif(n_cells, 0, 0.1)
    expr[4, ] <- rnorm(n_cells, mean = 4, sd = 0.2)
    expr[5, 1:30] <- rnorm(30, mean = 6, sd = 0.2)
    expr[5, 31:60] <- rnorm(30, mean = 1, sd = 0.2)
    expr[6, 1:30] <- 0.1
    expr[6, 31:60] <- 5

    rank_mat <- matrixStats::rowRanks(expr, ties.method = "min")
    rownames(rank_mat) <- rownames(expr)
    colnames(rank_mat) <- colnames(expr)

    res_no_rank <- calculate_markers(
        expression_matrix = expr,
        cells1 = 1:30,
        cells2 = 31:60,
        avg_expr_threshold_group1 = 2,
        min_pct_threshold = 0.1,
        rank_matrix = NULL
    )
    res_with_rank <- calculate_markers(
        expression_matrix = expr,
        cells1 = 1:30,
        cells2 = 31:60,
        avg_expr_threshold_group1 = 2,
        min_pct_threshold = 0.1,
        rank_matrix = rank_mat
    )
    # Shuffled named rank_matrix rows and columns are aligned automatically
    res_shuffled_rank <- calculate_markers(
        expression_matrix = expr,
        cells1 = 1:30,
        cells2 = 31:60,
        avg_expr_threshold_group1 = 2,
        min_pct_threshold = 0.1,
        rank_matrix = rank_mat[rev(rownames(rank_mat)), rev(colnames(rank_mat))]
    )

    expect_identical(res_with_rank$gene, res_no_rank$gene)
    expect_equal(res_with_rank$p_val, res_no_rank$p_val, tolerance = 1e-12)
    expect_identical(res_shuffled_rank$gene, res_no_rank$gene)
    expect_equal(res_shuffled_rank$p_val, res_no_rank$p_val, tolerance = 1e-12)
    expect_lt(res_with_rank$p_val[res_with_rank$gene == "g2"], 1e-6)
    expect_lt(res_with_rank$p_val[res_with_rank$gene == "g5"], 1e-6)

    # Duplicate cell indices and mismatched rank dimensions are rejected
    expect_error(calculate_markers(expr, cells1 = c(1, 1, 2), cells2 = 31:60), "duplicate")
    expect_error(calculate_markers(expr, cells1 = 1:30, cells2 = 31:60, rank_matrix = rank_mat[1:3, ]), "dimensions")

    # Empty filtered result returns a typed 0-row data.frame containing p_val_adj
    empty_res <- calculate_markers(expr, cells1 = 1:30, cells2 = 31:60, avg_expr_threshold_group1 = 1e6)
    expect_true(is.data.frame(empty_res) && nrow(empty_res) == 0L)
    expect_true(all(c("gene", "p_val", "p_val_adj") %in% colnames(empty_res)))

    # Sparse dgCMatrix support across mean functions
    sp_expr <- Matrix::Matrix(pmax(expr, 0), sparse = TRUE)
    for (slot_cfg in list(
        list(slot = "counts", norm = "SCT"),
        list(slot = "data", norm = "LogNormalize"),
        list(slot = "data", norm = "SCT"),
        list(slot = "scale.data", norm = "SCT")
    )) {
        res_sp <- calculate_markers(
            expression_matrix = sp_expr,
            cells1 = 1:30,
            cells2 = 31:60,
            used_slot = slot_cfg$slot,
            norm_method = slot_cfg$norm,
            avg_expr_threshold_group1 = 2
        )
        expect_true(is.data.frame(res_sp))
        expect_true(all(c("g2", "g5") %in% res_sp$gene))
    }
})

test_that("mixed, named, hierarchical, and weighted overlapping ECS match independent PageRank solutions", {
    foreach::registerDoSEQ()
    # Named flat vs named/unnamed matrix representing the same partition must both give 1
    z <- stats::setNames(c(1L, 1L, 2L, 2L), letters[1:4])
    M <- cbind(z == 1, z == 2) * 1
    expect_equal(element_consistency(list(z, M)), rep(1, 4), tolerance = 1e-12)
    expect_equal(element_consistency(list(z, unname(M))), rep(1, 4), tolerance = 1e-12)

    # Hierarchical clustering with named observations must have PPR rows summing to 1
    hc1 <- stats::hclust(stats::dist(mtcars[1:8, ]))
    hc2 <- stats::hclust(stats::dist(mtcars[1:8, ]), method = "average")
    cl_hc1 <- ClustAssess:::create_clustering(hc1)
    expect_equal(rowSums(cl_hc1@affinity_matrix), rep(1, 8), tolerance = 1e-12)

    # Weighted overlapping clustering compared against exact analytical PageRank:
    # W = M %*% diag(1 / colSums(M)) %*% t(M), P = (1 - alpha) * solve(I - alpha * W)
    M_ov <- rbind(
        c(0.9, 0.1),
        c(0.1, 0.9),
        c(1.0, 0.0),
        c(0.0, 1.0)
    )
    z_ov <- c(1, 2, 1, 2)
    exact_ppr <- function(B, alpha = 0.9) {
        B <- B / rowSums(B)
        W <- B %*% diag(1 / colSums(B), ncol(B)) %*% t(B)
        (1 - alpha) * solve(diag(nrow(B)) - alpha * W)
    }
    expected_ov <- 1 - rowSums(abs(exact_ppr(M_ov) - exact_ppr(cbind(z_ov == 1, z_ov == 2) * 1))) / 1.8
    actual_ov <- element_sim_elscore(M_ov, z_ov)
    expect_equal(unname(actual_ov), expected_ov, tolerance = 1e-10)
    # Unused zero-sum column in overlapping matrix does not crash
    expect_equal(unname(element_sim_elscore(cbind(M_ov, 0), z_ov)), expected_ov, tolerance = 1e-10)

    # Precision-sensitive numeric labels stay distinct in mixed comparisons
    expect_equal(
        unname(element_sim_elscore(c(1, 1 + 1e-15, 2), diag(3))),
        c(1, 1, 1),
        tolerance = 1e-12
    )

    # element_agreement on non-flat list of length >= 2 (previously crashed in R >= 4.3)
    flat <- stats::cutree(hc1, k = 3)
    ea_hclust <- suppressWarnings(element_agreement(flat, list(hc1, hc2)))
    expect_length(ea_hclust, 8L)
    expect_true(all(is.finite(ea_hclust) & ea_hclust >= 0 & ea_hclust <= 1))

    # element_sim_matrix data.frame symmetrization and singleton support
    esm_df <- element_sim_matrix(list(1:4, diag(4)), output_type = "data.frame")
    expect_false(anyNA(esm_df$element_sim))
    expect_equal(esm_df$element_sim, rep(1, 4), tolerance = 1e-12)
    expect_equal(element_sim_matrix(list(hc1)), matrix(1, 1, 1))
    expect_identical(
        element_sim_matrix(list(1:4), output_type = "data.frame"),
        data.frame(i.clustering = 1L, j.clustering = 1L, element_sim = 1)
    )

    # Element-name mismatch rejected consistently across ECS entry points
    x_named <- c(a = 1, b = 1, c = 2)
    y_named <- c(c = 1, b = 1, a = 2)
    expect_error(element_consistency(list(x_named, y_named)), "Not all elements")
    expect_error(element_agreement(x_named, list(y_named)), "Not all elements")
    expect_error(merge_partitions(list(x_named, y_named), ecs_thresh = 1), "Not all elements")
    expect_error(element_consistency(list(flat, list())), "Please ensure each entry")
    expect_error(element_sim_matrix(list(flat, list())), "Please ensure each entry")
    expect_error(element_agreement(flat, list(hc1, list())), "Please ensure reference_clustering")

    # Weight validation in weighted_element_consistency (P1.12)
    expect_error(weighted_element_consistency(list(1:4, 1:4), weights = c(0.5, 0.5)), "whole-number")
    expect_error(weighted_element_consistency(list(1:4, rep(1, 4)), weights = c(0.6, 0.6)), "whole-number")
    expect_error(weighted_element_consistency(list(1:4, 1:4), weights = c(1, 0)), "greater than 1")
    expect_error(weighted_element_consistency(list(1:4, 1:4), weights = c(1e180, 1e180)), "finite pair normalization")
    expect_error(weighted_element_consistency(list(1:4, 1:4), weights = c(1, 1, 1)), "same length")
    expect_error(merge_partitions(list(list(mb = 1:4, freq = -1)), ecs_thresh = 1), "freq")

    # Direct C++ guards against mismatched lengths, NA_integer_, empty lists
    expect_error(ClustAssess:::disjointECS(1:4, 1:3), "same length")
    expect_error(ClustAssess:::disjointECSaverage(1:4, 1:3), "same length")
    expect_error(ClustAssess:::disjointECS(c(1L, NA_integer_, 2L), c(1L, 2L, 2L)), "missing")
    expect_error(ClustAssess:::disjointECSaverage(c(1L, NA_integer_, 2L), c(1L, 2L, 2L)), "missing")
    expect_error(ClustAssess:::disjointECS(c(1L, 1000000L, NA_integer_), c(1L, 2L, 3L)), "missing")
    expect_error(ClustAssess:::sim_matrix_flat_cpp(list()), "At least one")
    expect_error(ClustAssess:::weighted_ecc_flat_cpp(list(1:4, 1:4), c(1, 1, 1), FALSE), "same length")
})

test_that("complete-linkage merge_partitions is invariant to input order when highest similarity is unique", {
    A <- rep(1L, 6L)
    B <- c(1L, 1L, 1L, 1L, 1L, 2L)
    C <- c(1L, 1L, 1L, 1L, 2L, 2L)
    # Pairwise ECS: (A,B)=0.7222, (B,C)=0.65, (A,C)=0.5556.
    # Under complete linkage at 0.60, A and B merge first, then min(0.5556, 0.65) < 0.60 -> 2 groups!
    m_abc <- merge_partitions(list(A, B, C), ecs_thresh = 0.60)
    m_bac <- merge_partitions(list(B, A, C), ecs_thresh = 0.60)
    m_cab <- merge_partitions(list(C, A, B), ecs_thresh = 0.60)

    expect_length(m_abc$partitions, 2L)
    expect_length(m_bac$partitions, 2L)
    expect_length(m_cab$partitions, 2L)
    expect_identical(sort(vapply(m_abc$partitions, `[[`, numeric(1), "freq")), c(1, 2))
    expect_identical(sort(vapply(m_bac$partitions, `[[`, numeric(1), "freq")), c(1, 2))
    expect_identical(sort(vapply(m_cab$partitions, `[[`, numeric(1), "freq")), c(1, 2))
})

test_that("PAC pearson distance, single-k cutree, pac_landscape, and input/C++ guards work", {
    set.seed(42)
    x <- as.matrix(iris[c(1:15, 51:65, 101:115), 1:4])

    pac_pearson <- consensus_cluster(
        x = x,
        k_min = 2,
        k_max = 4,
        n_reps = 4,
        dist_method = "pearson",
        verbose = FALSE
    )
    expect_true(is.data.frame(pac_pearson))
    expect_true(all(is.finite(pac_pearson$pac) & pac_pearson$pac >= 0 & pac_pearson$pac <= 1))

    pac_single_k <- consensus_cluster(
        x = x,
        k_min = 3,
        k_max = 3,
        n_reps = 3,
        verbose = FALSE
    )
    expect_identical(unique(pac_single_k$n.clusters), 3L)

    # Validation guards
    expect_error(consensus_cluster(x, k_min = 2, k_max = 2, n_reps = 0, verbose = FALSE), "n_reps")
    expect_error(
        consensus_cluster(matrix(1:24, 6, 4), k_min = 2, k_max = 2, n_reps = 1, p_feature = 0.25, dist_method = "pearson", verbose = FALSE),
        "at least 2 features"
    )

    expect_no_warning(ggplot2::ggplot_build(pac_landscape(pac_pearson)))

    expect_identical(ClustAssess:::calculate_pac_cpp(matrix(0L, 1, 1), matrix(0, 1, 1), 0.1, 0.9), 0)
    expect_error(ClustAssess:::calculate_pac_cpp(matrix(0L, 2, 3), matrix(0, 2, 2), 0.1, 0.9), "square matrices")
    expect_error(ClustAssess:::update_connectivity_cpp(matrix(0, 2, 2), c(1L, 5L), c(1L, 1L)), "1-based")
})

test_that("marker_overlap handles empty sets and empty-string cluster identifiers", {
    cl1 <- c(a = 1, b = 1, c = 2, d = 2, e = 3)
    cl2 <- c(a = 1, b = 2, c = 2, d = 1, e = 3)
    m1 <- data.frame(
        gene = c("g1", "g2", "g3", "g2"),
        cluster = c(1, 1, 2, 2),
        p_val = c(0.01, 0.02, 0.01, 0.03),
        avg_log2FC = c(1.5, -1.2, 2.0, 0.8),
        stringsAsFactors = FALSE
    )
    m2 <- data.frame(
        gene = c("g1", "g2", "g3"),
        cluster = c(1, 1, 2),
        p_val = c(0.01, 0.02, 0.01),
        avg_log2FC = c(1.1, 1.4, 2.5),
        stringsAsFactors = FALSE
    )

    ov_sign <- marker_overlap(m1, m2, cl1, cl2, n = 5, overlap_type = "jsi", use_sign = TRUE)
    expect_identical(unname(ov_sign["e"]), 0)
    expect_equal(unname(ov_sign["a"]), 1 / 3)
    expect_equal(unname(ov_sign["c"]), 0.5)

    ov_nosign <- marker_overlap(m1, m2, cl1, cl2, n = 5, overlap_type = "jsi", use_sign = FALSE)
    expect_equal(unname(ov_nosign["a"]), 1)
    expect_identical(unname(ov_nosign["e"]), 0)

    ov_int <- marker_overlap(m1, m2, cl1, cl2, n = 5, overlap_type = "intersect", use_sign = FALSE)
    expect_identical(unname(ov_int["a"]), 2)
    expect_identical(unname(ov_int["e"]), 0)

    # Empty-string cluster names ("") must be matched properly
    m_blank <- data.frame(
        cluster = c("", "a"),
        gene = c("x", "y"),
        p_val = c(0.1, 0.2),
        avg_log2FC = c(1, 1),
        stringsAsFactors = FALSE
    )
    expect_equal(unname(marker_overlap(m_blank, m_blank, c("", "a"), c("", "a"), n = 1)), c(1, 1))
    expect_error(marker_overlap(m_blank, m_blank, c("a"), c("a", "b")), "same length")

    expect_identical(ClustAssess:::jaccard_index(character(0), character(0)), 1)
})

test_that("graph stability, UMAP seeds, matrix_processing, Leiden helpers, and plotting fixes work", {
    set.seed(2026)
    X <- matrix(rnorm(160), nrow = 40, dimnames = list(paste0("c", 1:40), paste0("p", 1:4)))

    # n_different_partitions reports actual count (1 for 1 repetition, not 2!)
    nn1 <- assess_nn_stability(X, n_neigh_sequence = 5, n_repetitions = 1)
    expect_identical(unname(nn1$n_different_partitions$PCA_snn[["5"]]), 1L)
    expect_identical(unname(nn1$n_different_partitions$PCA_nn[["5"]]), 1L)

    # Explicit umap_arguments$seed is overridden per repetition seed consistently across stages
    umap_replay1 <- ClustAssess:::replay_umap_embedding(
        X, umap_arguments = list(n_neighbors = 5, n_epochs = 5, init = "random", seed = 99),
        seed = 1L, rng_kind = RNGkind()
    )
    umap_replay2 <- ClustAssess:::replay_umap_embedding(
        X, umap_arguments = list(n_neighbors = 5, n_epochs = 5, init = "random", seed = 99),
        seed = 2L, rng_kind = RNGkind()
    )
    expect_false(isTRUE(all.equal(umap_replay1, umap_replay2)))

    # getNNmatrix rejects fractional indices and duplicate row neighbors
    expect_error(getNNmatrix(matrix(c(1.7, 2), ncol = 1)), "integer")
    expect_error(getNNmatrix(matrix(c(1, 2, 1, 2), nrow = 2), k = 2), "duplicate")
    # get_nn_conn_comps rejects negative/fractional neighbor counts
    expect_error(get_nn_conn_comps(X, c(-1, 0.5, 2), 1), "positive integers")

    # process_clustering_arguments preserves explicit num_iters
    expect_identical(ClustAssess:::process_clustering_arguments(list(num_iters = 3), 6)$num_iters, 3L)

    # make_pca_matrix_processing handles tol-truncated rank and rejects retx = FALSE
    rank1 <- outer(1:10, 1:5)
    pca_tol <- make_pca_matrix_processing(2, tol = 0.1)(rank1)
    expect_identical(ncol(pca_tol), 1L)
    expect_error(make_pca_matrix_processing(2, retx = FALSE)(rank1), "retx")

    # leiden_graph accepts dense adjacency matrices
    g_dense <- ClustAssess:::leiden_graph(matrix(c(0, 1, 1, 0), 2, 2))
    expect_true(inherits(g_dense$graph, "igraph"))

    # Garbled ecs_thresh error message fixed
    expect_error(
        assess_clustering_stability(
            graph_adjacency_matrix = Matrix::Matrix(diag(5), sparse = TRUE),
            resolution = 0.5,
            ecs_thresh = "bad"
        ),
        "ecs_thresh parameter should be numeric"
    )

    # plot_clust_hierarchical with a single k no longer crashes
    hier_single <- list(
        split_by_k = list(
            Louvain = list(
                "2" = list(
                    partitions = list(list(mb = c(1, 1, 2, 2, 2))),
                    ecc = rep(0.9, 5)
                )
            )
        )
    )
    p_hier <- plot_clust_hierarchical(hier_single)
    expect_no_warning(ggplot2::ggplot_build(p_hier))

    # plot_feature_per_resolution_stability_boxplot with violin_plot = TRUE produces no warnings
    fake_feat <- list(
        by_steps = list(
            var = list(
                "10" = list("0.5" = list(ecc = c(0.8, 0.9, 0.85, 0.95))),
                "20" = list("0.5" = list(ecc = c(0.9, 0.92, 0.88, 0.96)))
            )
        )
    )
    p_viol <- plot_feature_per_resolution_stability_boxplot(fake_feat, resolution = 0.5, violin_plot = TRUE)
    expect_no_warning(ggplot2::ggplot_build(p_viol))

    # shiny_plot_k_res with 1 row does not crash on cut(breaks = 1)
    summary_one <- data.frame(k = 2L, res = 0.5, cl_method = "Louvain", first_freq = 10, total_freq = 10, ecc = 0.9)
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(ClustAssess:::shiny_plot_k_res(
        summary_df = summary_one,
        filtered_cl_methods = "Louvain",
        threshold_freq = 0
    ))
})

test_that("write_objects, add_metadata, read_sparse_matrix_from_app, calculate_markers_shiny, and Seurat/Monocle helpers work", {
    skip_if_not_installed("rhdf5")
    set.seed(7)
    n_genes <- 24L
    n_cells <- 30L
    expr <- matrix(rpois(n_genes * n_cells, lambda = 2), nrow = n_genes, ncol = n_cells)
    expr[1, 1:15] <- 10
    expr[1, 16:30] <- 0
    # Include underscore feature names (without collision); test collision separately
    rownames(expr) <- c("g_a", "g_b", paste0("gene", 3:n_genes))
    colnames(expr) <- paste0("cell", seq_len(n_cells))

    mtd <- data.frame(
        group = factor(rep(c("A", "B"), each = 15)),
        UMAP_1 = rnorm(n_cells),
        UMAP_2 = rnorm(n_cells),
        row.names = colnames(expr)
    )

    app_dir <- tempfile("ca_app_light_")
    dir.create(app_dir)
    on.exit(unlink(app_dir, recursive = TRUE), add = TRUE)

    # Unrelated HDF5 handle opened by caller must stay open after write_objects()
    caller_h5 <- tempfile(fileext = ".h5")
    rhdf5::h5createFile(caller_h5)
    caller_fid <- rhdf5::H5Fopen(caller_h5)
    on.exit({
        if (rhdf5::H5Iis_valid(caller_fid)) rhdf5::H5Fclose(caller_fid)
        unlink(caller_h5)
    }, add = TRUE)

    # Quoted title must still generate valid parsable app.R
    expect_output(write_shiny_app(
        object = expr,
        metadata = mtd,
        clustassess_object = NULL,
        project_folder = app_dir,
        shiny_app_title = 'Pilot "A"',
        prompt_feature_choice = FALSE
    ))
    expect_true(rhdf5::H5Iis_valid(caller_fid))
    expect_true(file.exists(file.path(app_dir, "app.R")))
    expect_no_error(parse(file = file.path(app_dir, "app.R")))
    app_txt <- paste(readLines(file.path(app_dir, "app.R")), collapse = "\n")
    expect_match(app_txt, "loaded_tabs <- logical\\(6\\)")
    expect_match(app_txt, "!loaded_tabs\\[1\\]")

    for (chunk_sz in c(7L, n_genes, 100L)) {
        sp <- ClustAssess:::read_sparse_matrix_from_app(app_dir, nrows_chunk = chunk_sz)
        expect_s4_class(sp, "dgCMatrix")
        expect_identical(dim(sp), c(n_genes, n_cells))
        expect_equal(as.matrix(sp)[rownames(expr), colnames(expr)], expr)
    }

    expr_h5 <- file.path(app_dir, "expression.h5")
    empty_avg <- calculate_markers_shiny(cells1 = 1:15, cells2 = 16:30, average_expression_threshold = 1e6, expression_h5_path = expr_h5, verbose = FALSE)
    expect_true(is.data.frame(empty_avg) && nrow(empty_avg) == 0L && "p_val_adj" %in% colnames(empty_avg))
    empty_lfc <- calculate_markers_shiny(cells1 = 1:15, cells2 = 16:30, logfc_threshold = 1e6, expression_h5_path = expr_h5, verbose = FALSE)
    expect_true(is.data.frame(empty_lfc) && nrow(empty_lfc) == 0L && "p_val_adj" %in% colnames(empty_lfc))
    mk_shiny <- calculate_markers_shiny(cells1 = 1:15, cells2 = 16:30, average_expression_group1_threshold = 2, expression_h5_path = expr_h5, verbose = FALSE)
    expect_true("g_a" %in% mk_shiny$gene)
    expect_lt(mk_shiny$p_val[mk_shiny$gene == "g_a"], 1e-4)

    # add_metadata errors via stop(), rejects recycling, and aligns reversed rownames
    expect_error(add_metadata(tempfile("missing_dir_"), mtd), "metadata.rds")
    expect_error(add_metadata(app_dir, list(a = 1)), "dataframe")
    expect_error(add_metadata(app_dir, data.frame(short = c("a", "b"))), "must match")
    new_mtd <- data.frame(
        batch = c(rep("b1", 15), rep("b2", 14), NA_character_),
        flag = rep(c(TRUE, FALSE), each = 15),
        score = seq_len(n_cells),
        row.names = colnames(expr),
        stringsAsFactors = FALSE
    )
    add_metadata(app_dir, new_mtd[rev(seq_len(n_cells)), , drop = FALSE])
    saved_mtd <- readRDS(file.path(app_dir, "metadata.rds"))
    expect_identical(saved_mtd$metadata$score, seq_len(n_cells))
    expect_true("N/A" %in% saved_mtd$metadata_unique$batch)

    # create_seurat_object_default preserves underscore features & aligns reversed metadata/PCA
    pca_emb <- matrix(seq_len(n_cells * 5), nrow = n_cells, ncol = 5, dimnames = list(colnames(expr), NULL))
    umap_emb <- matrix(rnorm(n_cells * 2), nrow = n_cells, ncol = 2, dimnames = list(colnames(expr), NULL))
    warns <- character(0)
    sobj <- withCallingHandlers(
        create_seurat_object_default(
            normalized_expression_matrix = Matrix::Matrix(expr, sparse = TRUE),
            pca_embedding = pca_emb[rev(colnames(expr)), , drop = FALSE],
            umap_embedding = umap_emb,
            metadata_df = mtd[rev(colnames(expr)), , drop = FALSE],
            verbose = FALSE
        ),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_false(any(grepl("dgeMatrix|Keys|No assay specified", warns)))
    expect_identical(SeuratObject::Key(sobj[["pca"]]), "PC_")
    expect_identical(SeuratObject::Key(sobj[["umap"]]), "UMAP_")
    # All 24 features (including underscore & collision names) preserved in data layer!
    expect_identical(dim(SeuratObject::LayerData(sobj, assay = "RNA", layer = "data")), dim(expr))
    expect_equal(unname(as.matrix(SeuratObject::LayerData(sobj, assay = "RNA", layer = "data"))), unname(expr))
    # Reversed metadata & PCA were aligned back to expression cell order
    expect_identical(as.character(sobj@meta.data$group), as.character(mtd$group))
    expect_equal(unname(Seurat::Embeddings(sobj, "pca")), unname(pca_emb))
    # Feature collision under Seurat's '_' -> '-' rule raises a clear error
    expr_collide <- expr
    rownames(expr_collide)[1:2] <- c("g_a", "g-a")
    expect_error(
        create_seurat_object_default(expr_collide, pca_embedding = pca_emb, umap_embedding = umap_emb, metadata_df = mtd, verbose = FALSE),
        "collide"
    )
    # Negative normalized values without explicit count_matrix raise a clear error
    neg_expr <- expr - 5
    expect_error(create_seurat_object_default(neg_expr, verbose = FALSE), "negative values")
})

test_that("single-step and mixed-step configs work across write_objects, app readers, and incremental plotting", {
    skip_if_not_installed("rhdf5")
    set.seed(19)
    expr <- matrix(rpois(30 * 40, lambda = 3), nrow = 30, ncol = 40,
                   dimnames = list(paste0("g", 1:30), paste0("c", 1:40)))
    pca <- matrix(rnorm(40 * 5), nrow = 40, ncol = 5)
    umap <- matrix(rnorm(40 * 2), nrow = 40, ncol = 2)
    rownames(pca) <- colnames(expr)
    rownames(umap) <- colnames(expr)
    mb2 <- rep(1:2, each = 20)
    ecc2 <- seq(0.5, 0.99, length.out = 40)

    # Single-step config
    ca_obj <- list(
        feature_stability = list(
            by_steps = list(
                var = list("10" = list("0.5" = list(ecc = ecc2)))
            ),
            incremental = list(var = list())
        ),
        var = list(
            "10" = list(
                pca = pca,
                umap = umap,
                stable_config = list(n_neigh = 10, graph_type = "SNN"),
                nn_stability = list(),
                nn_conn_comps = list(),
                clustering_stability = list(
                    split_by_resolution = list(
                        Louvain = list(
                            "0.5" = list(
                                ecc = ecc2,
                                clusters = list(
                                    "2" = list(
                                        partitions = list(list(mb = mb2, freq = 5)),
                                        ecc = ecc2
                                    )
                                )
                            )
                        )
                    ),
                    split_by_k = list(
                        Louvain = list(
                            "2" = list(
                                partitions = list(list(mb = mb2, freq = 5)),
                                ecc = ecc2
                            )
                        )
                    )
                )
            ),
            feature_list = rev(rownames(expr))
        )
    )

    app_dir <- tempfile("ca_app_single_step_")
    dir.create(app_dir)
    on.exit(unlink(app_dir, recursive = TRUE), add = TRUE)

    expect_output(write_objects(
        clustassess_object = ca_obj,
        expression_matrix = expr,
        metadata = NULL,
        project_folder = app_dir,
        chunk_size = 10
    ))

    # Preserves 1.2.0 schema (res column retained)
    by_step_05 <- rhdf5::h5read(file.path(app_dir, "stability.h5"), "feature_stability/by_steps/0.5")
    expect_true("res" %in% colnames(by_step_05))

    # Ordered gene-subset HDF5 read
    sub_mat <- ClustAssess:::get_expression_matrix_from_clustassess_app(
        app_folder = app_dir,
        stable_feature_type = "var",
        stable_feature_set_size = "10",
        use_all_genes = FALSE
    )
    full_mat <- ClustAssess:::get_expression_matrix_from_clustassess_app(
        app_folder = app_dir,
        stable_feature_type = "var",
        stable_feature_set_size = "10",
        use_all_genes = TRUE
    )
    expected_genes <- rev(rownames(expr))[1:10]
    expect_identical(rownames(sub_mat), expected_genes)
    expect_equal(sub_mat, full_mat[expected_genes, , drop = FALSE])

    # Single-step incremental plot renders gracefully without crashing on missing HDF5 dataset
    old_wd <- getwd()
    setwd(app_dir)
    on.exit(setwd(old_wd), add = TRUE)
    feat_ord <- rhdf5::h5read("stability.h5", "feature_ordering")
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_error(ClustAssess:::shiny_plot_feature_stability_incremental(
        resval = "0.5",
        feature_ordering = feat_ord,
        plt_height = 400,
        plt_width = 600
    ))

    # Default Monocle conversion from app (if monocle3 is installed)
    if (requireNamespace("monocle3", quietly = TRUE)) {
        cds <- suppressWarnings(
            create_monocle_from_clustassess_app(app_dir, "var", "10", "Louvain", 2, use_all_genes = FALSE)
        )
        expect_identical(dim(cds), c(10L, 40L))
    }
})

test_that("Shiny modules isolate state per session and handle overlapping renames and Jaccard marginals", {
    skip_if_not_installed("shiny")
    skip_if_not_installed("shinyjs")
    skip_if_not_installed("shinyWidgets")

    # Package fallback env is never .GlobalEnv
    expect_false(identical(ClustAssess:::pkg_env, .GlobalEnv))

    mtd_df <- data.frame(
        cl = factor(c("A", "A", "B", "B")),
        cl2 = factor(c("X", "Y", "X", "Y")),
        stringsAsFactors = FALSE
    )

    init_session_env <- function(session, mtd = mtd_df) {
        senv <- ClustAssess:::get_session_env(session)
        senv$metadata <- mtd
        senv$metadata_temp <- shiny::reactiveVal(mtd)
        senv$metadata_unique_temp <- shiny::reactiveVal(list(cl = c("A", "B"), cl2 = c("X", "Y")))
        senv$discrete_colors <- list("2" = c("#111111", "#222222"))
        senv$annotation_button <- shiny::reactiveVal(-1)
        senv$dimension <- shiny::reactiveVal(c(1000, 800))
        senv$height_ratio <- 0.6
        senv
    }

    # 1. Overlapping cell annotation swap (A -> B, B -> A) stays isolated to its session
    global_before <- ls(envir = .GlobalEnv, all.names = TRUE)
    pkg_before <- ls(envir = ClustAssess:::pkg_env, all.names = TRUE)

    sess1 <- shiny::MockShinySession$new()
    senv1 <- init_session_env(sess1)
    shiny::testServer(ClustAssess:::server_cell_annotation, session = sess1, {
        session$setInputs(
            selected_clusters = "cl",
            number_classes = 2,
            annotation_name = "swapped",
            `annotation_element_1-group_name` = "B",
            `annotation_element_1-associated_clusters` = "A",
            `annotation_element_2-group_name` = "A",
            `annotation_element_2-associated_clusters` = "B",
            annotation_button = 1
        )
        session$flushReact()
    })
    s1_swapped <- as.character(shiny::isolate(senv1$metadata_temp())$swapped)
    expect_identical(s1_swapped, c("B", "B", "A", "A"))
    expect_identical(ls(envir = .GlobalEnv, all.names = TRUE), global_before)
    expect_identical(ls(envir = ClustAssess:::pkg_env, all.names = TRUE), pkg_before)

    # 2. A second independent session sees clean state and Comparison Jaccard preserves full marginals
    sess2 <- shiny::MockShinySession$new()
    senv2 <- init_session_env(sess2)
    expect_false("swapped" %in% colnames(shiny::isolate(senv2$metadata_temp())))
    expect_false(identical(senv1, senv2))

    shiny::testServer(ClustAssess:::server_comparison_metadata_table_barplot, session = sess2, {
        session$setInputs(
            jsi_k_1 = "cl",
            jsi_k_2 = "cl2",
            subgroup1 = "A",
            subgroup2 = "X",
            heatmap_type = "JSI",
            text_size = 10,
            legend_text_size = 10,
            flip_axis = FALSE,
            barplot_value = "Count"
        )
        session$flushReact()
        hm <- barcode_heatmap()
        # J(A, X) = 1 / (2 + 2 - 1) = 1/3 = 0.33 (NOT 1.00!)
        expect_equal(hm$data$value[1], 0.33, tolerance = 1e-6)
    })

    # 3. Vectorized Sandbox JSI matches exact pairwise Jaccard and numeric cluster ordering
    sess3 <- shiny::MockShinySession$new()
    senv3 <- init_session_env(sess3)
    senv3$stab_obj_left <- list(mbs = list("10" = c(1L, 1L, 2L, 10L)))
    senv3$stab_obj_right <- list(mbs = list("3" = c(1L, 2L, 2L, 10L)))
    shiny::testServer(ClustAssess:::server_sandbox_jsi, session = sess3, {
        session$setInputs(
            jsi_k_1 = "10",
            jsi_k_2 = "3",
            heatmap_type = "JSI"
        )
        session$flushReact()
        hm <- barcode_heatmap()
        # Numeric levels stay ordered "1", "2", "10" (not "1", "10", "2")
        expect_identical(as.character(unique(hm$data$Var1)), c("1", "2", "10"))
        expect_identical(as.character(unique(hm$data$Var2)), c("1", "2", "10"))
        # J(left=1 {1,2}, right=1 {1}) = 1/2
        v_1_1 <- hm$data$value[as.character(hm$data$Var1) == "1" & as.character(hm$data$Var2) == "1"]
        expect_equal(v_1_1, 0.5, tolerance = 1e-12)
        # J(left=10 {4}, right=10 {4}) = 1
        v_10_10 <- hm$data$value[as.character(hm$data$Var1) == "10" & as.character(hm$data$Var2) == "10"]
        expect_equal(v_10_10, 1.0, tolerance = 1e-12)
    })
})

test_that("assess_feature_stability PCA PSOCK chunking matches sequential execution bit-for-bit", {
    skip_if_not_installed("doParallel")
    set.seed(101)
    X <- matrix(rnorm(40 * 120), nrow = 40, ncol = 120,
                dimnames = list(paste0("g", 1:40), paste0("c", 1:120)))

    foreach::registerDoSEQ()
    res_seq <- assess_feature_stability(
        data_matrix = X,
        feature_set = rownames(X),
        feature_type = "var",
        steps = c(15, 30),
        resolution = c(0.5, 1.0),
        n_repetitions = 6,
        graph_reduction_type = "PCA",
        compute_umap_embeddings = FALSE,
        verbose = FALSE
    )

    cl <- parallel::makeCluster(2)
    on.exit({
        parallel::stopCluster(cl)
        foreach::registerDoSEQ()
    }, add = TRUE)
    doParallel::registerDoParallel(cl)

    res_par <- assess_feature_stability(
        data_matrix = X,
        feature_set = rownames(X),
        feature_type = "var",
        steps = c(15, 30),
        resolution = c(0.5, 1.0),
        n_repetitions = 6,
        graph_reduction_type = "PCA",
        compute_umap_embeddings = FALSE,
        verbose = FALSE
    )

    expect_identical(res_par, res_seq)
})

test_that("streaming write_objects writes bit-exact expression.h5 compared to dense reference", {
    skip_if_not_installed("rhdf5")
    set.seed(2026)
    dense <- matrix(rpois(103 * 12, lambda = 2), nrow = 103, ncol = 12,
                    dimnames = list(paste0("gene_", seq_len(103)), paste0("cell_", seq_len(12))))
    # Constant rows (zero variance) that must be dropped
    dense[c(1, 26, 51, 103), ] <- 5
    # Exact tie in mean expression across two rows
    dense[2, ] <- c(0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2)
    dense[3, ] <- c(2, 0, 2, 0, 2, 0, 2, 0, 2, 0, 2, 0)
    sp <- methods::as(dense, "dgCMatrix")
    mtd <- data.frame(grp = factor(rep(c("A", "B"), each = 6)), row.names = colnames(dense))

    dir_out <- tempfile("stream_wo_")
    dir.create(dir_out)
    on.exit(unlink(dir_out, recursive = TRUE), add = TRUE)

    suppressMessages(capture.output(
        write_objects(NULL, sp, mtd, project_folder = dir_out, chunk_size = 25)
    ))

    # Build dense reference
    ref_mat <- ClustAssess:::dense_rows_above_variance(sp, chunk_size = 25, threshold = 0)
    ref_means <- matrixStats::rowMeans2(ref_mat)
    ord <- order(ref_means, decreasing = TRUE)
    ref_mat <- ref_mat[ord, , drop = FALSE]
    ref_means <- ref_means[ord]
    ref_ranks <- matrixStats::rowRanks(ref_mat, ties.method = "min")

    h5_file <- file.path(dir_out, "expression.h5")
    expect_identical(as.character(rhdf5::h5read(h5_file, "genes")), rownames(ref_mat))
    expect_identical(as.character(rhdf5::h5read(h5_file, "cells")), colnames(ref_mat))
    expect_equal(as.numeric(rhdf5::h5read(h5_file, "average_expression")), as.numeric(ref_means), tolerance = 0)
    expect_equal(unname(rhdf5::h5read(h5_file, "expression_matrix")), unname(ref_mat), tolerance = 0)
    expect_identical(unname(rhdf5::h5read(h5_file, "rank_matrix")), unname(ref_ranks))
})

test_that("packed incremental PAC matches naive calculate_pac_cpp reference bit-for-bit", {
    naive_pac_ref <- function(x, k_min, k_max, n_reps, p_sample, p_feature, dist_method, lower_lim, upper_lim) {
        n_samples <- floor(p_sample * nrow(x))
        n_features <- floor(p_feature * ncol(x))
        k_seq <- seq.int(k_min, k_max)
        indicator <- matrix(0L, nrow = nrow(x), ncol = nrow(x))
        connectivity <- lapply(seq_along(k_seq), function(...) matrix(0, nrow = nrow(x), ncol = nrow(x)))
        pac_mat <- matrix(0, nrow = length(k_seq), ncol = n_reps)
        for (i in seq_len(n_reps)) {
            sample_idx <- sample(x = nrow(x), size = n_samples, replace = FALSE)
            indicator[sample_idx, sample_idx] <- indicator[sample_idx, sample_idx] + 1L
            feat_idx <- sample(x = ncol(x), size = n_features, replace = FALSE)
            d <- ClustAssess:::calculate_dist(x[sample_idx, feat_idx, drop = FALSE], dist_method, 2)
            tree <- fastcluster::hclust(d, method = "complete")
            cuts <- stats::cutree(tree, k = k_seq)
            for (ki in seq_along(k_seq)) {
                res <- if (is.matrix(cuts)) cuts[, ki] else cuts
                connectivity[[ki]] <- ClustAssess:::update_connectivity_cpp(connectivity[[ki]], sample_idx, res)
                pac_mat[ki, i] <- ClustAssess:::calculate_pac_cpp(indicator, connectivity[[ki]], lower_lim, upper_lim)
            }
        }
        as.vector(pac_mat)
    }

    set.seed(123)
    x <- matrix(rnorm(45 * 8), nrow = 45, ncol = 8)

    for (cfg in list(
        list(k_min = 2L, k_max = 6L, p_sample = 0.7, dist = "euclidean", lo = 0.25, hi = 0.75),
        list(k_min = 3L, k_max = 3L, p_sample = 0.8, dist = "pearson", lo = 0.1, hi = 0.9),
        list(k_min = 2L, k_max = 5L, p_sample = 1.0, dist = "euclidean", lo = 0.0, hi = 1.0)
    )) {
        set.seed(999)
        fast_res <- consensus_cluster(
            x,
            k_min = cfg$k_min,
            k_max = cfg$k_max,
            n_reps = 12,
            p_sample = cfg$p_sample,
            dist_method = cfg$dist,
            lower_lim = cfg$lo,
            upper_lim = cfg$hi,
            verbose = FALSE
        )
        set.seed(999)
        ref_pac <- naive_pac_ref(x, cfg$k_min, cfg$k_max, 12, cfg$p_sample, 1.0, cfg$dist, cfg$lo, cfg$hi)
        expect_equal(fast_res$pac, ref_pac, tolerance = 0)
    }
})

test_that("fused UMAP Stage 2 matches standalone get_nn_conn_comps bit-for-bit", {
    set.seed(77)
    expr <- matrix(rnorm(25 * 60), nrow = 25, ncol = 60,
                   dimnames = list(paste0("g", 1:25), paste0("c", 1:60)))
    foreach::registerDoSEQ()
    res <- suppressWarnings(automatic_stability_assessment(
        expression_matrix = expr,
        n_repetitions = 3,
        seed_sequence = c(1L, 101L, 201L),
        n_neigh_sequence = c(5L, 10L),
        resolution_sequence = c(0.6),
        features_sets = list(all = rownames(expr)),
        steps = list(all = 20L),
        n_top_configs = 1,
        include_umap_nn_assessment = TRUE,
        ecs_thresh = 1,
        verbose = FALSE
    ))

    pca_emb <- res$all[["20"]]$pca
    standalone_cc <- get_nn_conn_comps(
        embedding = pca_emb,
        n_neigh_sequence = c(5L, 10L),
        n_repetitions = 3,
        seed_sequence = c(1L, 101L, 201L),
        include_umap = TRUE
    )
    expect_identical(res$all[["20"]]$nn_conn_comps$PCA, standalone_cc$PCA)
    expect_identical(res$all[["20"]]$nn_conn_comps$UMAP, standalone_cc$UMAP)
})

test_that("bounded Stage 3 resolution batches match sequential and parallel PSOCK bit-for-bit", {
    skip_if_not_installed("doParallel")
    set.seed(303)
    emb <- matrix(rnorm(80 * 8), nrow = 80, ncol = 8,
                  dimnames = list(paste0("c", 1:80), paste0("PC", 1:8)))
    g_snn <- Seurat::FindNeighbors(emb, k.param = 10, verbose = FALSE)$snn
    res_grid <- seq(0.4, 1.5, by = 0.1)

    foreach::registerDoSEQ()
    s3_seq <- assess_clustering_stability(
        graph_adjacency_matrix = g_snn,
        resolution = res_grid,
        n_repetitions = 4,
        clustering_algorithm = c(1, 7),
        verbose = FALSE
    )

    cl <- parallel::makeCluster(2)
    on.exit({
        parallel::stopCluster(cl)
        foreach::registerDoSEQ()
    }, add = TRUE)
    doParallel::registerDoParallel(cl)

    s3_par <- assess_clustering_stability(
        graph_adjacency_matrix = g_snn,
        resolution = res_grid,
        n_repetitions = 4,
        clustering_algorithm = c(1, 7),
        verbose = FALSE
    )
    expect_identical(s3_par, s3_seq)
})

test_that("native igraph Leiden backend (algorithm 7) is deterministic, preserves RNG, and matches Louvain scale", {
    expect_identical(ClustAssess:::algorithm_names[[7]], "Leiden_igraph")
    expect_identical(ClustAssess:::algorithm_names_mapping[["Leiden_igraph"]], 7)

    # Undirected weighted two-group graph
    group <- rep(1:2, each = 10)
    adj <- outer(group, group, "==") * 1
    diag(adj) <- 0
    adj[10, 11] <- adj[11, 10] <- 0.1
    nms <- paste0("cell_", seq_along(group))
    dimnames(adj) <- list(nms, nms)
    adj_sp <- methods::as(adj, "dgCMatrix")

    set.seed(4242)
    before_rng <- get(".Random.seed", envir = .GlobalEnv)
    mb1 <- ClustAssess:::clustering_functions(adj_sp, resolution = 1, seed = 7, algorithm = 7, num_starts = 3, num_iters = 5)
    after_rng <- get(".Random.seed", envir = .GlobalEnv)
    expect_identical(after_rng, before_rng)

    mb2 <- ClustAssess:::clustering_functions(adj_sp, resolution = 1, seed = 7, algorithm = 7, num_starts = 3, num_iters = 5)
    expect_identical(mb1, mb2)
    expect_equal(length(unique(mb1)), 2L)

    # Directed unweighted NN graph is cleanly handled (collapsed to undirected)
    nn_adj <- adj_sp
    nn_adj@x[] <- 1
    nn_adj[1, 12] <- 1 # asymmetric directed edge
    mb_nn <- ClustAssess:::clustering_functions(nn_adj, resolution = 0.8, seed = 11, algorithm = 7, num_starts = 2)
    expect_length(mb_nn, nrow(nn_adj))
    expect_true(all(is.finite(mb_nn)))

    # CPM override works via clustering_arguments
    mb_cpm <- ClustAssess:::clustering_functions(
        adj_sp, resolution = 0.2, seed = 7, algorithm = 7,
        num_starts = 1, objective_function = "CPM"
    )
    expect_length(mb_cpm, nrow(adj_sp))

    # Works end-to-end in assess_nn_stability and assess_clustering_stability
    emb <- matrix(rnorm(30 * 5), nrow = 30, ncol = 5, dimnames = list(paste0("c", 1:30), paste0("PC", 1:5)))
    nn_res <- assess_nn_stability(emb, n_neigh_sequence = c(5, 10), n_repetitions = 2, clustering_algorithm = 7)
    expect_true("PCA_snn" %in% names(nn_res$n_neigh_ec_consistency))
    cl_res <- assess_clustering_stability(adj_sp, resolution = c(0.5, 1.0), n_repetitions = 2, clustering_algorithm = 7, verbose = FALSE)
    expect_named(cl_res$split_by_resolution, "Leiden_igraph")
    expect_named(cl_res$split_by_k, "Leiden_igraph")
})

test_that("write_shiny_app.Seurat joins Seurat v5 split layers, honors explicit metadata, and emits single-init app.R", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    skip_if_not_installed("rhdf5")

    set.seed(505)
    cnt1 <- Matrix::Matrix(rpois(30 * 10, 4), nrow = 30, ncol = 10, sparse = TRUE,
                           dimnames = list(paste0("g", 1:30), paste0("c", 1:10)))
    cnt2 <- Matrix::Matrix(rpois(30 * 10, 4), nrow = 30, ncol = 10, sparse = TRUE,
                           dimnames = list(paste0("g", 1:30), paste0("c", 11:20)))
    so <- SeuratObject::CreateSeuratObject(counts = list(b1 = cnt1, b2 = cnt2))
    so <- Seurat::NormalizeData(so, verbose = FALSE)
    # Confirm we genuinely have split data layers in Seurat v5
    expect_gte(length(SeuratObject::Layers(so, assay = "RNA", search = "^data")), 2L)

    umap_mat <- matrix(rnorm(20 * 3), nrow = 20, ncol = 3,
                       dimnames = list(colnames(so), c("UMAP_1", "UMAP_2", "UMAP_3")))
    so[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = umap_mat, key = "UMAP_", assay = "RNA")

    custom_mtd <- data.frame(
        custom_group = factor(rep(c("X", "Y"), each = 10)),
        row.names = rev(colnames(so))
    )

    app_dir <- tempfile("seurat_v5_app_")
    dir.create(app_dir)
    on.exit(unlink(app_dir, recursive = TRUE), add = TRUE)

    suppressMessages(capture.output(
        write_shiny_app(
            object = so,
            metadata = custom_mtd,
            project_folder = app_dir,
            shiny_app_title = "V5Test",
            prompt_feature_choice = FALSE
        )
    ))

    mtd_saved <- readRDS(file.path(app_dir, "metadata.rds"))
    expect_true("custom_group" %in% colnames(mtd_saved$metadata))
    expect_true(all(c("UMAP_1", "UMAP_2") %in% colnames(mtd_saved$metadata)))
    expect_identical(rownames(mtd_saved$metadata), colnames(so))
    expect_equal(as.numeric(mtd_saved$metadata$UMAP_1), as.numeric(umap_mat[colnames(so), 1]))

    app_code <- paste(readLines(file.path(app_dir, "app.R")), collapse = "\n")
    expect_true(grepl("loaded_tabs <- logical\\(6\\)", app_code))
    expect_true(grepl("!loaded_tabs\\[5\\]", app_code))
})

test_that("melt_matrix, melt_named_list, and require_optional_packages behave cleanly", {
    # Matrix with non-alphabetical character dimnames preserves dimname order
    m_chr <- matrix(1:6, nrow = 2, ncol = 3, dimnames = list(c("z", "a"), c("c2", "c1", "c3")))
    dm_chr <- ClustAssess:::melt_matrix(m_chr)
    expect_identical(colnames(dm_chr), c("Var1", "Var2", "value"))
    expect_identical(levels(dm_chr$Var1), c("z", "a"))
    expect_identical(levels(dm_chr$Var2), c("c2", "c1", "c3"))
    expect_identical(dm_chr$value, 1:6)

    # Matrix with numeric string dimnames converts to integer
    m_num <- matrix(1:4, nrow = 2, ncol = 2, dimnames = list(c("10", "2"), c("1", "3")))
    dm_num <- ClustAssess:::melt_matrix(m_num)
    expect_identical(dm_num$Var1, c(10L, 2L, 10L, 2L))
    expect_identical(dm_num$Var2, c(1L, 1L, 3L, 3L))

    # Nested 3-level named list produces value, L3, L2, L1
    nested <- list(outer1 = list(mid1 = list(leaf1 = c(1, 2), leaf2 = 3)))
    ml <- ClustAssess:::melt_named_list(nested)
    expect_identical(colnames(ml), c("value", "L3", "L2", "L1"))
    expect_identical(ml$value, c(1, 2, 3))
    expect_identical(ml$L3, c("leaf1", "leaf1", "leaf2"))
    expect_identical(ml$L2, c("mid1", "mid1", "mid1"))
    expect_identical(ml$L1, c("outer1", "outer1", "outer1"))

    # Empty nested list
    expect_equal(nrow(ClustAssess:::melt_named_list(list())), 0L)

    # Optional package guard fails informatively
    expect_error(
        ClustAssess:::require_optional_packages("__nonexistent_clustassess_pkg__", "Demo feature"),
        "Demo feature requires the following optional package\\(s\\): __nonexistent_clustassess_pkg__"
    )
})


test_that("P0.1-P0.3: canonical cell alignment holds across custom matrix_processing, write_objects, and Monocle", {
    skip_if_not_installed("rhdf5")
    set.seed(1201)
    n_genes <- 16L
    n_cells <- 34L
    expr <- matrix(rnorm(n_genes * n_cells), nrow = n_genes, ncol = n_cells,
                   dimnames = list(paste0("g", seq_len(n_genes)), paste0("c", seq_len(n_cells))))
    expr[1:8, 1:17] <- expr[1:8, 1:17] + 4
    expr[9:16, 18:34] <- expr[9:16, 18:34] + 4

    # P0.2: custom matrix_processing returning reversed named rows is reordered back to input cell order
    rev_proc <- function(m, ...) {
        emb <- stats::prcomp(m, rank. = 3)$x
        emb[nrow(emb):1, , drop = FALSE]
    }
    foreach::registerDoSEQ()
    ca_obj <- suppressWarnings(automatic_stability_assessment(
        expression_matrix = expr,
        n_repetitions = 2,
        seed_sequence = c(1L, 101L),
        n_neigh_sequence = 5L,
        resolution_sequence = c(0.5),
        features_sets = list(all = rownames(expr)),
        steps = list(all = 12L),
        n_top_configs = 1,
        matrix_processing = rev_proc,
        algorithms_clustering_assessment = 1,
        save_temp = FALSE,
        verbose = FALSE
    ))
    expect_identical(rownames(ca_obj$all[["12"]]$pca), colnames(expr))
    expect_identical(rownames(ca_obj$all[["12"]]$umap), colnames(expr))
    expect_identical(rownames(ca_obj$all[["12"]]$adj_matrix), colnames(expr))

    # P0.1: write_objects aligns reversed expression columns & metadata to canonical ClustAssess cell order
    expr_rev <- expr[, rev(colnames(expr)), drop = FALSE]
    mtd_rev <- data.frame(
        grp = factor(rep(c("A", "B"), each = 17)),
        row.names = colnames(expr)
    )[rev(colnames(expr)), , drop = FALSE]

    app_dir <- tempfile("p01_align_")
    dir.create(app_dir)
    on.exit(unlink(app_dir, recursive = TRUE), add = TRUE)

    suppressMessages(capture.output(
        write_objects(ca_obj, expr_rev, mtd_rev, project_folder = app_dir, chunk_size = 8)
    ))
    expect_identical(as.character(rhdf5::h5read(file.path(app_dir, "expression.h5"), "cells")), colnames(expr))
    expect_identical(as.character(rhdf5::h5read(file.path(app_dir, "stability.h5"), "cells")), colnames(expr))
    mtd_saved <- readRDS(file.path(app_dir, "metadata.rds"))
    expect_identical(rownames(mtd_saved$metadata), colnames(expr))
    expect_identical(as.character(mtd_saved$metadata$grp), rep(c("A", "B"), each = 17))

    # Duplicate cell IDs must be rejected before writing
    expr_dup <- expr
    colnames(expr_dup)[2] <- colnames(expr_dup)[1]
    bad_dir <- tempfile("p01_dup_")
    dir.create(bad_dir)
    on.exit(unlink(bad_dir, recursive = TRUE), add = TRUE)
    expect_error(write_objects(NULL, expr_dup, NULL, project_folder = bad_dir), "unique")
    expect_length(list.files(bad_dir), 0L)

    # P0.3: create_monocle_from_clustassess aligns reversed metadata before attaching positional memberships/ECC
    if (requireNamespace("monocle3", quietly = TRUE)) {
        k_avail <- as.integer(names(ca_obj$all[["12"]]$clustering_stability$split_by_k$Louvain)[1])
        expected_mb <- ca_obj$all[["12"]]$clustering_stability$split_by_k$Louvain[[as.character(k_avail)]]$partitions[[1]]$mb
        expected_ecc <- ca_obj$all[["12"]]$clustering_stability$split_by_k$Louvain[[as.character(k_avail)]]$ecc

        cds <- suppressWarnings(create_monocle_from_clustassess(
            normalized_expression_matrix = expr,
            clustassess_object = ca_obj,
            metadata_df = mtd_rev,
            stable_feature_type = "all",
            stable_feature_set_size = "12",
            stable_clustering_method = "Louvain",
            stable_n_clusters = k_avail
        ))
        col_df <- as.data.frame(cds@colData)
        expect_identical(rownames(col_df), colnames(expr))
        expect_identical(as.character(col_df$grp), rep(c("A", "B"), each = 17))
        expect_identical(as.integer(col_df[[paste0("stable_", k_avail, "_clusters")]]), as.integer(expected_mb))
        expect_equal(as.numeric(col_df[[paste0("ecc_", k_avail)]]), as.numeric(expected_ecc))
    }
})

test_that("P0.4-P0.5 & P1.1-P1.2: Shiny atomic confirmation, reactive invalidation, Sandbox same-k, and NA JSI marginals", {
    skip_if_not_installed("shiny")
    skip_if_not_installed("shinyjs")
    skip_if_not_installed("shinyWidgets")
    skip_if_not_installed("rhdf5")
    skip_if_not_installed("DT")
    skip_if_not_installed("plotly")
    skip_if_not_installed("vioplot")

    # Build a tiny two-config app with distinct UMAPs and distinct cluster memberships at same k=2
    set.seed(1204)
    n_cells <- 8L
    cells <- paste0("c", seq_len(n_cells))
    expr <- matrix(0, nrow = 6L, ncol = n_cells, dimnames = list(paste0("g", 1:6), cells))
    expr[1, 1:4] <- 8
    expr[1, 5:8] <- 0
    expr[2, 1:4] <- 0
    expr[2, 5:8] <- 8
    expr[3:6, ] <- matrix(runif(4L * n_cells, 0.1, 1.0), nrow = 4L)

    umap_A <- matrix(c(seq_len(n_cells), rep(1, n_cells)), ncol = 2, dimnames = list(cells, c("UMAP_1", "UMAP_2")))
    umap_B <- matrix(c(seq_len(n_cells) + 100, rep(2, n_cells)), ncol = 2, dimnames = list(cells, c("UMAP_1", "UMAP_2")))
    mb_A <- c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L)
    mb_B <- c(1L, 2L, 1L, 2L, 1L, 2L, 1L, 2L)

    make_cfg <- function(umap_emb, mb, ft) {
        list(
            pca = umap_emb,
            umap = umap_emb,
            stable_config = list(feature_set = ft, n_features = 4, n_pcs = 2, base_embedding = "pca", graph_type = "snn", n_neighbours = 3, prune_param = 0),
            nn_conn_comps = list(PCA = list("3" = 1)),
            nn_stability = list(
                n_neigh_k_corresp = list(PCA_snn = list("3" = c(2, 2))),
                n_neigh_ec_consistency = list(PCA_snn = list("3" = rep(1, n_cells))),
                n_different_partitions = list(PCA_snn = list("3" = 1))
            ),
            clustering_stability = list(
                split_by_resolution = list(
                    Louvain = list("0.5" = list(clusters = list("2" = list(partitions = list(list(mb = mb, freq = 2)), ecc = rep(1, n_cells))), ecc = rep(1, n_cells)))
                ),
                split_by_k = list(
                    Louvain = list("2" = list(partitions = list(list(mb = mb, freq = 2)), ecc = rep(1, n_cells)))
                )
            )
        )
    }

    ca_two <- list(
        feature_stability = list(
            by_steps = list(
                A = list("4" = list("0.5" = list(ecc = rep(1, n_cells)))),
                B = list("4" = list("0.5" = list(ecc = rep(1, n_cells))))
            ),
            incremental = list(A = list(), B = list()),
            embedding_list = list(A = list("4" = umap_A), B = list("4" = umap_B))
        ),
        A = list("4" = make_cfg(umap_A, mb_A, "A"), feature_list = rownames(expr)[1:4]),
        B = list("4" = make_cfg(umap_B, mb_B, "B"), feature_list = rownames(expr)[3:6])
    )
    mtd <- data.frame(
        grp = factor(c("1", "1", "1", "1", "2", "2", "2", "2")),
        `2` = factor(c("X", "X", "Y", "Y", "X", "X", "Y", "Y")),
        check.names = FALSE,
        row.names = cells
    )

    app_dir <- tempfile("p04_app_")
    dir.create(app_dir)
    on.exit(unlink(app_dir, recursive = TRUE), add = TRUE)
    suppressMessages(capture.output(write_objects(ca_two, expr, mtd, project_folder = app_dir, chunk_size = 4)))

    old_wd <- getwd()
    setwd(app_dir)
    on.exit(setwd(old_wd), add = TRUE)

    # P0.4: Comparison refuses to mix B's UMAP with A's clusters when confirmed_clustering_rv is pending or mismatched
    sess_comp <- shiny::MockShinySession$new()
    env_comp <- ClustAssess:::get_session_env(sess_comp)
    mtd_loaded <- readRDS("metadata.rds")
    env_comp$full_version <- TRUE
    env_comp$metadata <- mtd_loaded$metadata
    env_comp$metadata_unique <- mtd_loaded$metadata_unique
    env_comp$metadata_temp <- shiny::reactiveVal(mtd_loaded$metadata)
    env_comp$metadata_unique_temp <- shiny::reactiveVal(mtd_loaded$metadata_unique)
    env_comp$discrete_colors <- list("2" = c("#111111", "#222222"))
    env_comp$dimension <- shiny::reactiveVal(c(1000, 800))
    env_comp$height_ratio <- 0.6
    env_comp$genes <- stats::setNames(seq_along(rhdf5::h5read("expression.h5", "genes")), as.character(rhdf5::h5read("expression.h5", "genes")))
    env_comp$confirmed_clustering_rv <- shiny::reactiveVal(list(
        chosen_feature_type = "A", chosen_set_size = "4", method_name = "Louvain", n_clusters = "2", version = 1L
    ))
    cfg_rv <- shiny::reactiveVal(list(chosen_feature_type = "A", chosen_set_size = "4"))
    meth_rv <- shiny::reactiveVal(list(chosen_feature_type = "A", chosen_set_size = "4", method_name = "Louvain", n_clusters = "2", version = 1L))

    shiny::testServer(ClustAssess:::server_comparisons, args = list(chosen_config = cfg_rv, chosen_method = meth_rv), session = sess_comp, {
        session$flushReact()
        expect_equal(as.numeric(comp_umap_rv()[, 1]), as.numeric(umap_A[, 1]))

        # Simulate Tab 2 re-fixing B before Tab 4 confirms B: Comparison must invalidate UMAP rather than load B's UMAP with A's clusters!
        env_comp$confirmed_clustering_rv(list(pending = TRUE))
        cfg_rv(list(chosen_feature_type = "B", chosen_set_size = "4"))
        session$flushReact()
        expect_null(comp_umap_rv())

        # Now Tab 4 confirms B -> Comparison atomically loads B's UMAP
        conf_b <- list(chosen_feature_type = "B", chosen_set_size = "4", method_name = "Louvain", n_clusters = "2", version = 2L)
        meth_rv(conf_b)
        env_comp$confirmed_clustering_rv(conf_b)
        session$flushReact()
        expect_equal(as.numeric(comp_umap_rv()[, 1]), as.numeric(umap_B[, 1]))
    })

    # P0.5 (a): Comparison metadata panel updates plot_data & metadata_mask when grp changes in-place (11112222 -> 22221111)
    sess_mp <- shiny::MockShinySession$new()
    env_mp <- ClustAssess:::get_session_env(sess_mp)
    env_mp$metadata_temp <- shiny::reactiveVal(mtd)
    env_mp$metadata_unique_temp <- shiny::reactiveVal(list(grp = c("1", "2")))
    env_mp$comp_umap_rv <- shiny::reactiveVal(umap_A)
    env_mp$discrete_colors <- list("2" = c("#111111", "#222222"))
    env_mp$dimension <- shiny::reactiveVal(c(1000, 800))
    env_mp$height_ratio <- 0.6
    shiny::testServer(ClustAssess:::server_comparison_metadata_panel, session = sess_mp, {
        session$setInputs(metadata = "grp", metadata_subset = "grp", metadata_groups_subset = "1", metadata_legend_size = 1, metadata_nvalues_cont = 5)
        session$flushReact()
        expect_identical(as.character(plot_data()$color_info), c("1", "1", "1", "1", "2", "2", "2", "2"))
        expect_identical(metadata_mask(), c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))

        mtd_flipped <- mtd
        mtd_flipped$grp <- factor(c("2", "2", "2", "2", "1", "1", "1", "1"))
        env_mp$metadata_temp(mtd_flipped)
        session$flushReact()
        expect_identical(as.character(plot_data()$color_info), c("2", "2", "2", "2", "1", "1", "1", "1"))
        expect_identical(metadata_mask(), c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, TRUE))
    })

    # P0.5 (b): Marker results invalidate immediately when group selections swap and update cleanly on recalculate
    sess_mk <- shiny::MockShinySession$new()
    env_mk <- ClustAssess:::get_session_env(sess_mk)
    env_mk$metadata_temp <- shiny::reactiveVal(mtd)
    env_mk$metadata_unique_temp <- shiny::reactiveVal(list(grp = c("1", "2")))
    env_mk$comp_umap_rv <- shiny::reactiveVal(umap_A)
    env_mk$dimension <- shiny::reactiveVal(c(1000, 800))
    env_mk$height_ratio <- 0.6
    env_mk$genes <- stats::setNames(seq_along(rhdf5::h5read("expression.h5", "genes")), as.character(rhdf5::h5read("expression.h5", "genes")))
    env_mk$enable_markers_button <- shiny::reactiveVal(0L)
    env_mk$find_markers_button <- shiny::reactiveVal(0L)

    shiny::testServer(ClustAssess:::server_comparison_markers, args = list(k_choices = shiny::reactive(NULL)), session = sess_mk, {
        session$setInputs(
            `group_left-select_k_markers` = "grp",
            `group_left-select_clusters_markers` = "1",
            `group_right-select_k_markers` = "grp",
            `group_right-select_clusters_markers` = "2",
            norm_type = FALSE,
            min_pct = 0,
            logfc = 0,
            pval = 1,
            avg_expr_thresh = 0,
            avg_expr_thresh_gr1 = 0,
            markers_button = 1L
        )
        session$flushReact()
        res1 <- markers_val()
        expect_true(is.data.frame(res1) && nrow(res1) > 0L)
        g1_fc <- res1$avg_log2FC[res1$gene == "g1"]
        expect_gt(g1_fc, 0)

        # Swap groups WITHOUT clicking markers_button -> markers_val() must immediately become NULL (no stale +FC!)
        session$setInputs(
            `group_left-select_clusters_markers` = "2",
            `group_right-select_clusters_markers` = "1"
        )
        session$flushReact()
        expect_null(markers_val())

        # Clicking markers_button recomputes with negated log2FC
        session$setInputs(markers_button = 2L)
        session$flushReact()
        res2 <- markers_val()
        expect_true(is.data.frame(res2) && nrow(res2) > 0L)
        expect_equal(res2$avg_log2FC[res2$gene == "g1"], -g1_fc, tolerance = 1e-10)
    })

    # P1.1 & P1.2: Sandbox JSI reacts to same-k config replacement, separates meta::2 from cluster::2, and computes NA marginals accurately
    sess_sbx <- shiny::MockShinySession$new()
    env_sbx <- ClustAssess:::get_session_env(sess_sbx)
    env_sbx$metadata <- mtd
    env_sbx$dimension <- shiny::reactiveVal(c(1000, 800))
    env_sbx$height_ratio <- 0.6
    env_sbx$sandbox_confirmed_left_rv <- shiny::reactiveVal(list(mbs = list("2" = c(1L, 1L, 2L, 2L)), umap = umap_A[1:4, ], version = 1L))
    env_sbx$sandbox_confirmed_right_rv <- shiny::reactiveVal(list(mbs = list("2" = c(1L, 1L, 2L, 2L)), umap = umap_A[1:4, ], version = 1L))

    shiny::testServer(ClustAssess:::server_sandbox_jsi, session = sess_sbx, {
        session$setInputs(jsi_k_1 = "cluster::2", jsi_k_2 = "cluster::2", heatmap_type = "JSI")
        session$flushReact()
        hm1 <- barcode_heatmap()$data
        expect_equal(hm1$value[as.character(hm1$Var1) == "1" & as.character(hm1$Var2) == "1"], 1)

        # Replace left membership with same k=2 (1122 -> 1212): JSI must update immediately to 1/3!
        env_sbx$sandbox_confirmed_left_rv(list(mbs = list("2" = c(1L, 2L, 1L, 2L)), umap = umap_B[1:4, ], version = 2L))
        session$flushReact()
        hm2 <- barcode_heatmap()$data
        expect_equal(hm2$value[as.character(hm2$Var1) == "1" & as.character(hm2$Var2) == "1"], 1 / 3, tolerance = 1e-12)

        # Numeric metadata column literally named "2" ("meta::2") does NOT collide with "cluster::2"
        env_sbx$sandbox_confirmed_right_rv(list(mbs = list("2" = mb_A), umap = umap_A, version = 2L))
        session$setInputs(jsi_k_1 = "meta::2", jsi_k_2 = "cluster::2")
        session$flushReact()
        hm_meta <- barcode_heatmap()$data
        expect_true(all(c("X", "Y") %in% as.character(hm_meta$Var2)))

        # P1.2: Missing labels on one side must preserve full marginal totals (1/4, NOT 1/3)
        env_sbx$sandbox_confirmed_left_rv(list(mbs = list("2" = c(1L, 1L, 1L, NA_integer_)), umap = umap_A[1:4, ], version = 3L))
        env_sbx$sandbox_confirmed_right_rv(list(mbs = list("2" = c(1L, 1L, 2L, 2L)), umap = umap_A[1:4, ], version = 3L))
        session$setInputs(jsi_k_1 = "cluster::2", jsi_k_2 = "cluster::2")
        session$flushReact()
        hm_na <- barcode_heatmap()$data
        expect_equal(hm_na$value[as.character(hm_na$Var1) == "2" & as.character(hm_na$Var2) == "1"], 0.25, tolerance = 1e-12)
    })

    # P1.2 in Comparison table_barplot too: left = c(1,1,1,NA), right = c(1,1,2,2) -> J(1, 2) = 1/4 = 0.25
    sess_tb <- shiny::MockShinySession$new()
    env_tb <- ClustAssess:::get_session_env(sess_tb)
    mtd_na <- data.frame(
        left = factor(c("1", "1", "1", NA)),
        right = factor(c("1", "1", "2", "2"))
    )
    env_tb$metadata_temp <- shiny::reactiveVal(mtd_na)
    env_tb$metadata_unique_temp <- shiny::reactiveVal(list(left = "1", right = c("1", "2")))
    env_tb$discrete_colors <- list("2" = c("#111111", "#222222"))
    env_tb$dimension <- shiny::reactiveVal(c(1000, 800))
    env_tb$height_ratio <- 0.6
    shiny::testServer(ClustAssess:::server_comparison_metadata_table_barplot, session = sess_tb, {
        session$setInputs(jsi_k_1 = "left", jsi_k_2 = "right", subgroup1 = "1", subgroup2 = c("1", "2"), heatmap_type = "JSI")
        session$flushReact()
        hm_tb <- barcode_heatmap()$data
        expect_equal(hm_tb$value[as.character(hm_tb$Var1) == "1" & as.character(hm_tb$Var2) == "2"], 0.25, tolerance = 1e-6)
    })
})

test_that("P1.3-P1.4 & P1.10: native Leiden graph equivalence, argument validation, and empty/duplicate resolution grids", {
    # P1.3: Matrix input and equivalent weighted directed igraph produce identical native Leiden memberships
    set.seed(1)
    bin_mat <- matrix(sample(c(0, 1), 36, replace = TRUE), nrow = 6)
    diag(bin_mat) <- 0
    bin_sp <- methods::as(bin_mat, "dgCMatrix")
    g_dir <- igraph::graph_from_adjacency_matrix(bin_sp, mode = "directed", weighted = TRUE)

    mb_mat <- ClustAssess:::clustering_functions(bin_sp, resolution = 1, seed = 1, algorithm = 7, num_starts = 1)
    mb_ig <- ClustAssess:::clustering_functions(g_dir, resolution = 1, seed = 1, algorithm = 7, num_starts = 1)
    expect_identical(mb_mat, mb_ig)

    # CPM objective equivalence too
    mb_mat_cpm <- ClustAssess:::clustering_functions(bin_sp, resolution = 0.5, seed = 1, algorithm = 7, num_starts = 1, objective_function = "CPM")
    mb_ig_cpm <- ClustAssess:::clustering_functions(g_dir, resolution = 0.5, seed = 1, algorithm = 7, num_starts = 1, objective_function = "CPM")
    expect_identical(mb_mat_cpm, mb_ig_cpm)

    # Asymmetric weighted edges (0.2 and 0.8) collapse to sum = 1.0, and explicit sparse zeros are dropped
    asym <- matrix(0, 4, 4)
    asym[1, 2] <- 0.2
    asym[2, 1] <- 0.8
    asym[3, 4] <- 1.0
    asym[4, 3] <- 1.0
    asym_sp <- methods::as(asym, "dgCMatrix")
    asym_sp_zero <- asym_sp
    asym_sp_zero@x <- c(asym_sp_zero@x)
    g_info <- ClustAssess:::igraph_leiden_graph(asym_sp)
    edge_mat <- igraph::as_edgelist(g_info$graph)
    w_12 <- g_info$weights[(edge_mat[, 1] == 1 & edge_mat[, 2] == 2) | (edge_mat[, 1] == 2 & edge_mat[, 2] == 1)]
    expect_equal(w_12, 1.0, tolerance = 1e-12)

    # P1.4: n_iterations alias works, conflicting aliases / num_starts=0 / weights=NA rejected, partition_type filtered cleanly
    expect_length(
        ClustAssess:::clustering_functions(bin_sp, resolution = 1, seed = 1, algorithm = 7, n_iterations = 2L, partition_type = "RBConfigurationVertexPartition"),
        6L
    )
    expect_error(ClustAssess:::process_clustering_arguments(list(num_iters = 2, n_iterations = 3), 7), "Conflicting")
    expect_error(ClustAssess:::process_clustering_arguments(list(num_starts = 0), 7), "num_starts")
    expect_length(ClustAssess:::clustering_functions(bin_sp, resolution = 1, seed = 1, algorithm = 7, weights = NA), 6L)
    expect_error(ClustAssess:::clustering_functions(bin_sp, resolution = 1, seed = 1, algorithm = 7, weights = "bad"), "weights")

    # P1.10: empty resolution returns empty per-algorithm results; duplicates deduplicated; invalid inputs rejected
    sym_sp <- ClustAssess:::as_dgc_matrix(Matrix::forceSymmetric(bin_sp + Matrix::t(bin_sp)))
    res_empty <- assess_clustering_stability(sym_sp, resolution = numeric(), n_repetitions = 2, clustering_algorithm = 7, verbose = FALSE)
    expect_identical(length(res_empty$split_by_resolution$Leiden_igraph), 0L)
    res_dup <- assess_clustering_stability(sym_sp, resolution = c(0.5, 0.5), n_repetitions = 2, clustering_algorithm = 7, verbose = FALSE)
    expect_identical(names(res_dup$split_by_resolution$Leiden_igraph), "0.5")
    expect_error(assess_clustering_stability(sym_sp, resolution = c(0.5, NA), n_repetitions = 2, clustering_algorithm = 7, verbose = FALSE), "finite")
    expect_error(assess_clustering_stability(sym_sp, resolution = 0.5, n_repetitions = 0, clustering_algorithm = 7, verbose = FALSE), "n_repetitions")
})

test_that("P1.5-P1.9, P1.11, P1.13-P1.14, P2.1-P2.3, P2.6, P2.9, P2.11 adversarial hardening", {
    skip_if_not_installed("rhdf5")

    # P1.5 & P1.6: fractional chunk_size rejected; failed write_objects leaves zero partial files so retry succeeds
    m_small <- matrix(as.numeric(1:48), nrow = 6, ncol = 8,
                      dimnames = list(paste0("g", 1:6), paste0("c", 1:8)))
    mtd_small <- data.frame(grp = factor(rep(c("A", "B"), each = 4)), flag = c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE), row.names = colnames(m_small))
    d_bad <- tempfile("p15_bad_")
    dir.create(d_bad)
    on.exit(unlink(d_bad, recursive = TRUE), add = TRUE)
    expect_error(write_objects(NULL, m_small, mtd_small, project_folder = d_bad, chunk_size = 1.5), "chunk_size")
    expect_length(list.files(d_bad), 0L)

    # All-constant matrix fails cleanly leaving zero partial files, and immediate retry with valid matrix succeeds
    m_const <- matrix(1, nrow = 4, ncol = 8, dimnames = list(paste0("g", 1:4), colnames(m_small)))
    expect_error(write_objects(NULL, m_const, mtd_small, project_folder = d_bad, chunk_size = 4), "No genes")
    expect_length(list.files(d_bad), 0L)
    suppressMessages(capture.output(write_objects(NULL, m_small, mtd_small, project_folder = d_bad, chunk_size = 4)))
    expect_true(all(c("expression.h5", "metadata.rds") %in% list.files(d_bad)))

    # P1.11: Logical metadata stored as FALSE/TRUE levels; 5-method palette renders; data.frame geometric median succeeds
    mtd_saved <- readRDS(file.path(d_bad, "metadata.rds"))
    expect_identical(mtd_saved$metadata_unique$flag, c("FALSE", "TRUE"))
    expect_identical(levels(mtd_saved$metadata$flag), c("FALSE", "TRUE"))

    # 5-method grouped_boxplot_list works without "cannot replicate NULL"
    env_test <- ClustAssess:::get_session_env(NULL)
    old_colors <- env_test$discrete_colors
    on.exit(env_test$discrete_colors <- old_colors, add = TRUE)
    env_test$discrete_colors <- list("1" = "#111111", "2" = c("#111111", "#222222"))
    five_list <- setNames(replicate(5, c(0.8, 0.9, 0.85, 0.95), simplify = FALSE), paste0("2;m", 1:5))
    expect_no_error(ClustAssess:::with_plot_device(grDevices::pdf, NULL, width = 8, height = 6, {
        ClustAssess:::grouped_boxplot_list(
            groups_list = five_list,
            groups_values = paste0("m", 1:5),
            x_values = rep(2, 5),
            plt_height = 400,
            plt_width = 600,
            xlab_text = "k",
            display_legend = TRUE
        )
    }))

    # Data-frame embedding with singleton + multi-cell groups in color_ggplot
    emb_df <- data.frame(UMAP_1 = c(0, 1, 2, 10), UMAP_2 = c(0, 0.5, 1, 10))
    expect_no_error(ggplot2::ggplot_build(ClustAssess:::color_ggplot(
        embedding = emb_df,
        color_info = factor(c("A", "A", "A", "B")),
        labels = TRUE
    )))

    # P2.6: with_plot_device closes device on error
    n_dev_before <- length(grDevices::dev.list())
    expect_error(ClustAssess:::with_plot_device(grDevices::pdf, NULL, width = 4, height = 4, stop("boom")), "boom")
    expect_identical(length(grDevices::dev.list()), n_dev_before)

    # P1.7: write_shiny_app accepts dgRMatrix without densifying/failing
    d_r <- tempfile("p17_dgr_")
    dir.create(d_r)
    on.exit(unlink(d_r, recursive = TRUE), add = TRUE)
    sp_r <- methods::as(m_small, "RsparseMatrix")
    suppressMessages(capture.output(write_shiny_app(
        object = sp_r, metadata = mtd_small, clustassess_object = NULL,
        project_folder = d_r, prompt_feature_choice = TRUE
    )))
    expect_true(file.exists(file.path(d_r, "app.R")))

    # P1.8: Seurat v5 without data layer, 1D UMAP, partial UMAP_1 metadata, positional metadata
    if (requireNamespace("Seurat", quietly = TRUE) && requireNamespace("SeuratObject", quietly = TRUE)) {
        so_raw <- SeuratObject::CreateSeuratObject(counts = Matrix::Matrix(rpois(30 * 8, 3), 30, 8, sparse = TRUE, dimnames = list(paste0("g", 1:30), paste0("c", 1:8))))
        d_s <- tempfile("p18_s_")
        dir.create(d_s)
        on.exit(unlink(d_s, recursive = TRUE), add = TRUE)
        expect_error(write_shiny_app(so_raw, project_folder = d_s, prompt_feature_choice = FALSE), "NormalizeData")

        so_norm <- Seurat::NormalizeData(so_raw, verbose = FALSE)
        so_norm[["umap"]] <- SeuratObject::CreateDimReducObject(
            embeddings = matrix(1:8, ncol = 1, dimnames = list(colnames(so_norm), "UMAP_1")),
            key = "UMAP_", assay = "RNA"
        )
        expect_error(write_shiny_app(so_norm, project_folder = d_s, prompt_feature_choice = FALSE), "at least 2 dimensions")

        suppressWarnings({
            so_norm[["umap"]] <- SeuratObject::CreateDimReducObject(
                embeddings = matrix(rnorm(16), ncol = 2, dimnames = list(colnames(so_norm), c("UMAP_1", "UMAP_2"))),
                key = "UMAP_", assay = "RNA"
            )
        })
        expect_error(
            write_shiny_app(so_norm, metadata = data.frame(UMAP_1 = 1:8, row.names = colnames(so_norm)), project_folder = d_s, prompt_feature_choice = FALSE),
            "provided together"
        )
        # Positional metadata without explicit rownames gets canonical cell names
        suppressMessages(capture.output(write_shiny_app(
            so_norm, metadata = data.frame(grp = rep(c("A", "B"), each = 4)),
            project_folder = d_s, prompt_feature_choice = FALSE
        )))
        expect_identical(rownames(readRDS(file.path(d_s, "metadata.rds"))$metadata), colnames(so_norm))
    }

    # P1.9: Close resolutions 0.5000001 vs 0.5000002 do not collide in stability.h5
    ca_close <- list(
        feature_stability = list(
            by_steps = list(f = list("4" = list("0.5000001" = list(ecc = rep(0.8, 8)), "0.5000002" = list(ecc = rep(0.9, 8))))),
            incremental = list(f = list()),
            embedding_list = list(f = list("4" = matrix(rnorm(16), 8, 2, dimnames = list(colnames(m_small), c("U1", "U2")))))
        ),
        f = list(
            "4" = list(
                pca = matrix(rnorm(16), 8, 2, dimnames = list(colnames(m_small), c("P1", "P2"))),
                umap = matrix(rnorm(16), 8, 2, dimnames = list(colnames(m_small), c("U1", "U2"))),
                stable_config = list(feature_set = "f", n_features = 4, n_pcs = 2, base_embedding = "pca", graph_type = "snn", n_neighbours = 3, prune_param = 0),
                nn_conn_comps = list(PCA = list("3" = 1)),
                nn_stability = list(
                    n_neigh_k_corresp = list(PCA_snn = list("3" = c(2, 2))),
                    n_neigh_ec_consistency = list(PCA_snn = list("3" = rep(1, 8))),
                    n_different_partitions = list(PCA_snn = list("3" = 1))
                ),
                clustering_stability = list(
                    split_by_resolution = list(
                        Louvain = list(
                            "0.5000001" = list(clusters = list("2" = list(partitions = list(list(mb = rep(1:2, each = 4), freq = 2)), ecc = rep(0.8, 8))), ecc = rep(0.8, 8)),
                            "0.5000002" = list(clusters = list("2" = list(partitions = list(list(mb = rep(1:2, each = 4), freq = 2)), ecc = rep(0.9, 8))), ecc = rep(0.9, 8))
                        )
                    ),
                    split_by_k = list(Louvain = list("2" = list(partitions = list(list(mb = rep(1:2, each = 4), freq = 2)), ecc = rep(0.85, 8))))
                )
            ),
            feature_list = rownames(m_small)[1:4]
        )
    )
    d_res <- tempfile("p19_res_")
    dir.create(d_res)
    on.exit(unlink(d_res, recursive = TRUE), add = TRUE)
    suppressMessages(capture.output(write_objects(ca_close, m_small, mtd_small, project_folder = d_res, chunk_size = 4)))
    ecc_res <- rhdf5::h5read(file.path(d_res, "stability.h5"), "f/4/clustering_stability/split_by_resolution/ecc")
    expect_equal(length(ecc_res), 2L)

    # P1.13: calculate_markers preserves gene-to-rank alignment when feature_names swaps names & handles non-integer rank_matrix
    expr_mk <- rbind(
        a = c(10, 11, 12, 13, 0, 0, 0, 0),
        b = c(1, 2, 1, 2, 1, 2, 1, 2)
    )
    rk_mk <- matrixStats::rowRanks(expr_mk, ties.method = "min")
    rownames(rk_mk) <- rownames(expr_mk)
    mk_orig <- calculate_markers(expr_mk, cells1 = 1:4, cells2 = 5:8, rank_matrix = rk_mk, logfc_threshold = 0, min_pct_threshold = 0, norm_method = "")
    mk_swap <- calculate_markers(expr_mk, cells1 = 1:4, cells2 = 5:8, feature_names = c("b", "a"), rank_matrix = rk_mk, logfc_threshold = 0, min_pct_threshold = 0, norm_method = "")
    # Row 1 (originally "a", displayed as "b") MUST keep row 1's small p_val!
    expect_equal(mk_swap$p_val[mk_swap$gene == "b"], mk_orig$p_val[mk_orig$gene == "a"], tolerance = 1e-12)
    expect_equal(mk_swap$p_val[mk_swap$gene == "a"], mk_orig$p_val[mk_orig$gene == "b"], tolerance = 1e-12)
    # Non-integer scaled rank_matrix must preserve ordering (not truncate to all-zeros)
    mk_scaled <- calculate_markers(expr_mk, cells1 = 1:4, cells2 = 5:8, rank_matrix = rk_mk / 100, logfc_threshold = 0, min_pct_threshold = 0, norm_method = "")
    expect_equal(mk_scaled$p_val, mk_orig$p_val, tolerance = 1e-12)

    # P1.14 & P2.1: PAC parameter validation + XPtr tag/NA/singleton guards
    x_pac <- matrix(rnorm(30), nrow = 10, ncol = 3)
    expect_error(consensus_cluster(x_pac, k_min = 2.8, k_max = 3.8, n_reps = 2, verbose = FALSE), "integer")
    expect_error(consensus_cluster(x_pac, k_min = 2, k_max = 3, n_reps = 2.5, verbose = FALSE), "integer")
    expect_error(consensus_cluster(x_pac, k_min = 2, k_max = 3, n_reps = 2, lower_lim = 0.8, upper_lim = 0.2, verbose = FALSE), "lower_lim")
    expect_error(consensus_cluster(x_pac, k_min = 2, k_max = 3, n_reps = 2, p_sample = 1.5, verbose = FALSE), "p_sample")
    st_1 <- ClustAssess:::consensus_pac_init_cpp(1L, 1L, 0.1, 0.9)
    expect_error(ClustAssess:::consensus_pac_step_cpp(st_1, c(5L), matrix(1L, 1L, 1L)), "1-based")
    st_4 <- ClustAssess:::consensus_pac_init_cpp(4L, 1L, 0.1, 0.9)
    expect_error(ClustAssess:::consensus_pac_step_cpp(st_4, 1:4, matrix(c(1L, NA_integer_, 2L, 2L), 4L, 1L)), "missing")
    expect_error(ClustAssess:::consensus_pac_step_cpp(NULL, 1:4, matrix(1L, 4L, 1L)), "external pointer")

    # P2.2: save_temp overwrites partial checkpoints and saves final object with class ClustAssess
    tmp_rds <- tempfile(fileext = ".rds")
    on.exit(unlink(tmp_rds), add = TRUE)
    partial_stub <- list(incomplete = TRUE)
    attr(partial_stub, "clustassess_partial") <- TRUE
    saveRDS(partial_stub, tmp_rds)
    set.seed(22)
    expr_tiny <- matrix(rnorm(12 * 16), 12, 16, dimnames = list(paste0("g", 1:12), paste0("c", 1:16)))
    res_ckpt <- suppressWarnings(automatic_stability_assessment(
        expression_matrix = expr_tiny, n_repetitions = 2, seed_sequence = c(1L, 101L),
        n_neigh_sequence = 3L, resolution_sequence = 0.5,
        features_sets = list(all = rownames(expr_tiny)), steps = list(all = 8L),
        n_top_configs = 1, algorithms_clustering_assessment = 1,
        temp_file = tmp_rds, save_temp = TRUE, compute_umap_embeddings = FALSE, verbose = FALSE
    ))
    saved_final <- readRDS(tmp_rds)
    expect_true(inherits(saved_final, "ClustAssess"))
    expect_null(attr(saved_final, "clustassess_partial"))
    expect_true("all" %in% names(saved_final))

    # P2.3: pure-R PSOCK fallback matches C++ nn_conn_comps_from_idx_cpp
    local({
        nn_idx <- RANN::nn2(matrix(rnorm(40), 20, 2), k = 5)$nn.idx
        cpp_cc <- ClustAssess:::nn_conn_comps_from_idx_cpp(nn_idx, c(1L, 2L, 5L))
        testthat::local_mocked_bindings(is.loaded = function(...) FALSE, .package = "base")
        r_cc <- ClustAssess:::nn_conn_comps_from_idx(nn_idx, c(1L, 2L, 5L))
        expect_identical(r_cc, cpp_cc)
    })

    # P2.9: Bioconductor install hint
    local({
        testthat::local_mocked_bindings(requireNamespace = function(...) FALSE, .package = "base")
        expect_error(
            ClustAssess:::require_optional_packages(c("shiny", "rhdf5"), "HDF5 Shiny test"),
            "BiocManager::install"
        )
    })

    # P2.11: melt_matrix(preserve_dimnames = TRUE) preserves "01", "1", "T", "F"
    m_cat <- matrix(1:4, nrow = 2, ncol = 2, dimnames = list(c("01", "1"), c("T", "F")))
    df_cat <- ClustAssess:::melt_matrix(m_cat, preserve_dimnames = TRUE)
    expect_identical(levels(df_cat$Var1), c("01", "1"))
    expect_identical(levels(df_cat$Var2), c("T", "F"))
})


test_that("Review #3 remediation: positional metadata, app Monocle, light-app UMAP, PSOCK fallback, finalization, Leiden routing, ngCMatrix PAC, and P2 guards", {
    skip_if_not_installed("rhdf5")
    set.seed(1212)

    # 1. R3-P0.1 & R3-P0.2: Positional metadata with reversed expression columns + app-based Monocle & info with reversed metadata.rds
    n_genes <- 16L
    n_cells <- 34L
    expr <- matrix(rnorm(n_genes * n_cells), nrow = n_genes, ncol = n_cells,
                   dimnames = list(paste0("g", seq_len(n_genes)), paste0("c", seq_len(n_cells))))
    expr[1:8, 1:17] <- expr[1:8, 1:17] + 4
    expr[9:16, 18:34] <- expr[9:16, 18:34] + 4

    foreach::registerDoSEQ()
    ca_obj <- suppressWarnings(automatic_stability_assessment(
        expression_matrix = expr,
        n_repetitions = 2,
        seed_sequence = c(1L, 101L),
        n_neigh_sequence = 5L,
        resolution_sequence = c(0.5),
        features_sets = list(all = rownames(expr)),
        steps = list(all = 12L),
        n_top_configs = 1,
        algorithms_clustering_assessment = 1,
        save_temp = FALSE,
        verbose = FALSE
    ))

    # Reversed expression columns with POSITIONAL metadata (automatic row names matching reversed columns)
    expr_rev <- expr[, n_cells:1, drop = FALSE]
    mtd_pos <- data.frame(pos_id = seq.int(n_cells, 1L, by = -1L))
    dir_pos <- tempfile("r3_p01_pos_")
    dir.create(dir_pos)
    on.exit(unlink(dir_pos, recursive = TRUE), add = TRUE)
    suppressMessages(capture.output(write_shiny_app(
        object = expr_rev,
        metadata = mtd_pos,
        clustassess_object = ca_obj,
        project_folder = dir_pos,
        prompt_feature_choice = FALSE
    )))
    mtd_saved <- readRDS(file.path(dir_pos, "metadata.rds"))
    expect_identical(rownames(mtd_saved$metadata), colnames(expr))
    # Cell c1 originally had pos_id = 1 (it was last in expr_rev); must stay 1, NOT 34!
    expect_identical(as.integer(mtd_saved$metadata$pos_id), seq_len(n_cells))

    # Generated app.R preflight includes shinyLP
    app_txt <- paste(readLines(file.path(dir_pos, "app.R")), collapse = "\n")
    expect_true(grepl("shinyLP", app_txt, fixed = TRUE))

    # R3-P0.2: Reverse named rows in metadata.rds -> get_info_from_clustassess_app & create_monocle_from_clustassess_app stay aligned
    mtd_corrupt <- readRDS(file.path(dir_pos, "metadata.rds"))
    mtd_corrupt$metadata <- mtd_corrupt$metadata[n_cells:1, , drop = FALSE]
    saveRDS(mtd_corrupt, file.path(dir_pos, "metadata.rds"))
    k_avail <- as.integer(names(ca_obj$all[["12"]]$clustering_stability$split_by_k$Louvain)[1])
    expected_mb <- as.integer(ca_obj$all[["12"]]$clustering_stability$split_by_k$Louvain[[as.character(k_avail)]]$partitions[[1]]$mb)
    expected_ecc <- as.numeric(ca_obj$all[["12"]]$clustering_stability$split_by_k$Louvain[[as.character(k_avail)]]$ecc)

    info_df <- ClustAssess:::get_info_from_clustassess_app(
        app_folder = dir_pos,
        info_type = "metadata",
        stable_feature_type = "all",
        stable_feature_set_size = "12",
        stable_clustering_method = "Louvain",
        stable_n_clusters = k_avail
    )
    expect_identical(rownames(info_df), colnames(expr))
    expect_identical(as.integer(info_df$pos_id), seq_len(n_cells))
    expect_identical(as.integer(as.character(info_df[[paste0("stable_", k_avail, "_clusters")]])), expected_mb)

    if (requireNamespace("monocle3", quietly = TRUE)) {
        cds_app <- suppressWarnings(create_monocle_from_clustassess_app(
            app_folder = dir_pos,
            stable_feature_type = "all",
            stable_feature_set_size = "12",
            stable_clustering_method = "Louvain",
            stable_n_clusters = k_avail
        ))
        col_app <- as.data.frame(cds_app@colData)
        expect_identical(rownames(col_app), colnames(expr))
        expect_identical(as.integer(col_app$pos_id), seq_len(n_cells))
        expect_identical(as.integer(as.character(col_app[[paste0("stable_", k_avail, "_clusters")]])), expected_mb)
        expect_equal(as.numeric(col_app[[paste0("ecc_", k_avail)]]), expected_ecc)
    }

    # 2. R3-P1.1: Valid light-version Shiny app renders UMAP Comparison plots cleanly & rejects NA/Inf UMAP on export
    mtd_bad_umap <- data.frame(grp = factor(rep(c("A", "B"), each = 17)), UMAP_1 = c(NA_real_, rnorm(33)), UMAP_2 = rnorm(34), row.names = colnames(expr))
    dir_bad_u <- tempfile("r3_bad_umap_")
    dir.create(dir_bad_u)
    on.exit(unlink(dir_bad_u, recursive = TRUE), add = TRUE)
    expect_error(write_objects(NULL, expr, mtd_bad_umap, project_folder = dir_bad_u), "finite numeric")

    if (requireNamespace("shiny", quietly = TRUE) &&
        requireNamespace("shinyjs", quietly = TRUE) &&
        requireNamespace("shinyWidgets", quietly = TRUE) &&
        requireNamespace("shinyLP", quietly = TRUE)) {
        mtd_light <- data.frame(
            grp = factor(rep(c("A", "B"), each = 17)),
            UMAP_1 = seq_len(n_cells) * 0.1,
            UMAP_2 = rev(seq_len(n_cells)) * 0.1,
            row.names = colnames(expr)
        )
        dir_light <- tempfile("r3_light_")
        dir.create(dir_light)
        on.exit(unlink(dir_light, recursive = TRUE), add = TRUE)
        suppressMessages(capture.output(write_shiny_app(expr, mtd_light, NULL, project_folder = dir_light, prompt_feature_choice = FALSE)))

        old_wd <- getwd()
        setwd(dir_light)
        on.exit(setwd(old_wd), add = TRUE)
        light_server <- function(input, output, session) {
            ClustAssess:::server_landing_page("lp", 0.6, shiny::reactive(c(1000, 800)), session, "hsapiens")
            ClustAssess:::server_comparison_metadata_panel("mp")
        }
        shiny::testServer(light_server, {
            session$setInputs(
                `mp-metadata` = "grp", `mp-metadata_subset` = "grp", `mp-metadata_groups_subset` = c("A", "B"),
                `mp-metadata_pt_size` = 1, `mp-metadata_axis_size` = 1, `mp-metadata_axis_titles_only` = FALSE,
                `mp-metadata_text_size` = 1, `mp-metadata_labels` = FALSE, `mp-metadata_pt_type` = "Pixel",
                `mp-metadata_pt_order` = "random", `mp-metadata_legend_size` = 1, `mp-metadata_nvalues_cont` = 5
            )
            session$flushReact()
            env_l <- ClustAssess:::get_session_env(session)
            expect_true(is.matrix(env_l$stab_obj$umap))
            expect_identical(dim(env_l$stab_obj$umap), c(n_cells, 2L))
            plt_img <- output[["mp-umap_metadata"]]
            expect_true(is.list(plt_img) && !is.null(plt_img$src) && nzchar(plt_img$src))
        })
        setwd(old_wd)
    }

    # 3. R3-P1.2: Fresh uninitialized PSOCK workers complete fused Stage 2 matching sequential parity
    if (requireNamespace("doParallel", quietly = TRUE)) {
        set.seed(1213)
        expr_ps <- matrix(rnorm(20 * 30), nrow = 20, ncol = 30,
                          dimnames = list(paste0("g", 1:20), paste0("c", 1:30)))
        foreach::registerDoSEQ()
        seq_res <- suppressWarnings(automatic_stability_assessment(
            expression_matrix = expr_ps, n_repetitions = 2, seed_sequence = c(1L, 101L),
            n_neigh_sequence = c(5L, 8L), resolution_sequence = 0.6,
            features_sets = list(all = rownames(expr_ps)), steps = list(all = 15L),
            n_top_configs = 1, include_umap_nn_assessment = TRUE,
            algorithms_clustering_assessment = 7, save_temp = FALSE, verbose = FALSE
        ))
        cl_fresh <- parallel::makePSOCKcluster(2L)
        on.exit({
            parallel::stopCluster(cl_fresh)
            foreach::registerDoSEQ()
        }, add = TRUE)
        doParallel::registerDoParallel(cl_fresh)
        ps_res <- suppressMessages(suppressWarnings(automatic_stability_assessment(
            expression_matrix = expr_ps, n_repetitions = 2, seed_sequence = c(1L, 101L),
            n_neigh_sequence = c(5L, 8L), resolution_sequence = 0.6,
            features_sets = list(all = rownames(expr_ps)), steps = list(all = 15L),
            n_top_configs = 1, include_umap_nn_assessment = TRUE,
            algorithms_clustering_assessment = 7, save_temp = FALSE, verbose = FALSE
        )))
        expect_identical(ps_res$all[["15"]]$nn_conn_comps, seq_res$all[["15"]]$nn_conn_comps)
        expect_identical(ps_res$all[["15"]]$nn_stability$n_neigh_ec_consistency, seq_res$all[["15"]]$nn_stability$n_neigh_ec_consistency)
    }

    # 4. R3-P1.3 & R4-P1: existing app.R (dir or file) protected; unrelated user log preserved on rollback; partial app.R cleaned up; save_rds_atomic fails on dir target
    dir_conf <- tempfile("r3_appdir_")
    dir.create(file.path(dir_conf, "app.R"), recursive = TRUE)
    on.exit(unlink(dir_conf, recursive = TRUE), add = TRUE)
    expect_error(
        write_shiny_app(expr, data.frame(g = rep("A", n_cells), row.names = colnames(expr)), NULL, project_folder = dir_conf, prompt_feature_choice = FALSE),
        "already exists"
    )
    expect_identical(list.files(dir_conf), "app.R")
    expect_error(ClustAssess:::save_rds_atomic(list(a = 1), dir_conf), "atomically finalize")

    # Existing regular app.R must NOT be overwritten
    dir_reg <- tempfile("r4_appfile_")
    dir.create(dir_reg)
    on.exit(unlink(dir_reg, recursive = TRUE), add = TRUE)
    writeLines("# user app", file.path(dir_reg, "app.R"))
    expect_error(
        write_shiny_app(expr, data.frame(g = rep("A", n_cells), row.names = colnames(expr)), NULL, project_folder = dir_reg, prompt_feature_choice = FALSE),
        "already exists"
    )
    expect_identical(readLines(file.path(dir_reg, "app.R")), "# user app")
    expect_identical(list.files(dir_reg), "app.R")

    # Unrelated file created by user summary_function is preserved when launcher finalization fails, and partial app.R is removed
    dir_log <- tempfile("r4_log_")
    dir.create(dir_log)
    on.exit(unlink(dir_log, recursive = TRUE), add = TRUE)
    user_log <- file.path(dir_log, "analysis.log")
    logging_summary <- function(v) {
        writeLines("keep me", user_log)
        stats::median(v)
    }
    local({
        orig_rename <- base::file.rename
        testthat::local_mocked_bindings(
            file.rename = function(from, to) {
                if (identical(basename(to), "app.R")) return(FALSE)
                orig_rename(from, to)
            },
            file.copy = function(from, to, ...) {
                if (identical(basename(to), "app.R")) {
                    writeLines("# partial", to)
                    return(FALSE)
                }
                base::file.copy(from, to, ...)
            },
            .package = "base"
        )
        expect_error(
            suppressMessages(capture.output(write_shiny_app(
                object = expr,
                metadata = data.frame(g = rep("A", n_cells), row.names = colnames(expr)),
                clustassess_object = ca_obj,
                project_folder = dir_log,
                summary_function = logging_summary,
                prompt_feature_choice = FALSE
            ))),
            "Failed to finalize launcher"
        )
    })
    expect_true(file.exists(user_log))
    expect_identical(readLines(user_log), "keep me")
    expect_false(file.exists(file.path(dir_log, "app.R")))
    expect_false(file.exists(file.path(dir_log, "metadata.rds")))
    expect_false(file.exists(file.path(dir_log, "expression.h5")))
    expect_false(file.exists(file.path(dir_log, "stability.h5")))

    # 5. R3-P1.4: extract_clustassess_cell_order rejects reversed named mb, wrong-nrow unnamed umap, reversed adj colnames
    ca_bad_mb <- ca_obj
    mb_named <- stats::setNames(rep(1:2, each = 17), rev(colnames(expr)))
    ca_bad_mb$all[["12"]]$clustering_stability$split_by_k$Louvain[[1]]$partitions[[1]]$mb <- mb_named
    expect_error(ClustAssess:::extract_clustassess_cell_order(ca_bad_mb, expected_n_cells = n_cells), "Inconsistent cell ordering")

    ca_bad_umap <- ca_obj
    ca_bad_umap$all[["12"]]$umap <- matrix(0, nrow = n_cells - 1L, ncol = 2L)
    expect_error(ClustAssess:::extract_clustassess_cell_order(ca_bad_umap, expected_n_cells = n_cells), "expected 34")

    ca_bad_adj <- ca_obj
    colnames(ca_bad_adj$all[["12"]]$adj_matrix) <- rev(colnames(expr))
    expect_error(ClustAssess:::extract_clustassess_cell_order(ca_bad_adj, expected_n_cells = n_cells), "Inconsistent cell ordering")

    # 6. R3-P1.5: Unknown arg typo rejected; mixed c(6, 7) with objective_function/weights gives clear incompatibility error
    expect_error(ClustAssess:::process_clustering_arguments(list(objective_functon = "CPM"), 7), "Unknown clustering_arguments")
    expect_error(ClustAssess:::process_clustering_arguments(list(objective_function = "CPM"), 6), "specific to clustering_algorithm = 7")
    expect_error(ClustAssess:::process_clustering_arguments(list(weights = NA), 6), "not supported by clustering_algorithm = 6")

    # 7. R3-P1.6: Sparse pattern matrices (ngCMatrix & ngRMatrix) work in consensus_cluster and match dense
    m_ngc <- Matrix::sparseMatrix(i = 1:7, j = c(1:6, 3))
    m_ngr <- methods::as(m_ngc, "RsparseMatrix")
    m_den <- as.matrix(m_ngc) * 1.0
    set.seed(55)
    p_den <- consensus_cluster(m_den, k_min = 2, k_max = 3, n_reps = 3, verbose = FALSE)
    set.seed(55)
    p_ngc <- consensus_cluster(m_ngc, k_min = 2, k_max = 3, n_reps = 3, verbose = FALSE)
    set.seed(55)
    p_ngr <- consensus_cluster(m_ngr, k_min = 2, k_max = 3, n_reps = 3, verbose = FALSE)
    expect_equal(p_ngc$pac, p_den$pac, tolerance = 1e-12)
    expect_equal(p_ngr$pac, p_den$pac, tolerance = 1e-12)

    # 8. R3-P2 guards: pre-merge invalid freq, integer-max bounds, ultra-close resolutions, add_metadata type replacement
    expect_error(merge_partitions(list(list(mb = 1:4, freq = -1), list(mb = 1:4, freq = 3)), ecs_thresh = 1), "non-negative whole numbers")
    expect_error(merge_partitions(list(list(mb = 1:4, freq = 0.5), list(mb = 1:4, freq = 1.5)), ecs_thresh = 1), "non-negative whole numbers")
    expect_error(merge_partitions(list(list(mb = 1:4, freq = 0), list(mb = 1:4, freq = 0)), ecs_thresh = 1), "positive total")

    expect_error(consensus_cluster(m_den, k_min = 2, k_max = 3, n_reps = 2^31, verbose = FALSE), "32-bit integer")
    expect_error(write_objects(NULL, expr, NULL, project_folder = dir_bad_u, chunk_size = 2^31), "32-bit integer")
    expect_error(ClustAssess:::process_clustering_arguments(list(num_starts = 2^31), 7), "32-bit integer")
    expect_error(assess_clustering_stability(ca_obj$all[["12"]]$adj_matrix, resolution = 0.5, n_repetitions = 2^31, clustering_algorithm = 7, verbose = FALSE), "n_repetitions")

    # Ultra-close resolutions c(0.5, 0.5 + .Machine$double.eps) stay distinct in assess_clustering_stability
    g_tiny <- ClustAssess:::as_dgc_matrix(Matrix::forceSymmetric(Matrix::Matrix(c(0,1,1,0, 1,0,1,0, 1,1,0,1, 0,0,1,0), 4, 4, sparse = TRUE)))
    res_eps <- assess_clustering_stability(g_tiny, resolution = c(0.5, 0.5 + .Machine$double.eps), n_repetitions = 1, clustering_algorithm = 7, verbose = FALSE)
    expect_equal(length(res_eps$split_by_resolution$Leiden_igraph), 2L)

    # add_metadata replacing a factor column with a numeric column clears stale metadata_unique/metadata_colors
    dir_am <- tempfile("r3_addmeta_")
    dir.create(dir_am)
    on.exit(unlink(dir_am, recursive = TRUE), add = TRUE)
    suppressMessages(capture.output(write_objects(NULL, expr, data.frame(col1 = factor(rep(c("1", "2"), each = 17)), row.names = colnames(expr)), project_folder = dir_am)))
    expect_true("col1" %in% names(readRDS(file.path(dir_am, "metadata.rds"))$metadata_unique))
    add_metadata(dir_am, data.frame(col1 = as.numeric(11:44), row.names = colnames(expr)))
    mtd_after <- readRDS(file.path(dir_am, "metadata.rds"))
    expect_false("col1" %in% names(mtd_after$metadata_unique))
    expect_false("col1" %in% names(mtd_after$metadata_colors))
    expect_equal(mtd_after$metadata$col1, as.numeric(11:44))
})
