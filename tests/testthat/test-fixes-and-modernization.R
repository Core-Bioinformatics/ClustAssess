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

    # Weight validation in weighted_element_consistency
    expect_error(weighted_element_consistency(list(1:4, 1:4), weights = c(0.5, 0.5)), "greater than 1")
    expect_error(weighted_element_consistency(list(1:4, 1:4), weights = c(1, 1, 1)), "same length")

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
    expect_identical(ClustAssess:::process_clustering_arguments(list(num_iters = 3), 6)$num_iters, 3)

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
    expect_match(app_txt, "landing_loaded")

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

test_that("Shiny modules handle overlapping renames, Jaccard marginals, Group 2 ordering, and margin clicks", {
    skip_if_not_installed("shiny")

    # Save and restore pkg_env state touched by testServer
    penv <- ClustAssess:::pkg_env
    old_names <- ls(penv, all.names = TRUE)
    on.exit({
        cur_names <- ls(penv, all.names = TRUE)
        rm(list = setdiff(cur_names, old_names), envir = penv)
    }, add = TRUE)

    # 1. Overlapping cell annotation swap (A -> B, B -> A)
    mtd_df <- data.frame(
        cl = factor(c("A", "A", "B", "B")),
        cl2 = factor(c("X", "Y", "X", "Y")),
        stringsAsFactors = FALSE
    )
    penv$metadata_temp <- shiny::reactiveVal(mtd_df)
    penv$metadata_unique_temp <- shiny::reactiveVal(list(cl = c("A", "B"), cl2 = c("X", "Y")))
    penv$discrete_colors <- list("2" = c("#111111", "#222222"))
    penv$annotation_button <- shiny::reactiveVal(-1)
    penv$dimension <- shiny::reactiveVal(c(1000, 800))
    penv$height_ratio <- 0.6

    shiny::testServer(ClustAssess:::server_cell_annotation, {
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
    swapped_vals <- as.character(shiny::isolate(penv$metadata_temp())$swapped)
    expect_identical(swapped_vals, c("B", "B", "A", "A"))

    # 2. Comparison Jaccard grid preserves full marginals when subsetting displayed groups
    shiny::testServer(ClustAssess:::server_comparison_metadata_table_barplot, {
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
