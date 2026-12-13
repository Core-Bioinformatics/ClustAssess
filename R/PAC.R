#' @useDynLib ClustAssess, .registration = TRUE

calculate_dist <- function(x, dist_method, p = 2) {
    if (dist_method %in% c(
        "euclidean", "maximum", "manhattan", "canberra",
        "binary", "minkowski"
    )) {
        if (inherits(x, "Matrix")) {
            x <- as.matrix(x)
        }
        d <- stats::dist(x, method = dist_method, p = p)
    } else if (dist_method == "pearson") {
        if (ncol(x) < 2L) {
            stop("Pearson distance requires at least 2 features per subsample.")
        }
        x_mat <- as.matrix(x)
        storage.mode(x_mat) <- "double"
        row_sds <- matrixStats::rowSds(x_mat)
        if (any(!is.finite(row_sds) | row_sds == 0)) {
            stop("Pearson distance cannot be computed for constant or non-finite sample profiles.")
        }
        d <- stats::as.dist(1 - stats::cor(t(x_mat), method = "pearson"))
    } else {
        stop("Distance measure not recognized. Please choose one of euclidean,
         maximum, canberra, binary, minkowski and pearson")
    }

    return(d)
}

#' Consensus Clustering and Proportion of Ambiguously Clustered Pairs
#' @description Calculate consensus clustering and proportion of ambiguously
#' clustered pairs (PAC) with hierarchical clustering.
#'
#' @param x A samples x features normalized data matrix.
#' @param k_min The minimum number of clusters calculated.
#' @param k_max The maximum number of clusters calculated.
#' @param n_reps The total number of subsamplings and reclusterings of the data;
#' this value needs to be high enough to ensure PAC converges; convergence can
#' be assessed with pac_convergence.
#' @param p_sample The proportion of samples included in each subsample.
#' @param p_feature The proportion of features included in each subsample.
#' @param dist_method The distance measure for the distance matrix used in
#' hclust; must be one of "euclidean", "maximum", "manhattan", "canberra",
#' "binary" or "minkowski".
#' @param linkage The linkage method used in hclust; must be one of "ward.D",
#' "ward.D2", "single", "complete", "average", "mcquitty", "median" or
#' "centroid"
#' @param upper_lim The upper limit for determining whether a pair is
#' clustered ambiguously; the higher this value, the higher the PAC.
#' @param lower_lim The lower limit for determining whether a pair is
#' clustered ambiguously; the lower this value, the higher the PAC.
#' @param p_minkowski The power of the Minkowski distance.
#' @param verbose Logical value used for choosing to display a progress bar or not.
#'
#' @return A data.frame with PAC values across iterations, as well as parameter
#' values used when calling the method.
#'
#' @references Monti, S., Tamayo, P., Mesirov, J., & Golub, T. (2003).
#' Consensus clustering: a resampling-based method for class discovery and
#' visualization of gene expression microarray data. Machine learning, 52(1),
#' 91-118. https://doi.org/10.1023/A:1023949509487
#' @references Senbabaoglu, Y., Michailidis, G., & Li, J. Z. (2014).
#' Critical limitations of consensus clustering in class discovery.
#' Scientific reports, 4(1), 1-13. https://doi.org/10.1038/srep06207
#'
#' @export
#'
#' @importFrom rlang .data
#'
#' @examples
#' pac.res <- consensus_cluster(iris[, 1:4], k_max = 20)
#' pac_convergence(pac.res, k_plot = c(3, 5, 7, 9))
consensus_cluster <- function(x, k_min = 3, k_max = 100, n_reps = 100, p_sample = 0.8,
                              p_feature = 1.0, p_minkowski = 2,
                              dist_method = "euclidean", linkage = "complete",
                              lower_lim = 0.1, upper_lim = 0.9,
                              verbose = TRUE) {
    if (!is.numeric(n_reps) || length(n_reps) != 1L || !is.finite(n_reps) ||
        n_reps < 1 || n_reps != floor(n_reps) || n_reps > .Machine$integer.max) {
        stop("n_reps must be a single positive 32-bit integer.")
    }
    n_reps <- as.integer(n_reps)
    if (!is.numeric(k_min) || length(k_min) != 1L || !is.finite(k_min) ||
        k_min < 1 || k_min != floor(k_min) || k_min > .Machine$integer.max) {
        stop("k_min must be a single positive 32-bit integer.")
    }
    if (!is.numeric(k_max) || length(k_max) != 1L || !is.finite(k_max) ||
        k_max < 1 || k_max != floor(k_max) || k_max > .Machine$integer.max) {
        stop("k_max must be a single positive 32-bit integer.")
    }
    if (!is.numeric(p_sample) || length(p_sample) != 1L || !is.finite(p_sample) ||
        p_sample <= 0 || p_sample > 1) {
        stop("p_sample must be a finite numeric value in (0, 1].")
    }
    if (!is.numeric(p_feature) || length(p_feature) != 1L || !is.finite(p_feature) ||
        p_feature <= 0 || p_feature > 1) {
        stop("p_feature must be a finite numeric value in (0, 1].")
    }
    if (!is.numeric(lower_lim) || length(lower_lim) != 1L || !is.finite(lower_lim) ||
        !is.numeric(upper_lim) || length(upper_lim) != 1L || !is.finite(upper_lim) ||
        lower_lim < 0 || upper_lim > 1 || lower_lim >= upper_lim) {
        stop("lower_lim and upper_lim must be finite values with 0 <= lower_lim < upper_lim <= 1.")
    }
    if (is.null(dim(x)) || length(dim(x)) != 2L || nrow(x) < 2L || ncol(x) < 1L) {
        stop("x must be a 2D matrix or data.frame with at least 2 samples and 1 feature.")
    }
    has_non_finite <- if (inherits(x, "sparseMatrix")) {
        if ("x" %in% methods::slotNames(x)) any(!is.finite(x@x)) else FALSE
    } else if (is.data.frame(x)) {
        any(vapply(x, function(col) any(!is.finite(as.numeric(col))), logical(1)))
    } else {
        any(!is.finite(x))
    }
    if (has_non_finite) {
        stop("x must contain only finite values.")
    }
    n.samples <- as.integer(floor(p_sample * nrow(x)))
    n.features <- as.integer(floor(p_feature * ncol(x)))
    if (n.samples < 2L) {
        stop("p_sample * nrow(x) must select at least 2 samples.")
    }
    if (n.features < 1L) {
        stop("p_feature * ncol(x) must select at least 1 feature.")
    }
    k_min <- as.integer(k_min)
    k_max <- as.integer(min(k_max, n.samples))
    if (k_min > k_max) {
        stop("k_min must be at least 1 and no greater than the effective k_max.")
    }

    k_seq <- seq.int(k_min, k_max)
    n_k <- length(k_seq)
    pac_state <- consensus_pac_init_cpp(
        n_total = as.integer(nrow(x)),
        n_k = as.integer(n_k),
        lower_lim = as.numeric(lower_lim),
        upper_lim = as.numeric(upper_lim)
    )

    pac.matrix <- matrix(0, nrow = n_k, ncol = n_reps)

    if (verbose) {
        message("Calculating consensus clustering")
        pb <- progress::progress_bar$new(
            format = "[:bar] :current/:total eta: :eta  total elapsed:  :elapsed",
            total = n_reps,
            clear = FALSE,
            width = 80
        )

        pb$tick(0)
    }

    for (i in 1:n_reps) {
        if (verbose) {
            pb$tick()
        }

        sample.indices <- sample(x = nrow(x), size = n.samples, replace = FALSE)
        feature.indices <- sample(x = ncol(x), size = n.features, replace = FALSE)
        d <- calculate_dist(
            x[sample.indices, feature.indices, drop = FALSE], dist_method,
            p_minkowski
        )
        tree <- fastcluster::hclust(d, method = linkage)
        cuts <- stats::cutree(tree, k = k_seq)
        cuts_mat <- if (is.matrix(cuts)) cuts else matrix(cuts, ncol = 1L)
        storage.mode(cuts_mat) <- "integer"

        pac.matrix[, i] <- consensus_pac_step_cpp(
            pac_state,
            as.integer(sample.indices),
            cuts_mat
        )
    }

    convergence <- data.frame(
        dist_method = dist_method,
        linkage = linkage,
        iteration = rep(seq_len(n_reps), each = n_k),
        pac = as.vector(pac.matrix),
        lower_lim = lower_lim,
        upper_lim = upper_lim,
        n.clusters = rep(k_seq, times = n_reps),
        p_sample = p_sample,
        p_feature = p_feature
    )

    return(convergence)
}


#' PAC Convergence Plot
#' @description Plot PAC across iterations for a set of k to assess convergence.
#'
#' @param pac_res The data.frame output by consensus_cluster.
#' @param k_plot A vector with values of k to plot.
#'
#' @return A ggplot2 object with the convergence plot. Convergence has been
#' reached when the lines flatten out across k_plot values.
#' out across
#' @export
#'
#' @importFrom rlang .data
#'
#' @examples
#' pac.res <- consensus_cluster(iris[, 1:4], k_max = 20)
#' pac_convergence(pac.res, k_plot = c(3, 5, 7, 9))
pac_convergence <- function(pac_res, k_plot) {
    conv <- pac_res %>% dplyr::filter(.data$n.clusters %in% k_plot)
    conv$n.clusters <- as.factor(conv$n.clusters)

    ggplot2::ggplot(
        data = conv,
        ggplot2::aes(
            x = .data$iteration, y = .data$pac,
            color = .data$n.clusters,
            group = .data$n.clusters
        )
    ) +
        ggplot2::geom_line() +
        ggplot2::labs(title = "PAC convergence")
}


#' PAC Landscape Plot
#' @description Plot final PAC values across range of k to find optimal number
#' of clusters.
#'
#' @param pac_res The data.frame output by consensus_cluster.
#' @param n_shade The PAC values across the last n_shade iterations will be
#' shaded to illustrate the how stable the PAC score is.
#'
#' @return A ggplot2 object with the final PAC vs k plot. A local minimum in the
#' landscape indicates an especially stable value of k.
#' @export
#'
#' @importFrom rlang .data
#'
#' @examples
#' pac.res <- consensus_cluster(iris[, 1:4], k_max = 20)
#' pac_landscape(pac.res)
pac_landscape <- function(pac_res, n_shade = max(pac_res$iteration) / 5) {
    # threshold n_shade
    if (n_shade > max(pac_res$iteration)) {
        n_shade <- max(pac_res$iteration)
    }
    n_shade <- max(1L, as.integer(floor(n_shade)))

    # create data frame with shaded regions
    pac.df <- pac_res %>%
        dplyr::group_by(.data$n.clusters) %>%
        dplyr::slice_max(n = n_shade, order_by = .data$iteration) %>%
        dplyr::mutate(pmin = min(.data$pac), pmax = max(.data$pac)) %>%
        dplyr::slice_max(n = 1, order_by = .data$iteration)

    ggplot2::ggplot(
        data = pac.df,
        ggplot2::aes(x = .data$n.clusters, y = .data$pac)
    ) +
        ggplot2::geom_line(color = "blue") +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$pmin, ymax = .data$pmax), alpha = 0.2) +
        ggplot2::scale_color_gradient() +
        ggplot2::labs(title = "Final PAC values")
}
