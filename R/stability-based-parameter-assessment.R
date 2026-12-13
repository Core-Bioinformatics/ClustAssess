# TODO check user interrupt
# TODO add logging options to files - maybe verbose lvels
#' @importFrom foreach %dopar%
NULL

ranking_functions <- list(
    "median" = stats::median,
    "max" = max,
    "top_qt" = function(arr) {
        stats::fivenum(arr)[4]
    },
    "top_qt_max" = function(arr) {
        arr_summary <- stats::fivenum(arr)
        arr_summary[4] + arr_summary[5]
    },
    "iqr" = function(arr) {
        arr_summary <- stats::fivenum(arr)
        arr_summary[2] - arr_summary[4]
    },
    "iqr_median" = function(arr) {
        arr_summary <- stats::fivenum(arr)
        arr_summary[3] - (arr_summary[4] - arr_summary[2])
    },
    "iqr_median_coeff" = function(arr) {
        arr_summary <- stats::fivenum(arr)
        arr_summary[3] / (arr_summary[4] - arr_summary[2])
    },
    "mean" = mean
)

# wrapper of the Seurat's `FindClusters` method, that returns
# only the membership vector
seurat_clustering <- function(object, resolution, seed, algorithm = 3, num_start = 10, num_iter = 10, ...) {
    if (algorithm %in% 1:3) {
        if (!inherits(object, "dgCMatrix")) {
            object <- as_dgc_matrix(object)
        }
        cluster_result <- Seurat::FindClusters(
            object,
            resolution = resolution,
            random.seed = seed,
            algorithm = algorithm,
            n.start = num_start,
            n.iter = num_iter,
            ...
        )
        return(as.integer(cluster_result[[colnames(cluster_result)[1]]]))
    }

    require_optional_packages(
        "leiden",
        "Leiden clustering via the Python 'leiden' package (clustering_algorithm = 4 or 5)"
    )
    if (algorithm == 5) {
        if (isTRUE(getOption("ClustAssess.warn_alg5_per_call", FALSE))) {
            warning(
                "clustering_algorithm = 5 ('Leiden_matrix') densifies the full adjacency matrix and is deprecated; prefer clustering_algorithm = 7 ('Leiden_igraph') or 6 ('Leidenbase').",
                call. = FALSE
            )
        }
        object <- methods::as(object = object, Class = "matrix")
    } else if (!(inherits(object, "igraph"))) {
        object <- Seurat::as.sparse(object)
        object <- igraph::graph_from_adjacency_matrix(
            adjmatrix = object,
            weighted = TRUE
        )
    }

    cluster_result <- leiden::leiden(
        object = object,
        weights = NULL,
        resolution_parameter = resolution,
        n_iterations = num_iter,
        seed = seed
    )
    return(cluster_result)
}

# Leiden with leidenbase. The partition type is Seurat's: modularity with a
# resolution parameter, on the same scale as Louvain and SLM (leidenbase
# itself defaults to the Constant Potts Model). `edge_weights` are the weights
# of the edges of `g`, read once for all starts.
leiden_clustering <- function(g,
                              resolution,
                              seed,
                              initial_membership = NULL,
                              num_iter = 10,
                              num_starts = 1,
                              partition_type = "RBConfigurationVertexPartition",
                              edge_weights = igraph::E(g)$weight,
                              ...) {
    require_optional_packages(
        "leidenbase",
        "Leiden clustering via 'leidenbase' (clustering_algorithm = 6)"
    )
    best_mb <- NULL
    best_quality <- NULL

    # leidenbase seeds itself from the clock when it gets no seed, so several
    # starts get seeds drawn from `seed`. R's random number state is then put
    # back as set.seed() left it, for the steps that follow.
    if (num_starts > 1) {
        set.seed(seed)
        seeded_state <- get(".Random.seed", envir = globalenv())
        start_seeds <- sample.int(.Machine$integer.max, num_starts)
        assign(".Random.seed", seeded_state, envir = globalenv())
    }

    for (i in seq_len(num_starts)) {
        starting_seed <- seed
        if (num_starts > 1) {
            starting_seed <- start_seeds[[i]]
        }
        cluster_result <- leidenbase::leiden_find_partition(
            igraph = g,
            partition_type = partition_type,
            edge_weights = edge_weights,
            resolution_parameter = resolution,
            num_iter = num_iter,
            seed = starting_seed,
            initial_membership = initial_membership,
            ...
        )

        if (is.null(best_quality) || cluster_result$quality > best_quality) {
            best_quality <- cluster_result$quality
            best_mb <- cluster_result$membership
        }
    }

    return(best_mb)
}

# Symmetrized igraph representation for native C Leiden (algorithm 7).
# Symmetric matrices preserve edge weights once; asymmetric matrices and
# directed igraphs assign explicit unit weights where unweighted and collapse
# opposing directed edges by summing weights so matrix and igraph inputs agree.
igraph_leiden_graph <- function(object) {
    if (inherits(object, "igraph")) {
        g <- object
        if (igraph::is_directed(g)) {
            if (is.null(igraph::E(g)$weight)) {
                igraph::E(g)$weight <- rep(1, igraph::ecount(g))
            }
            g <- igraph::as_undirected(g, mode = "collapse", edge.attr.comb = "sum")
        }
        return(list(graph = g, weights = igraph::E(g)$weight))
    }

    if (!inherits(object, "dgCMatrix")) {
        object <- as_dgc_matrix(object)
    }
    object <- Matrix::drop0(object)
    if (Matrix::isSymmetric(object)) {
        g <- igraph::graph_from_adjacency_matrix(
            adjmatrix = object,
            mode = "undirected",
            weighted = TRUE
        )
    } else {
        g <- igraph::graph_from_adjacency_matrix(
            adjmatrix = object,
            mode = "directed",
            weighted = TRUE
        )
        if (is.null(igraph::E(g)$weight)) {
            igraph::E(g)$weight <- rep(1, igraph::ecount(g))
        }
        g <- igraph::as_undirected(g, mode = "collapse", edge.attr.comb = "sum")
    }
    list(graph = g, weights = igraph::E(g)$weight)
}

# Native C Leiden via igraph::cluster_leiden(). Defaults to the modularity
# objective (matching Louvain/SLM/leidenbase RBConfiguration resolution scale)
# and handles directed/asymmetric inputs consistently via igraph_leiden_graph().
igraph_leiden_clustering <- function(g,
                                     resolution,
                                     seed,
                                     initial_membership = NULL,
                                     num_iter = 10,
                                     num_starts = 1,
                                     objective_function = "modularity",
                                     beta = 0.01,
                                     edge_weights = igraph::E(g)$weight,
                                     verbose = NULL,
                                     ...) {
    if (!is.numeric(num_starts) || length(num_starts) != 1L || !is.finite(num_starts) ||
        num_starts < 1 || num_starts != floor(num_starts)) {
        stop("num_starts must be a single positive integer.", call. = FALSE)
    }
    if (!is.numeric(num_iter) || length(num_iter) != 1L || !is.finite(num_iter) ||
        num_iter < 1 || num_iter != floor(num_iter)) {
        stop("num_iter must be a single positive integer.", call. = FALSE)
    }
    num_starts <- as.integer(num_starts)
    num_iter <- as.integer(num_iter)

    if (igraph::is_directed(g)) {
        if (is.null(igraph::E(g)$weight)) {
            igraph::E(g)$weight <- rep(1, igraph::ecount(g))
        }
        g <- igraph::as_undirected(g, mode = "collapse", edge.attr.comb = "sum")
        edge_weights <- igraph::E(g)$weight
    }

    extra_args <- list(...)
    if ("n_iterations" %in% names(extra_args)) {
        extra_iters <- extra_args$n_iterations
        if (!is.numeric(extra_iters) || length(extra_iters) != 1L || !is.finite(extra_iters) ||
            extra_iters < 1 || extra_iters != floor(extra_iters)) {
            stop("n_iterations must be a single positive integer.", call. = FALSE)
        }
        num_iter <- as.integer(extra_iters)
        extra_args$n_iterations <- NULL
    }
    if ("weights" %in% names(extra_args)) {
        w_override <- extra_args$weights
        if (!is.null(w_override) && !(length(w_override) == 1L && is.na(w_override))) {
            if (!is.numeric(w_override) || length(w_override) != igraph::ecount(g) ||
                any(!is.finite(w_override)) || any(w_override < 0)) {
                stop("weights must be NULL, NA, or a finite non-negative numeric vector matching the edge count.", call. = FALSE)
            }
        }
        edge_weights <- w_override
        extra_args$weights <- NULL
    }
    if ("partition_type" %in% names(extra_args)) {
        pt <- as.character(extra_args$partition_type)
        valid_mod_pt <- c("RBConfigurationVertexPartition")
        valid_cpm_pt <- c("CPMVertexPartition")
        is_compatible <- length(pt) == 1L && (
            (identical(objective_function, "modularity") && pt %in% valid_mod_pt) ||
            (identical(objective_function, "CPM") && pt %in% valid_cpm_pt)
        )
        if (!is_compatible) {
            stop(
                sprintf(
                    "partition_type = '%s' is not compatible with igraph Leiden objective_function = '%s'.",
                    paste(pt, collapse = ","),
                    paste(objective_function, collapse = ",")
                ),
                call. = FALSE
            )
        }
        extra_args$partition_type <- NULL
    }
    valid_formals <- setdiff(
        names(formals(igraph::cluster_leiden)),
        c("graph", "objective_function", "weights", "resolution", "resolution_parameter", "beta", "initial_membership", "n_iterations", "...")
    )
    extra_names <- names(extra_args)
    if (length(extra_names) > 0L) {
        unknown_extra <- setdiff(extra_names, valid_formals)
        if (length(unknown_extra) > 0L) {
            stop(
                sprintf("Unknown or unsupported argument(s) for clustering_algorithm = 7 ('Leiden_igraph'): %s.", paste(unknown_extra, collapse = ", ")),
                call. = FALSE
            )
        }
        extra_args <- extra_args[intersect(extra_names, valid_formals)]
    }

    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) {
        old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    }
    on.exit({
        if (had_seed) {
            assign(".Random.seed", old_seed, envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
            rm(".Random.seed", envir = globalenv())
        }
    }, add = TRUE)

    if (num_starts > 1L) {
        set.seed(seed)
        start_seeds <- sample.int(.Machine$integer.max, num_starts)
    } else {
        start_seeds <- seed
    }

    res_arg <- if ("resolution" %in% names(formals(igraph::cluster_leiden))) {
        "resolution"
    } else {
        "resolution_parameter"
    }

    best_mb <- NULL
    best_quality <- NULL
    for (i in seq_len(num_starts)) {
        set.seed(start_seeds[[i]])
        call_args <- c(
            list(
                graph = g,
                objective_function = objective_function,
                weights = edge_weights,
                beta = beta,
                initial_membership = initial_membership,
                n_iterations = num_iter
            ),
            stats::setNames(list(resolution), res_arg),
            extra_args
        )
        cluster_result <- do.call(igraph::cluster_leiden, call_args)
        qual <- cluster_result$quality
        if (is.null(qual) || !is.finite(qual)) {
            qual <- -Inf
        }
        if (is.null(best_quality) || qual > best_quality) {
            best_quality <- qual
            best_mb <- as.integer(igraph::membership(cluster_result))
        }
    }

    return(best_mb)
}

clustering_functions <- function(object,
                                 resolution,
                                 seed,
                                 algorithm = 4,
                                 num_iters = 10,
                                 num_starts = 10,
                                 ...) {
    # FIXME change it to 1:3 once you will be able to share an igraph
    if (algorithm %in% 1:5) {
        return(seurat_clustering(
            object = object,
            resolution = resolution,
            seed = seed,
            algorithm = algorithm,
            num_start = num_starts,
            num_iter = num_iters,
            ...
        ))
    }

    if (algorithm == 7) {
        graph <- igraph_leiden_graph(object)
        return(
            igraph_leiden_clustering(
                g = graph$graph,
                resolution = resolution,
                seed = seed,
                num_iter = num_iters,
                num_starts = num_starts,
                edge_weights = graph$weights,
                ...
            )
        )
    }

    graph <- leiden_graph(object)

    return(
        leiden_clustering(
            g = graph$graph,
            resolution = resolution,
            seed = seed,
            num_iter = num_iters,
            num_starts = num_starts,
            edge_weights = graph$weights,
            ...
        )
    )
}

# The igraph that leidenbase clusters for an adjacency matrix, with its edge
# weights: a matrix of ones is a directed nearest-neighbour graph, any other
# matrix an undirected weighted graph. An igraph is used as it is.
leiden_graph <- function(object) {
    if (!inherits(object, "igraph")) {
        if (!inherits(object, "dgCMatrix")) {
            object <- as_dgc_matrix(object)
        }
        object <- Matrix::drop0(object)
        is_nn <- all(object@x == 1)
        if (is_nn) {
            object <- igraph::graph_from_adjacency_matrix(
                adjmatrix = object,
                mode = "directed"
            )
        } else {
            object <- igraph::graph_from_adjacency_matrix(
                adjmatrix = object,
                mode = "undirected",
                weighted = TRUE
            )
        }
    }

    list(graph = object, weights = igraph::E(object)$weight)
}

# leiden_graph() that keeps its result for the last adjacency matrix, so that
# consecutive clusterings of one graph, at several resolutions and seeds,
# build its igraph and read its weights once. The matrix is compared with a
# copy of its data, because shared memory can change in place. An igraph is
# used as it is.
remembering_leiden_graph <- function(leiden_graph_fn = leiden_graph,
                                     unshared_copy_fn = unshared_copy) {
    force(leiden_graph_fn)
    force(unshared_copy_fn)
    last_copy <- NULL
    last_graph <- NULL
    function(object) {
        if (inherits(object, "igraph")) {
            return(leiden_graph_fn(object))
        }
        if (is.null(last_graph) || !identical(object, last_copy)) {
            last_graph <<- leiden_graph_fn(object)
            last_copy <<- unshared_copy_fn(object)
        }
        last_graph
    }
}

# A copy of a matrix whose numbers do not share memory with it: the data of
# each logical, integer, double, complex or raw slot, whatever its class, is
# copied to new storage, with the slot's attributes.
unshared_copy <- function(object) {
    for (name in methods::slotNames(object)) {
        value <- methods::slot(object, name)
        if (typeof(value) %in% c("logical", "integer", "double", "complex", "raw")) {
            copy <- vector(typeof(value), length(value))
            copy[] <- value
            attributes(copy) <- attributes(value)
            methods::slot(object, name, check = FALSE) <- copy
        }
    }
    object
}

prepare_clustering_functions_for_workers <- function() {
    worker_clustering_functions <- clustering_functions
    worker_env <- new.env(parent = baseenv())

    worker_as_dgc_matrix <- as_dgc_matrix
    environment(worker_as_dgc_matrix) <- worker_env
    worker_require_optional_packages <- require_optional_packages
    environment(worker_require_optional_packages) <- worker_env
    worker_unshared_copy <- unshared_copy
    environment(worker_unshared_copy) <- worker_env
    worker_remembering_leiden_graph <- remembering_leiden_graph
    environment(worker_remembering_leiden_graph) <- worker_env

    worker_leiden_graph <- leiden_graph
    environment(worker_leiden_graph) <- worker_env
    worker_igraph_leiden_graph <- igraph_leiden_graph
    environment(worker_igraph_leiden_graph) <- worker_env
    worker_seurat_clustering <- seurat_clustering
    environment(worker_seurat_clustering) <- worker_env
    worker_leiden_clustering <- leiden_clustering
    environment(worker_leiden_clustering) <- worker_env
    worker_igraph_leiden_clustering <- igraph_leiden_clustering
    environment(worker_igraph_leiden_clustering) <- worker_env

    worker_env$as_dgc_matrix <- worker_as_dgc_matrix
    worker_env$require_optional_packages <- worker_require_optional_packages
    worker_env$seurat_clustering <- worker_seurat_clustering
    worker_env$leiden_clustering <- worker_leiden_clustering
    worker_env$igraph_leiden_clustering <- worker_igraph_leiden_clustering
    worker_env$leiden_graph <- worker_remembering_leiden_graph(worker_leiden_graph, worker_unshared_copy)
    worker_env$igraph_leiden_graph <- worker_remembering_leiden_graph(worker_igraph_leiden_graph, worker_unshared_copy)
    environment(worker_clustering_functions) <- worker_env
    worker_clustering_functions
}

#### Automatic ####
rank_configs <- function(ecc_list, rank_by = "top_qt_max", return_type = "order") {
    if (!(rank_by %in% names(ranking_functions))) {
        rank_by <- "top_qt_max"
    }

    ranking_fun <- ranking_functions[[rank_by]]
    scores <- sapply(ecc_list, ranking_fun)

    if (return_type == "order") {
        return(order(scores, decreasing = TRUE))
    }

    return(length(ecc_list) + 1 - rank(scores, ties.method = "first"))
}

#' Assessment of Stability for Graph Clustering
#' @description Evaluates the stability of different graph clustering methods
#' in the clustering pipeline. The method will iterate through different values of
#' the resolution parameter and compare, using the EC Consistency score, the
#' partitions obtained at different seeds.
#'
#' @param expression_matrix An expression matrix having the features on the rows
#' and the cells on the columns.
#' @param n_repetitions The number of repetitions of applying the pipeline with
#' different seeds; ignored if `seed_sequence` is provided by the user.
#' @param n_neigh_sequence A sequence of the number of nearest neighbours.
#' @param resolution_sequence A sequence of resolution values. The resolution parameter
#' controls the coarseness of the clustering. The higher the resolution, the more
#' clusters will be obtained. The resolution parameter is used in the community
#' detection algorithms.
#' @param features_sets A list of the feature sets. A feature set is a list of genes
#' from the expression matrix that will be used in the dimensionality reduction.
#' @param steps A list with the same names as `features_sets`, containing numeric
#' vectors of subset sizes. Values below one or above the feature-set size,
#' including infinities, use all features before integer truncation. Counts are
#' sorted and deduplicated; missing values (`NA` and `NaN`) are omitted, as in
#' [assess_feature_stability()].
#' @param seed_sequence A custom seed sequence; if the value is NULL, the
#' sequence will be built starting from 1 with a step of 100.
#' @param graph_reduction_embedding The type of dimensionality reduction used for
#' the graph construction. The options are "PCA" and "UMAP". Defaults to `PCA`.
#' @param include_umap_nn_assessment A boolean value indicating if the UMAP embeddings
#' will be used for the nearest neighbours assessment. Defaults to `FALSE`.
#' @param n_top_configs The number of top configurations that will be used for the
#' downstream analysis in the dimensionality reduction step. Defaults to `3`.
#' @param ranking_criterion The criterion used for ranking the configurations from
#' the dimensionality reduction step. The options are "iqr", "median", "max", "top_qt",
#' "top_qt_max", "iqr_median", "iqr_median_coeff" and "mean". Defaults to `iqr`.
#' @param overall_summary A function used to summarize the stability of the configurations
#' from the dimensionality reduction step across the different resolution values.
#' The options are "median", "max", "top_qt", "top_qt_max", "iqr", "iqr_median",
#' "iqr_median_coeff" and "mean". Defaults to `median`.
#' @param ecs_threshold The ECS threshold used for merging similar clusterings.
#' @param matrix_processing A function that will be used to process the data matrix
#' by using a dimensionality reduction technique. The function should have
#' one parameter, the data matrix, and should return an embedding describing the
#' reduced space. By default, the function will use the precise PCA method with
#' `prcomp`. Each selected configuration's `stable_config$n_pcs` records the
#' actual number of columns in its returned embedding, including for custom
#' processors. See [make_pca_matrix_processing()] for explicit PCA alternatives
#' and their component-count and thread settings.
#' The processor receives a cells-by-features matrix. Default BLAS thread control
#' is used only when the optional `RhpcBLASctl` package is installed.
#' @param umap_arguments A list containing the arguments that will be passed to the
#' UMAP function. Refer to the `uwot::umap` function for more details.
#' @param prune_value Argument indicating whether to prune the SNN graph. If the
#' value is 0, the graph won't be pruned. If the value is between 0 and 1, the
#' edges with weight under the pruning value will be removed. If the value is
#' -1, the highest pruning value will be calculated automatically and used.
#' @param algorithm_dim_reduction An index indicating the community detection
#' algorithm that will be used in the Dimensionality reduction step.
#' @param algorithm_graph_construct An index indicating the community detection
#' algorithm that will be used in the Graph construction step.
#' @param algorithms_clustering_assessment An index indicating which community
#' detection algorithm will be used for the clustering step: Louvain (1),
#' Louvain refined (2), SLM (3), Leiden with the `leiden` package (4, or 5 for
#' a dense matrix, deprecated), Leiden with the `leidenbase` package (6), or
#' native C Leiden with `igraph::cluster_leiden()` (7). More details can be
#' found in Seurat's `FindClusters` function.
#' @param clustering_arguments A list containing the arguments that will be passed to the
#' community detection algorithm, such as the number of iterations and the number of starts.
#' Refer to the Seurat's `FindClusters` function for more details.
#' @param verbose Boolean value used for displaying the progress
#' of the assessment.
#' @param temp_file The path to the file where the object will be saved.
#' @param save_temp A boolean value indicating if the object
#' will be saved to a file.
#' @param compute_umap_embeddings A boolean indicating whether to compute and
#' return stored feature UMAP embeddings. Keep the default `TRUE` for feature
#' plots, Shiny apps exported with `write_shiny_app()`, and Monocle conversions
#' with `create_monocle_from_clustassess()` that use these embeddings.
#' The stored embeddings are not used to calculate stability scores, but computing
#' them resets and consumes R's global RNG state. Later unseeded stochastic steps,
#' such as custom `matrix_processing` or UMAP graph reduction, can therefore differ
#' when this option changes. Manage seeds in those steps if comparable results are
#' required. Exact PCA and processors from `make_pca_matrix_processing()` do not
#' depend on that intervening RNG state.
#' If UMAP wins the graph assessment, the selected configuration's `umap` is the
#' graph-building embedding when this option is `TRUE`. Setting it to `FALSE`
#' omits stored embeddings, but does not skip UMAP needed for graph assessment.
#' @param return_nn_idx A boolean indicating whether to keep the precomputed
#' nearest-neighbor index inside returned graph-stability objects. This matrix
#' belongs to the winning PCA or UMAP representation. Defaults to `TRUE`.
#'
#' @details
#' Forced garbage collection at pipeline cleanup points is opt-in through
#' `options(ClustAssess.force_gc = TRUE)`. R's normal automatic garbage collection
#' remains active when this option is unset or `FALSE`.
#'
#' With `include_umap_nn_assessment = TRUE`, PCA and UMAP summaries are ranked
#' together. For a UMAP winner, the first partition returned by
#' [merge_partitions()] for the selected graph type and neighbor count supplies
#' the seed: frequency ordering with agreement tie-breaking is unchanged. The
#' selected UMAP is recomputed once with this seed, the recorded worker RNG kinds,
#' and the same normalized, single-thread UMAP arguments, then used for the final
#' graph. This replay restores the caller's RNG kinds and state afterward. Its
#' seed is recorded in `stable_config$umap_seed`. PCA winners do not have this field.
#' This avoids retaining every seed's embedding or neighbor matrix.
#' Seed results are merged in their supplied order, without sorting seed values.
#' This representative-graph rule is a workflow policy, not a claim that the
#' chosen embedding is uniquely optimal. The `feature_stability$embedding_list`
#' entries remain the original feature-stage plotting embeddings; only the
#' selected configuration's `umap` is replaced by a winning graph's embedding.
#'
#' Native C Leiden (`clustering_algorithm = 7`, `"Leiden_igraph"`) restores the
#' caller's `.Random.seed` after each clustering call, whereas `leidenbase`
#' (`clustering_algorithm = 6`) retains its legacy seeded behavior across multi-start
#' draws; both backends produce deterministic results for fixed seeds.
#'
#' @return A list with class `"ClustAssess"` containing:
#'
#' * `feature_stability` - dimensionality-reduction stability summaries (`by_steps`,
#'   `incremental`, and `embedding_list`) across feature sets and subset sizes.
#' * One named entry per feature set in `features_sets`, containing the top
#'   `n_top_configs` selected feature-size configurations (each with `pca`, `umap`
#'   when `compute_umap_embeddings = TRUE`, `stable_config`, `nn_conn_comps`,
#'   `nn_stability`, `adj_matrix`, and `clustering_stability`) plus `feature_list`.
#'
#' @export
#' @examples
#' \dontrun{
#' set.seed(2024)
#' # create an already-transposed artificial expression matrix
#' expr_matrix <- matrix(
#'     c(runif(20 * 10), runif(30 * 10, min = 3, max = 4)),
#'     nrow = 10, byrow = FALSE
#' )
#' colnames(expr_matrix) <- as.character(seq_len(ncol(expr_matrix)))
#' rownames(expr_matrix) <- paste("feature", seq_len(nrow(expr_matrix)))
#'
#' autom_object <- automatic_stability_assessment(
#'     expression_matrix = expr_matrix,
#'     n_repetitions = 3,
#'     n_neigh_sequence = c(5),
#'     resolution_sequence = c(0.1, 0.5),
#'     features_sets = list(
#'         "set1" = rownames(expr_matrix)
#'     ),
#'     steps = list(
#'         "set1" = c(5, 7)
#'     ),
#'     umap_arguments = list(
#'         # the following parameters have been modified
#'         # from the default values to ensure that
#'         # the function will run under 5 seconds
#'         n_neighbors = 3,
#'         approx_pow = TRUE,
#'         n_epochs = 0,
#'         init = "random",
#'         min_dist = 0.3
#'     ),
#'     n_top_configs = 1,
#'     algorithms_clustering_assessment = 1,
#'     save_temp = FALSE,
#'     verbose = FALSE
#' )
#'
#' # the object can be further used to plot the assessment results
#' plot_feature_overall_stability_boxplot(autom_object$feature_stability)
#' plot_n_neigh_ecs(autom_object$set1$"5"$nn_stability)
#' plot_k_n_partitions(autom_object$set1$"5"$clustering_stability)
#' }
automatic_stability_assessment <- function(expression_matrix,
                                           n_repetitions,
                                           n_neigh_sequence,
                                           resolution_sequence,
                                           features_sets,
                                           steps,
                                           seed_sequence = NULL,
                                           graph_reduction_embedding = "PCA",
                                           include_umap_nn_assessment = FALSE,
                                           n_top_configs = 3,
                                           ranking_criterion = "iqr",
                                           overall_summary = "median",
                                           ecs_threshold = 1, # do we really need it?,
                                           matrix_processing = function(dt_mtx, actual_npcs = 30, ...) {
                                               # WARNING using more threads will lead to slightly different results
                                               # check using RhpcBLASctl::blas_get_num_procs()
                                               actual_npcs <- min(actual_npcs, max(1L, ncol(dt_mtx) %/% 2))
                                               control_blas <- is_package_installed("RhpcBLASctl")
                                               if (control_blas) {
                                                   RhpcBLASctl::blas_set_num_threads(foreach::getDoParWorkers())
                                                   on.exit(RhpcBLASctl::blas_set_num_threads(1), add = TRUE)
                                               }
                                               embedding <- stats::prcomp(x = dt_mtx, rank. = actual_npcs)$x

                                               rownames(embedding) <- rownames(dt_mtx)
                                               colnames(embedding) <- paste0("PC_", seq_len(ncol(embedding)))

                                               return(embedding)
                                            },
                                            umap_arguments = list(),
                                            prune_value = -1,
                                            algorithm_dim_reduction = 1,
                                           algorithm_graph_construct = 1,
                                           algorithms_clustering_assessment = 1:3,
                                           clustering_arguments = list(),
                                           verbose = TRUE,
                                            temp_file = NULL,
                                            save_temp = TRUE,
                                            compute_umap_embeddings = TRUE,
                                            return_nn_idx = TRUE) {
    if (!is.logical(compute_umap_embeddings) ||
        length(compute_umap_embeddings) != 1 ||
        is.na(compute_umap_embeddings)) {
        stop("compute_umap_embeddings parameter should be a single boolean value")
    }

    if (!is.logical(return_nn_idx) ||
        length(return_nn_idx) != 1 ||
        is.na(return_nn_idx)) {
        stop("return_nn_idx parameter should be a single boolean value")
    }

    is_partial_checkpoint <- function(path) {
        existing_tmp <- tryCatch(readRDS(path), error = function(e) NULL)
        isTRUE(attr(existing_tmp, "clustassess_partial"))
    }
    can_write_temp <- isTRUE(save_temp) && !is.null(temp_file)
    if (can_write_temp && file.exists(temp_file) && !is_partial_checkpoint(temp_file)) {
        warning(
            sprintf(
                "Checkpoint file '%s' already exists and is not a partial ClustAssess checkpoint; leaving it untouched.",
                temp_file
            ),
            call. = FALSE
        )
        can_write_temp <- FALSE
    }
    write_checkpoint <- function(obj, partial = TRUE) {
        if (!can_write_temp) {
            return(invisible(NULL))
        }
        attr(obj, "clustassess_partial") <- if (partial) TRUE else NULL
        save_rds_atomic(obj, temp_file)
    }
    cell_names <- colnames(expression_matrix)
    if (is.null(cell_names)) {
        cell_names <- paste0("cell_", seq_len(ncol(expression_matrix)))
        colnames(expression_matrix) <- cell_names
    }

    n_top_configs <- validate_positive_int_scalar(n_top_configs, "n_top_configs")
    if (!is.list(features_sets) || length(features_sets) == 0L) {
        stop("features_sets must be a non-empty list with unique non-empty names.")
    }
    if (!is.list(steps) || length(steps) == 0L) {
        stop("steps must be a non-empty list with unique non-empty names.")
    }
    validate_feature_set_names(names(features_sets), "features_sets")
    validate_feature_set_names(names(steps), "steps")
    feature_set_names <- names(steps)
    if (!setequal(feature_set_names, names(features_sets))) {
        missing_in_features <- setdiff(feature_set_names, names(features_sets))
        missing_in_steps <- setdiff(names(features_sets), feature_set_names)
        stop(sprintf(
            "features_sets and steps must have the same names (missing in features_sets: %s; missing in steps: %s).",
            if (length(missing_in_features) > 0L) paste(missing_in_features, collapse = ", ") else "none",
            if (length(missing_in_steps) > 0L) paste(missing_in_steps, collapse = ", ") else "none"
        ))
    }
    n_configs <- length(feature_set_names)
    total_nconfigs <- 0

    # FEATURE STABILITY
    # sort the steps in an increasing order; the stable configurations keep
    # the number type of the given steps
    step_modes <- list()
    for (set_name in feature_set_names) {
        step_modes[[set_name]] <- storage.mode(steps[[set_name]])
        steps[[set_name]] <- normalize_feature_steps(steps[[set_name]], length(features_sets[[set_name]]))
    }

    feature_stability_object <- list(
        by_steps = list(),
        incremental = list(),
        embedding_list = list(),
        pca_list = list()
    )

    if (verbose) {
        print(glue::glue("[{Sys.time()}] Assessing the stability of the dimensionality reduction"))
    }

    for (set_name in feature_set_names) {
        if (verbose) {
            print(set_name)
        }
        temp_object <- assess_feature_stability(
            data_matrix = expression_matrix,
            feature_set = features_sets[[set_name]],
            steps = steps[[set_name]],
            feature_type = set_name,
            resolution = resolution_sequence,
            n_repetitions = n_repetitions,
            seed_sequence = seed_sequence,
            graph_reduction_type = graph_reduction_embedding,
            ecs_thresh = ecs_threshold,
            matrix_processing = matrix_processing,
            umap_arguments = umap_arguments,
            compute_umap_embeddings = compute_umap_embeddings,
            prune_value = prune_value,
            clustering_algorithm = algorithm_dim_reduction,
            clustering_arguments = clustering_arguments,
            verbose = verbose
        )

        feature_stability_object$by_steps[[set_name]] <- temp_object$by_steps[[1]]
        feature_stability_object$incremental[[set_name]] <- temp_object$incremental[[1]]
        feature_stability_object$embedding_list[[set_name]] <- temp_object$embedding_list[[1]]

        # NOTE only for backwards compatability reasons
        if (!is.null(temp_object$pca_list)) {
            feature_stability_object$pca_list[[set_name]] <- temp_object$pca_list[[1]]
        }

        write_checkpoint(feature_stability_object, partial = TRUE)
    }

    feature_configs <- list(feature_stability = feature_stability_object)
    write_checkpoint(feature_configs, partial = TRUE)

    if (verbose) {
        print(glue::glue("[{Sys.time()}] Choosing the top {n_top_configs}"))
    }

    for (i in seq_along(feature_set_names)) {
        set_name <- feature_set_names[i]
        # rank the sizes based on the consistency and incremental stability
        ecc_list <- lapply(feature_stability_object$by_steps[[set_name]], function(by_step) {
            sapply(by_step, function(by_res) {
                ranking_functions[[overall_summary]](by_res$ecc)
            })
        })
        ecc_list_medians <- order(sapply(ecc_list, stats::median), decreasing = TRUE)
        ecc_above_median <- ecc_list_medians[seq_len(ceiling((length(ecc_list_medians) + 1) / 2))]

        if (length(steps[[set_name]]) == 1L) {
            eligible_steps <- 1L
            current_n_top_configs <- min(n_top_configs, 1L)
            feature_stability_ranking <- 1L
        } else {
            incremental_list <- c(
                list(sapply(
                    feature_stability_object$incremental[[set_name]][[1]],
                    function(by_res) {
                        ranking_functions[[overall_summary]](by_res)
                    }
                )),
                lapply(
                    feature_stability_object$incremental[[set_name]],
                    function(by_step) {
                        sapply(by_step, function(by_res) {
                            ranking_functions[[overall_summary]](by_res)
                        })
                    }
                )
            )

            incremental_medians <- order(sapply(incremental_list, stats::median), decreasing = TRUE)
            incremental_above_median <- incremental_medians[seq_len(ceiling((length(incremental_medians) + 1) / 2))]
            eligible_steps <- intersect(ecc_above_median, incremental_above_median)
            current_n_top_configs <- min(n_top_configs, length(eligible_steps))
            feature_stability_ranking <- rank_configs(lapply(eligible_steps, function(idx) {
                incremental_list[[idx]] + ecc_list[[idx]]
            }), rank_by = ranking_criterion, return_type = "order")
        }
        total_nconfigs <- total_nconfigs + current_n_top_configs

        feature_configs[[set_name]] <- list()

        # generate the pca and umap embeddings for each config
        for (j in seq_len(current_n_top_configs)) {
            n_steps <- steps[[i]][eligible_steps][feature_stability_ranking[j]]
            current_features <- features_sets[[set_name]][seq_len(n_steps)]
            if (is.null(feature_stability_object$pca_list[[set_name]][[as.character(n_steps)]])) {
                feature_matrix <- expression_matrix[current_features, , drop = FALSE]
                feature_matrix <- if (inherits(feature_matrix, "Matrix")) Matrix::t(feature_matrix) else t(feature_matrix)
                pca_emb <- align_embedding_to_cells(
                    matrix_processing(feature_matrix),
                    cell_names,
                    label = "matrix_processing() output"
                )
            } else {
                pca_emb <- feature_stability_object$pca_list[[set_name]][[as.character(n_steps)]]
            }

            umap_emb <- feature_stability_object$embedding_list[[set_name]][[as.character(n_steps)]]

            feature_configs[[set_name]][[as.character(n_steps)]] <-
                list(
                    pca = pca_emb,
                    umap = umap_emb,
                    stable_config = list(
                        feature_set = feature_set_names[i],
                        n_features = with_storage_mode(n_steps, step_modes[[set_name]]),
                        # a PC count, stored as a double as before
                        n_pcs = as.double(ncol(pca_emb))
                    )
                )
        }
        feature_configs[[set_name]]$feature_list <- features_sets[[set_name]][seq_len(max(steps[[set_name]]))]
    }

    feature_configs$feature_stability$pca_list <- NULL
    rm(feature_stability_object)
    run_optional_gc()

    # Reuse each selected configuration's exact PCA kNN index between
    # connected-component assessment and NN-stability assessment.
    with_nn2_idx_cache({
        # GRAPH CONSTRUCTION: CONNECTED COMPS
        if (verbose) {
            print(glue::glue("[{Sys.time()}] Assessing the stability of the connected components"))
            pb <- progress::progress_bar$new(
                format = ":featurename - :featuresize [:bar] eta: :eta  total elapsed: :elapsed",
                total = total_nconfigs,
                show_after = 0,
                clear = FALSE,
                width = 80
            )
        }

        for (set_name in feature_set_names) {
            n_names <- length(feature_configs[[set_name]])
            for (n_steps in names(feature_configs[[set_name]])[seq_len(n_names - 1)]) {
                if (verbose) {
                    pb$tick(0, tokens = list(featurename = set_name, featuresize = n_steps))
                }

                # When UMAP NN stability is enabled, UMAP connected components
                # are fused into the UMAP NN stability pass below to avoid
                # running the identical uwot::umap + RANN::nn2 ensemble twice.
                feature_configs[[set_name]][[n_steps]][["nn_conn_comps"]] <- get_nn_conn_comps(
                    embedding = feature_configs[[set_name]][[n_steps]]$pca,
                    n_neigh_sequence = n_neigh_sequence,
                    n_repetitions = n_repetitions,
                    seed_sequence = seed_sequence,
                    include_umap = FALSE,
                    umap_arguments = umap_arguments
                )
                if (verbose) {
                    pb$tick(tokens = list(featurename = set_name, featuresize = n_steps))
                }

                write_checkpoint(feature_configs, partial = TRUE)
            }
        }

        # GRAPH CONSTRUCTION: NN STABILITY
        if (verbose) {
            print(glue::glue("[{Sys.time()}] Assessing the stability of the graph construction parameters"))
            pb <- progress::progress_bar$new(
                format = ":featurename - :featuresize [:bar] eta: :eta  total elapsed: :elapsed",
                total = total_nconfigs,
                show_after = 0,
                clear = FALSE,
                width = 80
            )
        }

        for (set_name in feature_set_names) {
            n_names <- length(feature_configs[[set_name]])
            for (n_steps in names(feature_configs[[set_name]])[seq_len(n_names - 1)]) {
                if (verbose) {
                    pb$tick(0, tokens = list(featurename = set_name, featuresize = n_steps))
                }

                feature_configs[[set_name]][[n_steps]][["nn_stability"]] <- assess_nn_stability(
                    embedding = feature_configs[[set_name]][[n_steps]]$pca,
                    n_neigh_sequence = n_neigh_sequence,
                    n_repetitions = n_repetitions,
                    seed_sequence = seed_sequence,
                    graph_reduction_type = "PCA",
                    ecs_thresh = ecs_threshold,
                    prune_value = prune_value,
                    clustering_algorithm = algorithm_graph_construct,
                    clustering_arguments = clustering_arguments
                )

                if (include_umap_nn_assessment) {
                    captured_umap_cc <- NULL
                    umap_stability <- with_umap_conn_comps_capture({
                        res_umap <- assess_nn_stability(
                            embedding = feature_configs[[set_name]][[n_steps]]$pca,
                            n_neigh_sequence = n_neigh_sequence,
                            n_repetitions = n_repetitions,
                            seed_sequence = seed_sequence,
                            graph_reduction_type = "UMAP",
                            ecs_thresh = ecs_threshold,
                            prune_value = prune_value,
                            clustering_algorithm = algorithm_graph_construct,
                            clustering_arguments = clustering_arguments,
                            umap_arguments = umap_arguments,
                            return_partition_seeds = TRUE
                        )
                        captured_umap_cc <- .umap_conn_comps_cache$last
                        res_umap
                    })
                    if (!is.null(captured_umap_cc)) {
                        feature_configs[[set_name]][[n_steps]]$nn_conn_comps <- c(
                            feature_configs[[set_name]][[n_steps]]$nn_conn_comps,
                            captured_umap_cc
                        )
                    }
                    # Only these summaries share ownership across representations.
                    # PCA's nn_idx remains a matrix until the winning graph is known.
                    for (field in c("n_neigh_k_corresp", "n_neigh_ec_consistency", "n_different_partitions")) {
                        feature_configs[[set_name]][[n_steps]]$nn_stability[[field]] <- c(
                            feature_configs[[set_name]][[n_steps]]$nn_stability[[field]],
                            umap_stability[[field]]
                        )
                    }
                    feature_configs[[set_name]][[n_steps]]$nn_stability$partition_seeds <- umap_stability$partition_seeds
                    feature_configs[[set_name]][[n_steps]]$nn_stability$partition_rng_kinds <- umap_stability$partition_rng_kinds
                }

                if (verbose) {
                    pb$tick(tokens = list(featurename = set_name, featuresize = n_steps))
                }

                write_checkpoint(feature_configs, partial = TRUE)
            }
        }
    })

    # choose best graph construction parameters for each config
    for (set_name in feature_set_names) {
        n_names <- length(feature_configs[[set_name]])
        for (n_steps in names(feature_configs[[set_name]])[seq_len(n_names - 1)]) {
            nn_ecc_list <- list()
            nn_config_list <- c()
            nn_list <- c()
            index <- 1
            for (config_name in names(feature_configs[[set_name]][[n_steps]]$nn_stability$n_neigh_ec_consistency)) {
                for (n_neigh in names(feature_configs[[set_name]][[n_steps]]$nn_stability$n_neigh_ec_consistency[[config_name]])) {
                    current_ecc <- feature_configs[[set_name]][[n_steps]]$nn_stability$n_neigh_ec_consistency[[config_name]][[n_neigh]]

                    nn_ecc_list[[index]] <- current_ecc
                    index <- index + 1
                    nn_config_list <- c(nn_config_list, config_name)
                    nn_list <- c(nn_list, n_neigh)
                }
            }


            ecc_medians <- sapply(nn_ecc_list, stats::median)
            eligible_configs <- which(ecc_medians >= stats::fivenum(ecc_medians)[4])
            best_config_index <- rank_configs(nn_ecc_list[eligible_configs], rank_by = ranking_criterion, return_type = "order")[1]
            best_config <- nn_config_list[eligible_configs][best_config_index]
            best_nn <- as.integer(nn_list[eligible_configs][best_config_index])

            split_configs <- strsplit(best_config, "_")[[1]]
            base_embedding <- tolower(split_configs[length(split_configs) - 1])
            graph_type <- split_configs[length(split_configs)] # NOTE update if you decide to remove ecs thresh
            if (base_embedding == "umap") {
                umap_seed <- feature_configs[[set_name]][[n_steps]]$nn_stability$partition_seeds[[best_config]][[as.character(best_nn)]]
                umap_rng_kind <- feature_configs[[set_name]][[n_steps]]$nn_stability$partition_rng_kinds[[best_config]][[as.character(best_nn)]]
                # Replay only the selected representative with the same input,
                # single-thread arguments, evaluated seed, and worker RNG kinds.
                umap_emb <- replay_umap_embedding(
                    feature_configs[[set_name]][[n_steps]]$pca,
                    umap_arguments, umap_seed, umap_rng_kind
                )
                feature_configs[[set_name]][[n_steps]]$nn_stability$nn_idx <- parallel_nn2_idx(
                    umap_emb,
                    ncol(feature_configs[[set_name]][[n_steps]]$nn_stability$nn_idx)
                )
                if (compute_umap_embeddings) {
                    feature_configs[[set_name]][[n_steps]]$umap <- umap_emb
                }
                feature_configs[[set_name]][[n_steps]]$stable_config$umap_seed <- umap_seed
            }
            feature_configs[[set_name]][[n_steps]]$nn_stability$partition_seeds <- NULL
            feature_configs[[set_name]][[n_steps]]$nn_stability$partition_rng_kinds <- NULL
            feature_configs[[set_name]][[n_steps]]$adj_matrix <- getNNmatrix(
                feature_configs[[set_name]][[n_steps]]$nn_stability$nn_idx,
                best_nn,
                0,
                -1
            )$nn

            highest_prune_param <- 0

            if (graph_type == "snn") {
                if (prune_value >= 0) {
                    feature_configs[[set_name]][[n_steps]][["adj_matrix"]] <- computeSNN(
                        feature_configs[[set_name]][[n_steps]][["adj_matrix"]],
                        best_nn,
                        prune_value
                    )
                    highest_prune_param <- prune_value
                } else {
                    highest_prune_param <- get_highest_prune_param(
                        feature_configs[[set_name]][[n_steps]][["adj_matrix"]],
                        best_nn
                    )
                    feature_configs[[set_name]][[n_steps]][["adj_matrix"]] <- highest_prune_param$adj_matrix
                    highest_prune_param <- highest_prune_param$prune_value
                    run_optional_gc()
                }
            }
            rownames(feature_configs[[set_name]][[n_steps]][["adj_matrix"]]) <- cell_names
            colnames(feature_configs[[set_name]][[n_steps]][["adj_matrix"]]) <- cell_names

            if (!return_nn_idx) {
                feature_configs[[set_name]][[n_steps]]$nn_stability$nn_idx <- NULL
            }

            feature_configs[[set_name]][[n_steps]]$stable_config[["base_embedding"]] <- base_embedding
            feature_configs[[set_name]][[n_steps]]$stable_config[["graph_type"]] <- graph_type
            feature_configs[[set_name]][[n_steps]]$stable_config[["n_neighbours"]] <- as.numeric(best_nn)
            feature_configs[[set_name]][[n_steps]]$stable_config[["prune_param"]] <- highest_prune_param

            write_checkpoint(feature_configs, partial = TRUE)
        }
    }


    # GRAPH CLUSTERING: CLUSTERING METHOD
    if (verbose) {
        print(glue::glue("[{Sys.time()}] Assessing the stability of the graph clustering method"))
    }
    for (set_name in feature_set_names) {
        n_names <- length(feature_configs[[set_name]])
        for (n_steps in names(feature_configs[[set_name]])[seq_len(n_names - 1)]) {
            if (verbose) {
                print(paste(set_name, n_steps))
            }
            feature_configs[[set_name]][[n_steps]][["clustering_stability"]] <- assess_clustering_stability(
                graph_adjacency_matrix = feature_configs[[set_name]][[n_steps]]$adj_matrix,
                resolution = resolution_sequence,
                n_repetitions = n_repetitions,
                seed_sequence = seed_sequence,
                ecs_thresh = ecs_threshold,
                clustering_algorithm = algorithms_clustering_assessment,
                clustering_arguments = clustering_arguments,
                verbose = verbose
            )

            write_checkpoint(feature_configs, partial = TRUE)
        }
    }

    # NOTE add this class to uniquely identify the object before final save
    class(feature_configs) <- c(class(feature_configs), "ClustAssess")
    write_checkpoint(feature_configs, partial = FALSE)
    return(feature_configs)
}

