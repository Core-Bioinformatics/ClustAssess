#### connected components ####
nn_conn_comps_from_idx <- function(nn_idx, n_neigh_sequence) {
    k_seq <- as.integer(n_neigh_sequence)
    if (is.loaded("_ClustAssess_nn_conn_comps_from_idx_cpp", PACKAGE = "ClustAssess")) {
        return(nn_conn_comps_from_idx_cpp(nn_idx, k_seq))
    }
    n <- nrow(nn_idx)
    max_cols <- ncol(nn_idx)
    vapply(k_seq, function(cur_k) {
        if (is.na(cur_k) || cur_k <= 0L || n <= 1L) {
            return(as.numeric(n))
        }
        cur_k <- min(cur_k, max_cols)
        from <- rep(seq_len(n), times = cur_k)
        to <- as.integer(nn_idx[, seq_len(cur_k), drop = FALSE])
        keep <- !is.na(to) & to >= 1L & to <= n
        edges <- as.integer(rbind(from[keep], to[keep]))
        g <- igraph::make_empty_graph(n = n, directed = FALSE)
        if (length(edges) > 0L) {
            g <- igraph::add_edges(g, edges)
        }
        as.numeric(igraph::components(g)$no)
    }, numeric(1))
}

get_nn_conn_comps_umap <- function(embedding,
                                   n_neigh_sequence,
                                   n_repetitions = 100,
                                   seed_sequence = NULL,
                                   umap_arguments = list()) {
    ncores <- foreach::getDoParWorkers()

    ncells <- nrow(embedding)
    umap_arguments <- process_umap_arguments(umap_arguments, ncells)

    nn_conn_comps_list <- list()
    use_parallel <- (ncores > 1L) && workers_have_native_clustassess()
    if (ncores > 1L && !use_parallel) {
        message("Registered parallel workers do not have the ClustAssess native library loaded; falling back to sequential execution for UMAP connected components.")
    }
    use_shared_emb <- use_parallel && is_package_installed("SharedObject")
    if (use_shared_emb) {
        shared_embedding <- SharedObject::share(embedding)
        on.exit({
            if (exists("shared_embedding", inherits = FALSE)) {
                shared_embedding <- SharedObject::unshare(shared_embedding)
            }
        }, add = TRUE)
    } else {
        shared_embedding <- embedding
    }

    all_vars <- ls()
    # the variables needed in each PSOCK process
    needed_vars <- c(
        "shared_embedding",
        "n_neigh_sequence",
        "umap_arguments"
    )
    seed <- NA

    # send the name of the dim reduction arguments
    # The results come in seed order, whatever order the workers finish in.
    par_op <- if (use_parallel) foreach::`%dopar%` else foreach::`%do%`
    nn_conn_comps_list_temp <- par_op(foreach::foreach(
        seed = seed_sequence,
        .inorder = TRUE,
        .noexport = all_vars[!(all_vars %in% needed_vars)],
        .export = c("nn_conn_comps_from_idx", "nn_conn_comps_from_idx_cpp"),
        .packages = worker_packages_if_installed("ClustAssess")
    ), {
        # perform the UMAP dimensionality reduction
        set.seed(seed)
        if ("seed" %in% names(umap_arguments)) {
            umap_arguments$seed <- seed
        }
        umap_embedding <- do.call(uwot::umap, c(list(X = shared_embedding), umap_arguments))
        colnames(umap_embedding) <- paste0("UMAP_", seq_len(ncol(umap_embedding)))
        rownames(umap_embedding) <- rownames(shared_embedding)

        nn2_res <- RANN::nn2(
            umap_embedding,
            k = max(n_neigh_sequence)
        )$nn.idx

        # Count weak connected components incrementally as k increases.
        nn_conn_comps_from_idx(nn2_res, as.integer(n_neigh_sequence))
    })

    if (use_shared_emb) {
        shared_embedding <- SharedObject::unshare(shared_embedding)
        rm(shared_embedding)
    }

    # store the results obtained for each number of neighbours in different lists
    for (i in seq_along(n_neigh_sequence)) {
        n_neigh <- n_neigh_sequence[i]
        nn_conn_comps_list[[as.character(n_neigh)]] <- sapply(nn_conn_comps_list_temp, function(x) {
            x[i]
        })
    }

    nn_conn_comps_list <- list(nn_conn_comps_list)
    names(nn_conn_comps_list) <- "UMAP"

    nn_conn_comps_list
}

get_nn_conn_comps_pca <- function(embedding,
                                  n_neigh_sequence) {
    nn2_res <- parallel_nn2_idx(embedding, max(n_neigh_sequence))
    comp_counts <- nn_conn_comps_from_idx(nn2_res, as.integer(n_neigh_sequence))
    nn_conn_comps_list <- list()
    for (i in seq_along(n_neigh_sequence)) {
        nn_conn_comps_list[[as.character(n_neigh_sequence[i])]] <- comp_counts[[i]]
    }

    nn_conn_comps_list <- list(nn_conn_comps_list)
    names(nn_conn_comps_list) <- "PCA"

    nn_conn_comps_list
}
#' Relationship Between Nearest Neighbours and Connected Components
#'
#' @description One of the steps in the clustering pipeline is building a
#' k-nearest neighbour graph on a reduced-space embedding. This method assesses
#' the relationship between different number of nearest
#' neighbours and the connectivity of the graph. In the context of graph clustering,
#' the number of connected components can be used as a
#' lower bound for the number of clusters. The calculations are performed multiple
#' times by changing the seed at each repetition.
#'
#' @param embedding A matrix associated with a PCA embedding. Embeddings from
#' other dimensionality reduction techniques (such as LSI) can be used.
#' @param n_neigh_sequence A sequence of the number of nearest neighbours.
#' @param n_repetitions The number of repetitions of applying the pipeline with
#' different seeds; ignored if seed_sequence is provided by the user. Defaults to `100``.
#' @param seed_sequence A custom seed sequence; if the value is NULL, the
#' sequence will be built starting from 1 with a step of 100.
#' @param include_umap A boolean value indicating whether to calculate the number
#' of connected components for the UMAP embedding. Defaults to `FALSE`.
#' @param umap_arguments Additional arguments passed to the the `uwot::umap` method.
#'
#'
#' @return A list having one field associated with a number of nearest neighbours.
#' Each value contains an array of the number of connected components
#' obtained on the specified number of repetitions.
#'
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_emb <- matrix(runif(100 * 30), nrow = 100, byrow = TRUE)
#' rownames(pca_emb) <- as.character(1:100)
#' colnames(pca_emb) <- paste0("PCA_", 1:30)
#'
#' nn_conn_comps_obj <- get_nn_conn_comps(
#'     embedding = pca_emb,
#'     n_neigh_sequence = c(2, 5),
#'     n_repetitions = 3,
#'     # arguments that are passed to the uwot function
#'     umap_arguments = list(
#'         min_dist = 0.3,
#'         metric = "cosine"
#'     )
#' )
#' plot_connected_comps_evolution(nn_conn_comps_obj)
get_nn_conn_comps <- function(embedding,
                              n_neigh_sequence,
                              n_repetitions = 100,
                              seed_sequence = NULL,
                              include_umap = FALSE,
                              umap_arguments = list()) {
    # check parameters
    if (!is.numeric(n_neigh_sequence)) {
        stop("n_neigh_sequence parameter should be numeric")
    }
    if (length(n_neigh_sequence) == 0L ||
        any(!is.finite(n_neigh_sequence) | n_neigh_sequence < 1 | n_neigh_sequence != floor(n_neigh_sequence))) {
        stop("n_neigh_sequence must contain positive integers")
    }
    # convert number of neighbours to sorted unique integers
    n_neigh_sequence <- sort(unique(as.integer(n_neigh_sequence)))

    if (!is.numeric(n_repetitions) || length(n_repetitions) > 1) {
        stop("n_repetitions parameter should be numeric")
    }
    # convert n_repetitions to integers
    n_repetitions <- as.integer(n_repetitions)

    if (!is.matrix(embedding) && !inherits(embedding, "Matrix")) {
        stop("embedding parameter should be a matrix")
    }

    ncells <- nrow(embedding)
    n_neigh_sequence <- n_neigh_sequence[which(n_neigh_sequence < ncells)]

    if (length(n_neigh_sequence) == 0) {
        warning(glue::glue("The provided values for the `n_neigh_sequence` are greater than the number of cells ({ncells}). For the downstream analysis, we will set `n_neigh` to {ncells}."))
        n_neigh_sequence <- c(ncells - 1)
    }

    # create a seed sequence if it's not provided
    if (is.null(seed_sequence)) {
        seed_sequence <- seq(
            from = 1,
            by = 100,
            length.out = n_repetitions
        )
    } else {
        if (!is.numeric(seed_sequence)) {
            stop("seed_sequence parameter should be numeric")
        }

        seed_sequence <- as.integer(seed_sequence)
    }

    nn_comps_result <- get_nn_conn_comps_pca(
        embedding = embedding,
        n_neigh_sequence = n_neigh_sequence
    )

    if (!include_umap) {
        return(nn_comps_result)
    }

    return(c(
        nn_comps_result,
        get_nn_conn_comps_umap(
            embedding = embedding,
            n_neigh_sequence = n_neigh_sequence,
            n_repetitions = n_repetitions,
            seed_sequence = seed_sequence,
            umap_arguments = umap_arguments
        )
    ))
}

#' Relationship Between Number of Nearest Neighbours and Graph Connectivity
#'
#' @description Display the distribution of the number connected components
#' obtained for each number of neighbours across random seeds.
#'
#' @param nn_conn_comps_object An object or a concatenation of objects returned
#' by the `get_nn_conn_comps` method.
#'
#'
#' @return A ggplot2 object with boxplots for the connected component distributions.
#' @export
#'
#' @note The number of connected components is displayed on a logarithmic scale.
#'
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_emb <- matrix(runif(100 * 30), nrow = 100, byrow = TRUE)
#' rownames(pca_emb) <- as.character(1:100)
#' colnames(pca_emb) <- paste0("PCA_", 1:30)
#'
#' nn_conn_comps_obj <- get_nn_conn_comps(
#'     embedding = pca_emb,
#'     n_neigh_sequence = c(2, 5),
#'     n_repetitions = 3,
#'     # arguments that are passed to the uwot function
#'     umap_arguments = list(
#'         min_dist = 0.3,
#'         metric = "cosine"
#'     )
#' )
#' plot_connected_comps_evolution(nn_conn_comps_obj)
plot_connected_comps_evolution <- function(nn_conn_comps_object) {
    for (n_neighbours in names(nn_conn_comps_object$PCA)) {
        nn_conn_comps_object$PCA[[n_neighbours]] <- as.integer(nn_conn_comps_object$PCA[[n_neighbours]])
    }

    for (n_neighbours in names(nn_conn_comps_object$UMAP)) {
        nn_conn_comps_object$UMAP[[n_neighbours]] <- as.integer(nn_conn_comps_object$UMAP[[n_neighbours]])
    }

    final_comps_df <- melt_named_list(nn_conn_comps_object)
    colnames(final_comps_df) <- c("n_comps", "n_neigh", "config_name")

    final_comps_df$config_name <- factor(final_comps_df$config_name)
    final_comps_df$n_neigh <- factor(final_comps_df$n_neigh)
    final_comps_df$n_neigh <- factor(final_comps_df$n_neigh, levels(final_comps_df$n_neigh)[stringr::str_order(levels(final_comps_df$n_neigh), numeric = TRUE)])

    max_y <- max(final_comps_df$n_comps)
    max_y <- max_y + ifelse(max_y %% 5, 5 - max_y %% 5, 0)
    min_y <- min(final_comps_df$n_comps)
    min_y <- min_y - min_y %% 5

    # generate additional y ticks that would simulate the exponential tendency
    chosen_breaks <- generate_breaks(min_y, max_y)

    ggplot2::ggplot(
        final_comps_df,
        ggplot2::aes(
            x = .data$n_neigh,
            y = .data$n_comps,
            fill = .data$config_name
        )
    ) +
        ggplot2::geom_hline(
            yintercept = chosen_breaks,
            linetype = "dashed",
            color = "#bcc4be"
        ) +
        ggplot2::geom_boxplot() +
        ggplot2::scale_y_continuous(breaks = chosen_breaks, trans = "log10") +
        ggplot2::theme_classic() +
        ggplot2::theme(axis.text.x = ggplot2::element_text(
            angle = 90,
            vjust = 1,
            hjust = 1
        )) +
        ggplot2::labs(
            x = "# of nearest neighbours",
            y = "# of connected components",
            fill = "configuration"
        ) +
        ggplot2::ggtitle("Distribution of the number of connected components")
}

#### number of neigh, graph type importance ####

get_n_strong_components <- function(nn_matrix,
                                    n_neigh,
                                    prune_snn) {
    g <- igraph::graph_from_adjacency_matrix(
        computeSNN(nn_matrix, n_neigh, prune_snn),
        mode = "undirected",
        weighted = TRUE
    )

    igraph::components(g)$no
}

#' Calculate the highest pruning parameter for the SNN graph given Embedding
#'
#' @description Given an embedding, the function calculates the highest pruning
#' parameter for the SNN graph that preserves the connectivity of the graph.
#'
#' @param embedding A matrix associated with a PCA embedding. Embeddings from
#' other dimensionality reduction techniques (such as LSI) can be used.
#' @param n_neigh The number of nearest neighbours.
#'
#' @return The value of the highest pruning parameter.
#' @export
#'
#' @note Given the way the SNN graph is built, the possible values for the pruning
#' parameter are limited and can be determined by the formula `i / (2 * n_neigh - i)`,
#' where `i` is a number of nearest neighbours between 0 and `n_neigh`.
#'
#' @examples
#' set.seed(2024)
#' # create an artificial pca embedding
#' pca_embedding <- matrix(
#'     c(runif(100 * 10), runif(100 * 10, min = 3, max = 4)),
#'     nrow = 200, byrow = TRUE
#' )
#' rownames(pca_embedding) <- as.character(1:200)
#' colnames(pca_embedding) <- paste("PC", 1:10)
#'
#' get_highest_prune_param_embedding(pca_embedding, 5)
get_highest_prune_param_embedding <- function(embedding,
                                              n_neigh) {
    if (!is.matrix(embedding) && !inherits(embedding, "Matrix")) {
        stop("embedding parameter should be a matrix")
    }
    if (!is.numeric(n_neigh) || length(n_neigh) != 1L || !is.finite(n_neigh) ||
        n_neigh < 1 || n_neigh != trunc(n_neigh) || n_neigh > nrow(embedding)) {
        stop("n_neigh must be a single whole number between 1 and nrow(embedding)")
    }
    n_neigh <- as.integer(n_neigh)
    nn_matrix <- getNNmatrix(RANN::nn2(
        embedding,
        k = n_neigh
    )$nn.idx, n_neigh, 0, -1)$nn

    if (inherits(nn_matrix, "dgCMatrix") &&
        is.numeric(n_neigh) && length(n_neigh) == 1L &&
        is.finite(n_neigh) && n_neigh >= 1 &&
        n_neigh == trunc(n_neigh) && n_neigh <= 1000000000 &&
        is.loaded("_ClustAssess_highest_prune_param_cpp", PACKAGE = "ClustAssess")) {
        return(highest_prune_param_cpp(
            nn_matrix = nn_matrix,
            n_neigh = as.integer(n_neigh),
            return_matrix = FALSE,
            use_nn_target_comps = TRUE
        )$prune_value)
    }

    g <- igraph::graph_from_adjacency_matrix(
        nn_matrix,
        mode = "directed"
    )
    target_n_conn_comps <- igraph::components(g)$no
    possible_values <- sapply(0:n_neigh, function(i) {
        i / (2 * n_neigh - i)
    })
    start_n <- 1
    stop_n <- length(possible_values)
    while (start_n <= stop_n) {
        middle <- as.integer((stop_n + start_n) / 2)
        current_n_conn_comps <- get_n_strong_components(
            nn_matrix,
            n_neigh,
            possible_values[middle]
        )
        if (current_n_conn_comps > target_n_conn_comps) {
            stop_n <- middle
            if (start_n == stop_n) {
                start_n <- middle - 1
            }
        } else {
            start_n <- middle + 1
            if (start_n == stop_n) {
                break
            }
        }
    }
    possible_values[middle]
}

#' Calculate the highest pruning parameter for the SNN graph given NN matrix
#'
#' @description Given a NN adjacency matrix, the function calculates the highest pruning
#' parameter for the SNN graph that preserves the connectivity of the graph.
#'
#' @param nn_matrix The adjacency matrix of the nearest neighbour graph.
#' @param n_neigh The number of nearest neighbours.
#'
#' @return A list with the following fields:
#' - `prune_value`: The value of the highest pruning parameter.
#' - `adj_matrix`: The adjacency matrix of the SNN graph after pruning.
#' @export
#'
#' @note Given the way the SNN graph is built, the possible values for the pruning
#' parameter are limited and can be determined by the formula `i / (2 * n_neigh - i)`,
#' where `i` is a number of nearest neighbours between 0 and `n_neigh`.
#'
#' @examples
#' set.seed(2024)
#' # create an artificial pca embedding
#' pca_embedding <- matrix(
#'     c(runif(100 * 10), runif(100 * 10, min = 3, max = 4)),
#'     nrow = 200, byrow = TRUE
#' )
#' rownames(pca_embedding) <- as.character(1:200)
#' colnames(pca_embedding) <- paste("PC", 1:10)
#'
#' # calculate the nn adjacency matrix
#' nn_matrix <- getNNmatrix(
#'     RANN::nn2(pca_embedding, k = 5)$nn.idx,
#'     5,
#'     0,
#'     -1
#' )$nn
#'
#' get_highest_prune_param(nn_matrix, 5)$prune_value
get_highest_prune_param <- function(nn_matrix,
                                    n_neigh) {
    # TODO emphasize that nn_matrix should be a binary matrix, the NN matrix, not SNN
    if (inherits(nn_matrix, "dgCMatrix") &&
        is.numeric(n_neigh) && length(n_neigh) == 1L &&
        is.finite(n_neigh) && n_neigh >= 1 &&
        n_neigh == trunc(n_neigh) && n_neigh <= 1000000000 &&
        is.loaded("_ClustAssess_highest_prune_param_cpp", PACKAGE = "ClustAssess")) {
        res <- highest_prune_param_cpp(
            nn_matrix = nn_matrix,
            n_neigh = as.integer(n_neigh),
            return_matrix = TRUE,
            use_nn_target_comps = FALSE
        )
        run_optional_gc()
        return(res)
    }

    nn_matrix <- computeSNN(nn_matrix, n_neigh, 0)
    g <- igraph::graph_from_adjacency_matrix(
        nn_matrix,
        mode = "undirected",
        weighted = TRUE
    )
    target_n_conn_comps <- igraph::components(g)$no
    possible_values <- sapply(0:n_neigh, function(i) {
        i / (2 * n_neigh - i)
    })
    start_n <- 1
    stop_n <- length(possible_values)
    prev_g <- g
    while (start_n <= stop_n) {
        middle <- as.integer((stop_n + start_n) / 2)
        current_g <- igraph::delete_edges(prev_g, which(igraph::E(prev_g)$weight <= possible_values[middle]))
        run_optional_gc()
        current_n_conn_comps <- igraph::components(current_g)$no
        if (current_n_conn_comps > target_n_conn_comps) {
            stop_n <- middle
            if (start_n == stop_n) {
                start_n <- middle - 1
            }
        } else {
            start_n <- middle + 1
            prev_g <- current_g
            if (start_n == stop_n) {
                break
            }
        }
    }
    list(
        prune_value = possible_values[middle],
        adj_matrix = pruneSNN(nn_matrix, possible_values[middle])
    )
}

build_neigh_matrix <- function(nn_idx,
                               n_neigh,
                               cell_names,
                               graph_type,
                               prune_value,
                               keep_nn = TRUE) {
    if (!is.logical(keep_nn) || length(keep_nn) != 1 || is.na(keep_nn)) {
        stop("keep_nn parameter should be a single boolean value")
    }

    neigh_matrix <- getNNmatrix(
        nn_idx,
        n_neigh,
        0,
        if (graph_type > 0 && prune_value >= 0) prune_value else -1
    )
    rownames(neigh_matrix$nn) <- cell_names
    colnames(neigh_matrix$nn) <- cell_names

    if (graph_type <= 0) {
        return(neigh_matrix)
    }

    if (is.null(neigh_matrix$snn)) {
        neigh_matrix$snn <- get_highest_prune_param(
            nn_matrix = neigh_matrix$nn,
            n_neigh = n_neigh
        )$adj_matrix
    }

    rownames(neigh_matrix$snn) <- cell_names
    colnames(neigh_matrix$snn) <- cell_names

    if (!keep_nn && graph_type == 1) {
        neigh_matrix$nn <- NULL
    }

    neigh_matrix
}

assess_nn_stability_pca <- function(embedding,
                                    n_neigh_sequence,
                                    n_repetitions = 100,
                                    seed_sequence = NULL,
                                    ecs_thresh = 1,
                                    graph_type = 2,
                                    prune_value = -1,
                                    clustering_algorithm = 1,
                                    clustering_arguments = list(),
                                    return_nn_idx = TRUE) {
    ncores <- foreach::getDoParWorkers()
    cell_names <- rownames(embedding)
    partitions_list <- list()

    if (graph_type != 0) {
        partitions_list[[paste("PCA", "snn", sep = "_")]] <- list()
    }

    if (graph_type != 1) {
        partitions_list[[paste("PCA", "nn", sep = "_")]] <- list()
    }

    nn2_res <- parallel_nn2_idx(embedding, max(n_neigh_sequence))

    package_needed <- worker_packages_if_installed("ClustAssess")
    if (length(intersect(clustering_arguments$algorithm, 4:5)) > 0) {
        package_needed <- c(package_needed, "leiden")
    }
    for (n_neigh in as.character(n_neigh_sequence)) {
        current_neigh_matrix <- build_neigh_matrix(
            nn_idx = nn2_res,
            n_neigh = as.integer(n_neigh),
            cell_names = cell_names,
            graph_type = graph_type,
            prune_value = prune_value,
            keep_nn = graph_type != 1
        )

        use_shared_neigh <- ncores > 1 && is_package_installed("SharedObject")
        if (use_shared_neigh) {
            shared_neigh_matrix <- SharedObject::share(current_neigh_matrix)
        } else {
            shared_neigh_matrix <- current_neigh_matrix
        }
        run_optional_gc()
        # the variables needed in the PSOCK processes
        seed_chunk <- NULL
        seed_chunks <- if (ncores > 1L && length(seed_sequence) > ncores) {
            unname(split(
                seed_sequence,
                cut(seq_along(seed_sequence), breaks = ncores, labels = FALSE)
            ))
        } else {
            as.list(seed_sequence)
        }
        clustering_functions <- prepare_clustering_functions_for_workers()
        needed_vars <- c(
            "graph_type",
            "algorithm",
            "shared_neigh_matrix",
            "clustering_functions",
            "clustering_arguments"
        )
        all_vars <- ls()

        # The results come in seed order, whatever order the workers finish in.
        partitions_chunks_temp <- tryCatch(
            foreach::foreach(
                seed_chunk = seed_chunks,
                .inorder = TRUE,
                .noexport = all_vars[!(all_vars %in% needed_vars)],
                .packages = package_needed
            ) %dopar% {
                lapply(seed_chunk, function(seed) {
                    # apply the clustering method on the graph specified by the variable `graph_type`
                    if (graph_type != 1) {
                        cluster_results_nn <- list(
                            mb = do.call(
                                clustering_functions,
                                c(
                                    list(
                                        object = shared_neigh_matrix$nn,
                                        resolution = 0.8,
                                        seed = seed
                                    ),
                                    clustering_arguments
                                )
                            ),
                            freq = 1,
                            seed = seed
                        )

                        if (graph_type == 0) {
                            return(cluster_results_nn)
                        }
                    }

                    cluster_results_snn <- list(
                        mb = do.call(
                            clustering_functions,
                            c(
                                list(
                                    object = shared_neigh_matrix$snn,
                                    resolution = 0.8,
                                    seed = seed
                                ),
                                clustering_arguments
                            )
                        ),
                        freq = 1,
                        seed = seed
                    )

                    if (graph_type == 1) {
                        return(cluster_results_snn)
                    }

                    list(cluster_results_snn, cluster_results_nn)
                })
            },
            finally = {
                if (use_shared_neigh && exists("shared_neigh_matrix", inherits = FALSE)) {
                    shared_neigh_matrix <- SharedObject::unshare(shared_neigh_matrix)
                }
            }
        )
        partitions_list_temp <- unlist(partitions_chunks_temp, recursive = FALSE)

        # merge the partitions that are considered similar by a given ecs threshold
        for (i in seq_along(partitions_list)) {
            partitions_list[[i]][[n_neigh]] <- merge_partitions(
                lapply(partitions_list_temp, function(x) {
                    x[[i]]
                }),
                ecs_thresh = ecs_thresh
            )
        }
        rm(current_neigh_matrix, shared_neigh_matrix)
        run_optional_gc()
    }

    # create an object showing the number of clusters obtained for each number
    # of neighbours
    nn_object_n_clusters <- list()
    for (config_name in names(partitions_list)) {
        nn_object_n_clusters[[config_name]] <- list()
        for (n_neigh in names(partitions_list[[config_name]])) {
            nn_object_n_clusters[[config_name]][[n_neigh]] <- unlist(lapply(partitions_list[[config_name]][[n_neigh]]$partitions, function(x) {
                rep(length(unique(x$mb)), x$freq)
            }))
        }
    }

    # create an object that contains the ecc of the partitions obtained for each
    # number of neighbours
    nn_ecs_object <- lapply(partitions_list, function(config) {
        lapply(config, function(n_neigh) {
            n_neigh$ecc
        })
    })

    result <- list(
        n_neigh_k_corresp = nn_object_n_clusters,
        n_neigh_ec_consistency = nn_ecs_object,
        n_different_partitions = lapply(partitions_list, function(config) {
            sapply(config, function(n_neigh) {
                length(n_neigh$partitions)
            })
        })
    )
    if (return_nn_idx) {
        result$nn_idx <- nn2_res
    }
    result
}

assess_nn_stability_umap <- function(embedding,
                                     n_neigh_sequence,
                                     n_repetitions = 100,
                                     seed_sequence = NULL,
                                     ecs_thresh = 1,
                                     graph_type = 2,
                                     prune_value = -1,
                                     clustering_algorithm = 1,
                                     clustering_arguments = list(),
                                     umap_arguments = list(),
                                     return_partition_seeds = FALSE) {
    return_conn_comps <- isTRUE(.umap_conn_comps_cache$active)
    ncores <- foreach::getDoParWorkers()

    object_names <- c("snn", "nn")
    if (graph_type == 0) {
        object_names <- "nn"
    } else if (graph_type == 1) {
        object_names <- "snn"
    }

    ncells <- nrow(embedding)
    umap_arguments <- process_umap_arguments(umap_arguments, ncells)
    # The results are named by the number of neighbours: a repeated number is
    # assessed once, as in PCA graph stability.
    n_neigh_sequence <- unique(n_neigh_sequence)

    use_parallel <- (ncores > 1L) && workers_have_native_clustassess()
    if (ncores > 1L && !use_parallel) {
        message("Registered parallel workers do not have the ClustAssess native library loaded; falling back to sequential execution for UMAP graph stability.")
    }
    use_shared_emb <- use_parallel && is_package_installed("SharedObject")
    if (use_shared_emb) {
        shared_embedding <- SharedObject::share(embedding)
        on.exit({
            if (exists("shared_embedding", inherits = FALSE)) {
                shared_embedding <- SharedObject::unshare(shared_embedding)
            }
        }, add = TRUE)
    } else {
        shared_embedding <- embedding
    }

    # the variables needed in the PSOCK processes
    clustering_functions <- prepare_clustering_functions_for_workers()
    needed_vars <- c(
        "shared_embedding",
        "n_neigh_sequence",
        "graph_reduction_type",
        "graph_type",
        "clustering_functions",
        "umap_arguments",
        "clustering_arguments",
        "prune_SNN",
        "prune_value",
        "return_conn_comps"
    )

    seed <- NA
    all_vars <- ls()

    package_needed <- worker_packages_if_installed("ClustAssess")
    if (length(intersect(clustering_arguments$algorithm, 4:5)) > 0) {
        package_needed <- c(package_needed, "leiden")
    }

    par_op <- if (use_parallel) foreach::`%dopar%` else foreach::`%do%`
    seed_list <- par_op(foreach::foreach(
        seed = seed_sequence,
        .inorder = TRUE,
        .noexport = all_vars[!(all_vars %in% needed_vars)],
        .export = c("build_neigh_matrix", "getNNmatrix", "get_highest_prune_param", "highest_prune_param_cpp", "nn_conn_comps_from_idx", "nn_conn_comps_from_idx_cpp"),
        .packages = package_needed
    ), {
        # perform the dimensionality reduction
        set.seed(seed)
        if ("seed" %in% names(umap_arguments)) {
            umap_arguments$seed <- seed
        }
        umap_rng_kind <- RNGkind()
        row_names <- rownames(shared_embedding)
        embedding <- do.call(uwot::umap, c(list(X = shared_embedding), umap_arguments))
        colnames(embedding) <- paste0("UMAP_", seq_len(ncol(embedding)))
        rownames(embedding) <- row_names

        nn2_res <- RANN::nn2(
            embedding,
            k = max(n_neigh_sequence)
        )$nn.idx

        seed_result <- list()
        if (return_conn_comps) {
            seed_result[["nn_conn_comps"]] <- nn_conn_comps_from_idx(
                nn2_res,
                as.integer(n_neigh_sequence)
            )
        }

        for (n_neigh in n_neigh_sequence) {
            neigh_matrix <- build_neigh_matrix(
                nn_idx = nn2_res,
                n_neigh = n_neigh,
                cell_names = row_names,
                graph_type = graph_type,
                prune_value = prune_value,
                keep_nn = graph_type != 1
            )

            # apply the clustering method on the graph specified by the variable `graph_type`
            if (graph_type > 0) {
                seed_result[["snn"]][[as.character(n_neigh)]] <- list(
                    mb = do.call(
                        clustering_functions,
                        c(
                            list(
                                object = neigh_matrix$snn,
                                resolution = 0.8,
                                seed = seed
                            ),
                            clustering_arguments
                        )
                    ),
                    freq = 1,
                    seed = seed,
                    rng_kind = umap_rng_kind
                )
            }

            if (graph_type %% 2 == 0) {
                seed_result[["nn"]][[as.character(n_neigh)]] <- list(
                    mb = do.call(
                        clustering_functions,
                        c(
                            list(
                                object = neigh_matrix$nn,
                                resolution = 0.8,
                                seed = seed
                            ),
                            clustering_arguments
                        )
                    ),
                    freq = 1,
                    seed = seed,
                    rng_kind = umap_rng_kind
                )
            }
        }

        return(seed_result)
    })

    if (use_shared_emb) {
        shared_embedding <- SharedObject::unshare(shared_embedding)
    }

    rm(shared_embedding)
    run_optional_gc()

    partitions_list <- lapply(object_names, function(gtype) {
        l <- lapply(as.character(n_neigh_sequence), function(n_neigh) {
            lapply(seq_along(seed_list), function(seed_index) {
                seed_list[[seed_index]][[gtype]][[n_neigh]]
            })
        })
        names(l) <- as.character(n_neigh_sequence)
        return(l)
    })

    names(partitions_list) <- paste0("UMAP_", object_names)

    # merge the partitions that are considered similar by a given ecs threshold
    for (i in seq_along(partitions_list)) {
        for (n_neigh in as.character(n_neigh_sequence)) {
            partitions_list[[i]][[n_neigh]] <- merge_partitions(
                partitions_list[[i]][[n_neigh]],
                ecs_thresh = ecs_thresh
            )
        }
    }

    # create an object showing the number of clusters obtained for each number of
    # neighbours
    nn_object_n_clusters <- list()
    for (config_name in names(partitions_list)) {
        nn_object_n_clusters[[config_name]] <- list()
        for (n_neigh in names(partitions_list[[config_name]])) {
            nn_object_n_clusters[[config_name]][[n_neigh]] <- unlist(lapply(partitions_list[[config_name]][[n_neigh]]$partitions, function(x) {
                rep(length(unique(x$mb)), x$freq)
            }))
        }
    }

    # create an object that contains the ecc of the partitions obtained for each
    # number of neighbours
    nn_ecs_object <- lapply(partitions_list, function(config) {
        lapply(config, function(n_neigh) {
            n_neigh$ecc
            # weighted_element_consistency(
            #     lapply(n_neigh, function(x) {
            #         x$mb
            #     }),
            #     sapply(n_neigh, function(x) {
            #         x$freq
            #     })
            # )
        })
    })

    result <- list(
        n_neigh_k_corresp = nn_object_n_clusters,
        n_neigh_ec_consistency = nn_ecs_object,
        n_different_partitions = lapply(partitions_list, function(config) {
            sapply(config, function(n_neigh) {
                length(n_neigh$partitions)
            })
        })
    )
    if (return_partition_seeds) {
        # Keep the seed belonging to the first representative under the existing
        # frequency/agreement ordering, separately for each graph type and k.
        result$partition_seeds <- lapply(partitions_list, function(config) {
            lapply(config, function(n_neigh) n_neigh$partitions[[1]]$seed)
        })
        result$partition_rng_kinds <- lapply(partitions_list, function(config) {
            lapply(config, function(n_neigh) n_neigh$partitions[[1]]$rng_kind)
        })
    }
    if (return_conn_comps) {
        umap_conn <- list()
        for (i in seq_along(n_neigh_sequence)) {
            n_neigh <- n_neigh_sequence[i]
            umap_conn[[as.character(n_neigh)]] <- vapply(
                seed_list,
                function(x) as.numeric(x$nn_conn_comps[[i]]),
                numeric(1)
            )
        }
        .umap_conn_comps_cache$last <- list(UMAP = umap_conn)
    }
    result
}

replay_umap_embedding <- function(embedding, umap_arguments, seed, rng_kind) {
    old_rng_kind <- RNGkind()
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
        do.call(RNGkind, as.list(old_rng_kind))
        if (had_seed) {
            assign(".Random.seed", old_seed, envir = .GlobalEnv)
        } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
            rm(".Random.seed", envir = .GlobalEnv)
        }
    }, add = TRUE)
    # PSOCK workers can use a different RNG kind (e.g. clusterSetRNGStream).
    do.call(RNGkind, as.list(rng_kind))
    set.seed(seed)
    replay_args <- process_umap_arguments(umap_arguments, nrow(embedding))
    if ("seed" %in% names(replay_args)) {
        replay_args$seed <- seed
    }
    result <- do.call(uwot::umap, c(
        list(X = embedding), replay_args
    ))
    rownames(result) <- rownames(embedding)
    colnames(result) <- paste0("UMAP_", seq_len(ncol(result)))
    result
}

#' Assess the stability for Graph Building Parameters
#'
#' @description Evaluates clustering stability when changing the values of different
#' parameters involved in the graph building step,
#' namely the base embedding, the graph type and the number of neighbours.
#'

#' @param embedding A matrix associated with a PCA embedding. Embeddings from
#' other dimensionality reduction techniques (such as LSI) can be used.
#' @param n_neigh_sequence A sequence of the number of nearest neighbours.
#' @param n_repetitions The number of repetitions of applying the pipeline with
#' different seeds; ignored if seed_sequence is provided by the user.
#' @param seed_sequence A custom seed sequence; if the value is NULL,
#' the sequence will be built starting from 1 with a step of 100.
#' @param graph_reduction_type The graph reduction type, denoting if the graph
#' should be built on either the PCA or the UMAP embedding.
#' @param ecs_thresh The ECS threshold used for merging similar clusterings.
#' @param graph_type Argument indicating whether the graph should be
#' unweighted (0), weighted (1) or both (2).
#' @param prune_value Argument indicating whether to prune the SNN graph. If the
#' value is 0, the graph won't be pruned. If the value is between 0 and 1, the
#' edges with weight under the pruning value will be removed. If the value is
#' -1, the highest pruning value will be calculated automatically and used.
#' @param clustering_algorithm An index indicating which community detection algorithm will
#' be used: Louvain (1), Louvain refined (2), SLM (3), Leiden with the `leiden`
#' package (4, or 5 for a dense matrix, deprecated), Leiden with the `leidenbase`
#' package (6), or native C Leiden with `igraph::cluster_leiden()` (7). More
#' details can be found in Seurat's `FindClusters` function.
#' @param clustering_arguments A list of arguments that will be passed to the
#' clustering algorithm. See the `FindClusters` function in Seurat for more details.
#' @param umap_arguments Additional arguments passed to the the `uwot::umap` method.
#' @param return_nn_idx A boolean indicating whether to return the precomputed
#' nearest-neighbor index for PCA graph stability. Defaults to `TRUE` to preserve
#' existing returned objects.
#' @param return_partition_seeds A boolean indicating whether to return
#' `partition_seeds` for UMAP graph stability. Defaults to `FALSE`; ignored for
#' PCA. For each graph type and neighbor count, this records the seed of the first
#' representative from [merge_partitions()], using its frequency ordering and
#' agreement tie-breaking. UMAP results are merged in the supplied seed order,
#' whether or not provenance is requested. The matching `partition_rng_kinds` field records the
#' worker's RNG kinds for replay. No embeddings or neighbor matrices are retained.
#'
#' @return A list with three summary fields and optional additional fields:
#'
#' * `n_neigh_k_corresp` - list containing the number of the clusters obtained by running
#' the pipeline multiple times with different seed, number of neighbours and graph type (weighted vs unweigted)
#' * `n_neigh_ec_consistency` - list containing the EC consistency of the partitions obtained
#' at multiple runs when changing the number of neighbours or the graph type
#' * `n_different_partitions` - the number of different partitions obtained by each
#' number of neighbours
#' * `nn_idx` - the PCA neighbor-index matrix, when `return_nn_idx = TRUE`
#' * `partition_seeds` - representative UMAP seeds by graph type and neighbor
#' count, only when `return_partition_seeds = TRUE`
#' * `partition_rng_kinds` - matching RNG-kind vectors for those representatives,
#' only when `return_partition_seeds = TRUE`
#'
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_emb <- matrix(runif(100 * 30), nrow = 100, byrow = TRUE)
#' rownames(pca_emb) <- as.character(1:100)
#' colnames(pca_emb) <- paste0("PC_", 1:30)
#'
#' nn_stability_obj <- assess_nn_stability(
#'     embedding = pca_emb,
#'     n_neigh_sequence = c(10, 15, 20),
#'     n_repetitions = 10,
#'     graph_reduction_type = "PCA",
#'     clustering_algorithm = 1
#' )
#' plot_n_neigh_ecs(nn_stability_obj)
assess_nn_stability <- function(embedding,
                                n_neigh_sequence,
                                n_repetitions = 100,
                                seed_sequence = NULL,
                                graph_reduction_type = "PCA",
                                ecs_thresh = 1,
                                graph_type = 2,
                                 prune_value = -1,
                                 clustering_algorithm = 1,
                                 clustering_arguments = list(),
                                 umap_arguments = list(),
                                 return_nn_idx = TRUE,
                                 return_partition_seeds = FALSE) {
    # TODO vary by resolution
    # BUG check the performance
    # check parameters
    if (!is.numeric(n_neigh_sequence)) {
        stop("n_neigh_sequence parameter should be numeric")
    }
    if (length(n_neigh_sequence) == 0L ||
        any(!is.finite(n_neigh_sequence) | n_neigh_sequence < 1 | n_neigh_sequence != floor(n_neigh_sequence))) {
        stop("n_neigh_sequence must contain positive integers")
    }
    # convert number of neighbours to sorted unique integers
    n_neigh_sequence <- sort(unique(as.integer(n_neigh_sequence)))

    if (!is.numeric(n_repetitions) || length(n_repetitions) > 1) {
        stop("n_repetitions parameter should be numeric")
    }
    # convert n_repetitions to integers
    n_repetitions <- as.integer(n_repetitions)

    if (!is.numeric(ecs_thresh) || length(ecs_thresh) > 1) {
        stop("ecs_thresh parameter should be numeric")
    }

    if (!is.numeric(graph_type) || !(graph_type %in% 0:2)) {
        stop("graph_type should be a number between 0 and 2")
    }

    if (!is.matrix(embedding) && !inherits(embedding, "Matrix")) {
        stop("the embedding parameter should be a matrix")
    }

    if (!is.numeric(clustering_algorithm) || length(clustering_algorithm) > 1 || !(clustering_algorithm %in% 1:7)) {
        stop("algorithm should be a number between 1 and 7")
    }

    if (!(graph_reduction_type %in% c("PCA", "UMAP"))) {
        stop("graph_reduction_type parameter should take one of these values: 'PCA' or 'UMAP'")
    }

    if (!is.logical(return_nn_idx) ||
        length(return_nn_idx) != 1 ||
        is.na(return_nn_idx)) {
        stop("return_nn_idx parameter should be a single boolean value")
    }

    if (!is.logical(return_partition_seeds) ||
        length(return_partition_seeds) != 1 ||
        is.na(return_partition_seeds)) {
        stop("return_partition_seeds parameter should be a single boolean value")
    }

    if (is.null(rownames(embedding))) {
        warning("The provided embedding does not have row names. The cell names will be set to the row numbers of the embedding matrix.")
        rownames(embedding) <- paste0("cell_", seq_len(nrow(embedding)))
    }

    ncells <- nrow(embedding)
    n_neigh_sequence <- n_neigh_sequence[which(n_neigh_sequence < ncells)]

    preflight_clustering_algorithms(clustering_algorithm)
    clustering_arguments <- process_clustering_arguments(clustering_arguments, clustering_algorithm)

    if (length(n_neigh_sequence) == 0) {
        warning(glue::glue("The provided values for the `n_neigh_sequence` are greater than the number of cells ({ncells}). For the downstream analysis, we will set `n_neigh` to {ncells - 1}."))
        n_neigh_sequence <- c(ncells - 1)
    }

    # create a seed sequence if it's not provided
    if (is.null(seed_sequence)) {
        seed_sequence <- seq(
            from = 1,
            by = 100,
            length.out = n_repetitions
        )
    } else {
        if (!is.numeric(seed_sequence)) {
            stop("seed_sequence parameter should be numeric")
        }

        seed_sequence <- as.integer(seed_sequence)
        n_repetitions <- length(seed_sequence)
    }

    if (graph_reduction_type == "PCA") {
        return(assess_nn_stability_pca(
            embedding = embedding,
            n_neigh_sequence = n_neigh_sequence,
            n_repetitions = n_repetitions,
            seed_sequence = seed_sequence,
            ecs_thresh = ecs_thresh,
            graph_type = graph_type,
            prune_value = prune_value,
            clustering_algorithm = clustering_algorithm,
            clustering_arguments = clustering_arguments,
            return_nn_idx = return_nn_idx
        ))
    }

    return(assess_nn_stability_umap(
        embedding = embedding,
        n_neigh_sequence = n_neigh_sequence,
        n_repetitions = n_repetitions,
        seed_sequence = seed_sequence,
        ecs_thresh = ecs_thresh,
        graph_type = graph_type,
        prune_value = prune_value,
        clustering_algorithm = clustering_algorithm,
        clustering_arguments = clustering_arguments,
        umap_arguments = umap_arguments,
        return_partition_seeds = return_partition_seeds
    ))
}

# 2. neighbours <-> number of clusters association

#' Relationship Between Number of Nearest Neighbours and Number of Clusters
#'
#' @description Display the distribution of the
#' number of clusters obtained for each number of neighbours across random seeds.
#'
#' @param nn_object_n_clusters An object or a concatenation of objects returned by the
#' `get_nn_importance` method.
#'
#'
#' @return A ggplot2 object with the distributions displayed as boxplots.
#' @export
#'
#' @note The number of clusters is displayed on a logarithmic scale.
#'
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_emb <- matrix(runif(100 * 30), nrow = 100, byrow = TRUE)
#' rownames(pca_emb) <- as.character(1:100)
#' colnames(pca_emb) <- paste0("PC_", 1:30)
#'
#' nn_stability_obj <- assess_nn_stability(
#'     embedding = pca_emb,
#'     n_neigh_sequence = c(10, 15, 20),
#'     n_repetitions = 10,
#'     graph_reduction_type = "PCA",
#'     clustering_algorithm = 1
#' )
#' plot_n_neigh_k_correspondence(nn_stability_obj)
plot_n_neigh_k_correspondence <- function(nn_object_n_clusters) {
    nn_object_n_clusters <- nn_object_n_clusters$n_neigh_k_corresp
    for (config_name in names(nn_object_n_clusters)) {
        for (n_neighbours in names(nn_object_n_clusters[[config_name]])) {
            nn_object_n_clusters[[config_name]][[n_neighbours]] <- as.integer(nn_object_n_clusters[[config_name]][[n_neighbours]])
        }
    }
    melted_obj <- melt_named_list(nn_object_n_clusters)
    colnames(melted_obj) <- c("k", "n_neigh", "config_name")

    melted_obj$n_neigh <- factor(melted_obj$n_neigh)
    melted_obj$n_neigh <- factor(melted_obj$n_neigh, levels(melted_obj$n_neigh)[stringr::str_order(levels(melted_obj$n_neigh), numeric = TRUE)])

    max_y <- max(melted_obj$k)
    max_y <- max_y + ifelse(max_y %% 5, 5 - max_y %% 5, 0)
    min_y <- min(melted_obj$k)
    min_y <- min_y - min_y %% 5

    # generate additional y ticks that would simulate the exponential tendency
    chosen_breaks <- generate_breaks(min_y, max_y)

    ggplot2::ggplot(
        melted_obj,
        ggplot2::aes(
            x = .data$n_neigh,
            y = .data$k,
            fill = .data$config_name
        )
    ) +
        ggplot2::geom_hline(
            yintercept = chosen_breaks,
            linetype = "dashed",
            color = "#bcc4be"
        ) +
        ggplot2::geom_boxplot() +
        ggplot2::theme_classic() +
        ggplot2::scale_y_continuous(breaks = chosen_breaks, trans = "log10") +
        ggplot2::labs(
            x = "# of nearest neighbours",
            fill = "configuration"
        ) +
        ggplot2::ggtitle("Distribution of k across different seeds")
}

# 3. ECS distribution across different seeds for different number of neighbours

#' Graph construction parameters - ECC facet
#'
#' @description Display, for all configurations consisting in different number
#' of neighbours, graph types and base embeddings, the EC Consistency of the partitions
#' obtained over multiple runs on an UMAP embedding.
#'
#' @param nn_ecs_object An object or a concatenation of objects returned by the
#' `get_nn_importance` method.
#' @param boxplot_width Used for adjusting the width of the boxplots; the value will
#' be passed to the `width` argument of the `ggplot2::geom_boxplot` method.
#'
#' @return A ggplot2 object.
#' @export
#'
#'
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_emb <- matrix(runif(100 * 10), nrow = 100, byrow = TRUE)
#' rownames(pca_emb) <- as.character(1:100)
#' colnames(pca_emb) <- paste0("PC_", 1:10)
#'
#' nn_stability_obj <- assess_nn_stability(
#'     embedding = pca_emb,
#'     n_neigh_sequence = c(10, 15, 20),
#'     n_repetitions = 5,
#'     graph_reduction_type = "PCA",
#'     clustering_algorithm = 1
#' )
#' plot_n_neigh_ecs(nn_stability_obj)
plot_n_neigh_ecs <- function(nn_ecs_object,
                             boxplot_width = 0.5) {
    nn_ecs_object <- nn_ecs_object$n_neigh_ec_consistency
    for (config_name in names(nn_ecs_object)) {
        for (n_neighbours in names(nn_ecs_object[[config_name]])) {
            nn_ecs_object[[config_name]][[n_neighbours]] <- as.numeric(nn_ecs_object[[config_name]][[n_neighbours]])
        }
    }
    melted_obj <- melt_named_list(nn_ecs_object)
    colnames(melted_obj) <- c("ECC", "n_neigh", "config_name")

    melted_obj$n_neigh <- factor(melted_obj$n_neigh)
    melted_obj$n_neigh <- factor(melted_obj$n_neigh, levels(melted_obj$n_neigh)[stringr::str_order(levels(melted_obj$n_neigh), numeric = TRUE)])

    ggplot2::ggplot(
        melted_obj,
        ggplot2::aes(
            x = .data$n_neigh,
            y = .data$ECC,
            fill = .data$config_name
        )
    ) +
        ggplot2::geom_boxplot(width = boxplot_width) +
        ggplot2::theme_classic() +
        ggplot2::labs(
            x = "# of nearest neighbours",
            y = "EC consistency",
            fill = "configuration"
        ) +
        ggplot2::ggtitle("Distribution of ECC across different seeds for different # neighbours")
}
