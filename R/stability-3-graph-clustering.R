# 3. The assessment of the stability for clustering paramters
# (such as clustering method, number of clusters)

algorithm_names <- c("Louvain", "Louvain.refined", "SLM", "Leiden", "Leiden_matrix", "Leidenbase", "Leiden_igraph")
algorithm_names_mapping <- list(
    Louvain = 1,
    Louvain.refined = 2,
    SLM = 3,
    Leiden = 4,
    Leiden_matrix = 5,
    Leidenbase = 6,
    Leiden_igraph = 7
)

# The point shapes of the clustering methods or configurations in the plots,
# in the order they are drawn: the five filled shapes, then again from the
# first. Each one also has its own position within a group of points and its
# name in the legend.
method_shapes <- function(n_methods) {
    rep_len(21:25, n_methods)
}

seed <- NULL
chunk_job_indices <- NULL

#' Merge Partitions from different Resolutions
#'
#' @description Merge partitions obtained with different resolution values. The
#' partitions will be grouped based on the number of clusters. The identical
#' partitions will be merged into a single partition by updating the frequency
#' using the `merge_partitions` method.
#'
#' @param res_obj A list associated to a configuration field from the object
#' returned by the `assess_clustering_importance` method.
#'
#' @return A list having one field assigned to each number of clusters. A number
#' of cluster will contain a list of all merged partitions. To avoid duplicates,
#' `merged_partitions` with threshold 1 is applied.
merge_resolutions <- function(res_obj) {
    clusters_obj <- list()
    ncores <- foreach::getDoParWorkers()

    # concatenate all partitions having the same number of clusters into a list
    for (res.val in names(res_obj)) {
        for (k in names(res_obj[[res.val]]$clusters)) {
            if (!(k %in% names(clusters_obj))) {
                clusters_obj[[k]] <- res_obj[[res.val]]$clusters[[k]]$partitions
            } else {
                clusters_obj[[k]] <- c(
                    clusters_obj[[k]],
                    res_obj[[res.val]]$clusters[[k]]$partitions
                )
            }
        }
    }

    k_vals <- sort_numeric_labels(names(clusters_obj))
    clusters_obj <- clusters_obj[k_vals]

    i <- 1

    # merge identical partitions from each list for a fixed k
    clusters_obj <- foreach::foreach(
        i = seq_along(clusters_obj),
        .inorder = TRUE
    ) %do% {
        merge_partitions(clusters_obj[[i]])
    }

    names(clusters_obj) <- k_vals

    clusters_obj
}

summarize_clustering_memberships <- function(clustering_memberships,
                                             seed_sequence,
                                             ecs_thresh) {
    different_partitions <- list()

    # group the partitions by the number of clusters
    for (i in seq_along(seed_sequence)) {
        k <- as.character(length(unique(clustering_memberships[[i]])))

        if (!(k %in% names(different_partitions))) {
            different_partitions[[k]] <- list()
            different_partitions[[k]][[1]] <- list(
                mb = clustering_memberships[[i]],
                freq = 1,
                seed = seed_sequence[i]
            )
        } else {
            index <- length(different_partitions[[k]])
            different_partitions[[k]][[index + 1]] <- list(
                mb = clustering_memberships[[i]],
                freq = 1,
                seed = seed_sequence[i]
            )
        }
    }

    different_partitions <- different_partitions[
        sort_numeric_labels(names(different_partitions))
    ]

    # merge the partitions using the ecs threshold
    unique_partitions <- list()
    for (k in names(different_partitions)) {
        different_partitions[[k]] <- merge_partitions(
            partition_list = different_partitions[[k]],
            ecs_thresh = ecs_thresh,
            order_logic = "freq" # TODO change to avg agreement
        )

        unique_partitions <- c(
            unique_partitions,
            different_partitions[[k]]$partitions
        )
    }

    if (length(different_partitions) == 1) {
        return(list(
            clusters = different_partitions,
            ecc = different_partitions[[1]]$ecc
        ))
    }

    if (length(unique_partitions) == 1) {
        return(list(
            clusters = different_partitions,
            ecc = rep(1, length(unique_partitions[[1]]$mb))
        ))
    }

    list(
        clusters = different_partitions,
        ecc = weighted_element_consistency(
            lapply(unique_partitions, function(x) {
                x$mb
            }),
            sapply(unique_partitions, function(x) {
                x$freq
            })
        )
    )
}

#' Assessment of Stability for Graph Clustering
#' @description Evaluates the stability of different graph clustering methods
#' in the clustering pipeline. The method will iterate through different values of
#' the resolution parameter and compare, using the EC Consistency score, the
#' partitions obtained at different seeds.
#'
#' @param graph_adjacency_matrix A square adjacency matrix based on which an igraph
#' object will be built. The matrix should have rownames and colnames that correspond
#' to the names of the cells.
#' @param resolution A sequence of resolution values. The resolution parameter
#' controls the coarseness of the clustering. The higher the resolution, the more
#' clusters will be obtained. The resolution parameter is used in the community
#' detection algorithms.
#' @param n_repetitions The number of repetitions of applying the pipeline with
#' different seeds; ignored if seed_sequence is provided by the user. Defaults to `100`.
#' @param seed_sequence A custom seed sequence; if the value is NULL, the
#' sequence will be built starting from 1 with a step of 100.
#' @param ecs_thresh The ECS threshold used for merging similar clusterings.
#' @param clustering_algorithm An index or a list of indexes indicating which community detection
#' algorithm will be used: Louvain (1), Louvain refined (2), SLM (3), Leiden with
#' the `leiden` package (4, or 5 for a dense matrix, deprecated), Leiden with the
#' `leidenbase` package (6), or native C Leiden with `igraph::cluster_leiden()` (7).
#' More details can be found in Seurat's `FindClusters` function. Defaults to `1:3`.
#' @param clustering_arguments A list of additional arguments that will be passed to the
#' clustering method. More details can be found in the Seurat's `FindClusters` function.
#' @param verbose Boolean value used for displaying the progress bar.
#'
#' @return A list having two fields:
#'
#' * `split_by_resolution` - a list that contains, for each clustering method
#' and each resolution value, the merged partitions grouped by cluster count and
#' their EC consistency across seeds
#' * `split_by_k` - a list that contains, for each clustering method and each
#' observed number of clusters `k`, the merged partitions and EC consistency
#' aggregated across resolutions producing `k` clusters
#'
#' @export
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_embedding <- matrix(runif(100 * 30), nrow = 100)
#' rownames(pca_embedding) <- paste0("cell_", seq_len(nrow(pca_embedding)))
#' colnames(pca_embedding) <- paste0("PC_", 1:30)
#'
#'
#' adj_matrix <- getNNmatrix(
#'     RANN::nn2(pca_embedding, k = 10)$nn.idx,
#'     10,
#'     0,
#'     -1
#' )$nn
#' rownames(adj_matrix) <- paste0("cell_", seq_len(nrow(adj_matrix)))
#' colnames(adj_matrix) <- paste0("cell_", seq_len(ncol(adj_matrix)))
#'
#' # alternatively, the adj_matrix can be calculated
#' # using the `Seurat::FindNeighbors` function.
#'
#' clust_diff_obj <- assess_clustering_stability(
#'     graph_adjacency_matrix = adj_matrix,
#'     resolution = c(0.5, 1),
#'     n_repetitions = 10,
#'     clustering_algorithm = 1:2,
#'     verbose = TRUE
#' )
#' plot_clustering_overall_stability(clust_diff_obj)
assess_clustering_stability <- function(graph_adjacency_matrix,
                                        resolution,
                                        n_repetitions = 100,
                                        seed_sequence = NULL,
                                        ecs_thresh = 1,
                                        clustering_algorithm = 1:3,
                                        clustering_arguments = list(),
                                        verbose = TRUE) {
    # BUG there are some performance issues, make sure the main runtime is caused by the clustering method
    # TODO add leidenbase implementation for the algorithm = 4
    ncores <- foreach::getDoParWorkers()
    # check the parameters
    if (!inherits(graph_adjacency_matrix, "igraph")) {
        if ((!is.matrix(graph_adjacency_matrix) && !inherits(graph_adjacency_matrix, "Matrix")) ||
            length(dim(graph_adjacency_matrix)) != 2L ||
            nrow(graph_adjacency_matrix) < 1L ||
            nrow(graph_adjacency_matrix) != ncol(graph_adjacency_matrix)) {
            stop("graph_adjacency_matrix must be a non-empty square matrix (or igraph).")
        }
        adj_rn <- rownames(graph_adjacency_matrix)
        adj_cn <- colnames(graph_adjacency_matrix)
        if (!is.null(adj_rn)) {
            validate_cell_ids(adj_rn, "rownames(graph_adjacency_matrix)")
        }
        if (!is.null(adj_cn)) {
            validate_cell_ids(adj_cn, "colnames(graph_adjacency_matrix)")
        }
        if (!is.null(adj_rn) && !is.null(adj_cn) && !identical(adj_rn, adj_cn)) {
            col_idx <- match(adj_rn, adj_cn)
            if (anyNA(col_idx)) {
                stop("rownames and colnames of graph_adjacency_matrix must contain the same cell identifiers.")
            }
            graph_adjacency_matrix <- graph_adjacency_matrix[, col_idx, drop = FALSE]
        }
    }

    if (!is.numeric(resolution) || any(!is.finite(resolution))) {
        stop("resolution parameter should be a finite numeric vector")
    }
    resolution <- unique(resolution)

    if (!is.numeric(ecs_thresh) || length(ecs_thresh) != 1L || !is.finite(ecs_thresh)) {
        stop("ecs_thresh parameter should be numeric")
    }

    # create a seed sequence if it's not provided (seed_sequence overrides n_repetitions)
    seed_sequence <- validate_seed_sequence(seed_sequence, n_repetitions)
    n_repetitions <- length(seed_sequence)

    if (!is.numeric(clustering_algorithm) || length(clustering_algorithm) == 0L || !(all(clustering_algorithm %in% 1:7))) {
        stop("algorithm should be a non-empty vector of numbers between 1 and 7")
    }
    preflight_clustering_algorithms(clustering_algorithm)

    if (!is.logical(verbose)) {
        stop("verbose parameter should be logical")
    }

    result_object <- list()

    # additional arguments used by the clustering method

    # if (min(algorithm) < 4) {
    use_shared_adj <- ncores > 1 && is_package_installed("SharedObject")
    if (use_shared_adj) {
        graph_adjacency_matrix_shared <- SharedObject::share(graph_adjacency_matrix)
    } else {
        graph_adjacency_matrix_shared <- graph_adjacency_matrix
    }
    on.exit(
        {
            if (use_shared_adj && exists("graph_adjacency_matrix_shared", inherits = FALSE)) {
                graph_adjacency_matrix_shared <- SharedObject::unshare(graph_adjacency_matrix_shared)
                rm(graph_adjacency_matrix_shared)
            }
            if (exists("graph_adjacency_matrix", inherits = FALSE)) {
                rm(graph_adjacency_matrix)
            }
            run_optional_gc()
        },
        add = TRUE
    )
    # }

    # the variables needed in the PSOCK processes
    clustering_functions <- prepare_clustering_functions_for_workers()
    package_needed <- c()
    if (length(intersect(clustering_algorithm, 4:5)) > 0) {
        package_needed <- c(package_needed, "leiden")
    }

    for (alg_index in clustering_algorithm) {
        # FIXME edit this once you will be able to share an igraph
        # if (algorithm == 4) {
        #     g <- igraph::graph_from_adjacency_matrix(
        #         adjmatrix = graph_adjacency_matrix,
        #         mode = ifelse(Matrix::isSymmetric(graph_adjacency_matrix), "undirected", "directed"),
        #         weighted = TRUE
        #     )

        #     if (ncores > 1) {
        #         graph_adjacency_matrix_shared <- SharedObject::share(g)
        #     } else {
        #         graph_adjacency_matrix_shared <- g
        #     }
        # }

        alg_name <- algorithm_names[alg_index]
        current_clustering_arguments <- process_clustering_arguments(clustering_arguments, alg_index)

        if (verbose) {
            pb <- progress::progress_bar$new(
                format = glue::glue("{alg_name} - res :res [:bar] eta: :eta  total elapsed: :elapsed"),
                total = length(resolution),
                clear = FALSE,
                width = 80
            )
            pb$tick(0)
        }

        # Process resolutions in bounded batches inside a helper scope so
        # raw partition vectors and loop locals expire immediately after each batch.
        n_res <- length(resolution)
        result_object[[alg_name]] <- list()
        if (n_res == 0L) {
            next
        }
        res_labels <- format_unique_resolution_labels(resolution)
        batch_size <- if (ncores <= 1L) 1L else max(as.integer(ncores), 4L)
        batch_starts <- seq.int(1L, n_res, by = batch_size)

        run_resolution_batch <- function(batch_resolutions,
                                         graph_adjacency_matrix_shared,
                                         clustering_functions,
                                         current_clustering_arguments) {
            n_batch_res <- length(batch_resolutions)
            clustering_jobs <- data.frame(
                local_res_index = rep(seq_len(n_batch_res), each = length(seed_sequence)),
                seed_index = rep(seq_along(seed_sequence), times = n_batch_res),
                resolution = rep(batch_resolutions, each = length(seed_sequence)),
                seed = rep(seed_sequence, times = n_batch_res)
            )
            needed_vars <- c(
                "clustering_jobs",
                "clustering_functions",
                "graph_adjacency_matrix_shared",
                "current_clustering_arguments"
            )

            # Strided chunking amortizes PSOCK RPC overhead across workers while
            # mixing resolutions evenly per chunk for balanced execution.
            n_jobs <- nrow(clustering_jobs)
            job_chunks <- if (ncores > 1L && n_jobs > 1L) {
                n_chunks <- min(n_jobs, ncores * 2L)
                unname(split(seq_len(n_jobs), ((seq_len(n_jobs) - 1L) %% n_chunks) + 1L))
            } else {
                as.list(seq_len(n_jobs))
            }
            all_vars <- ls()

            clustering_job_chunks <- foreach::foreach(
                chunk_job_indices = job_chunks,
                .inorder = FALSE,
                .noexport = all_vars[!(all_vars %in% needed_vars)],
                .packages = package_needed
            ) %dopar% {
                lapply(chunk_job_indices, function(job_index) {
                    cl_result <- do.call(
                        clustering_functions,
                        c(
                            list(
                                object = graph_adjacency_matrix_shared,
                                resolution = clustering_jobs$resolution[[job_index]],
                                seed = clustering_jobs$seed[[job_index]]
                            ),
                            current_clustering_arguments
                        )
                    )

                    list(
                        local_res_index = clustering_jobs$local_res_index[[job_index]],
                        seed_index = clustering_jobs$seed_index[[job_index]],
                        mb = cl_result
                    )
                })
            }

            partitions_by_batch <- vector("list", n_batch_res)
            for (i in seq_len(n_batch_res)) {
                partitions_by_batch[[i]] <- vector("list", length(seed_sequence))
            }

            for (chunk_results in clustering_job_chunks) {
                for (job_result in chunk_results) {
                    partitions_by_batch[[job_result$local_res_index]][[job_result$seed_index]] <-
                        job_result$mb
                }
            }

            batch_summaries <- vector("list", n_batch_res)
            names(batch_summaries) <- res_labels[match(batch_resolutions, resolution)]
            for (local_idx in seq_len(n_batch_res)) {
                res <- batch_resolutions[local_idx]
                if (verbose) {
                    pb$tick(0, tokens = list(res = res))
                }
                batch_summaries[[local_idx]] <- summarize_clustering_memberships(
                    clustering_memberships = partitions_by_batch[[local_idx]],
                    seed_sequence = seed_sequence,
                    ecs_thresh = ecs_thresh
                )
                if (verbose) {
                    pb$tick(tokens = list(res = res))
                }
            }
            batch_summaries
        }

        for (batch_start in batch_starts) {
            batch_end <- min(batch_start + batch_size - 1L, n_res)
            batch_resolutions <- resolution[seq.int(batch_start, batch_end)]
            batch_summaries <- run_resolution_batch(
                batch_resolutions = batch_resolutions,
                graph_adjacency_matrix_shared = graph_adjacency_matrix_shared,
                clustering_functions = clustering_functions,
                current_clustering_arguments = current_clustering_arguments
            )
            for (res_key in names(batch_summaries)) {
                result_object[[alg_name]][[res_key]] <- batch_summaries[[res_key]]
            }
        }
    }

    # Cleanup of shared graph adjacency matrix is registered immediately after share().

    split_by_k <- lapply(algorithm_names[clustering_algorithm], function(alg_name) {
        merge_resolutions(result_object[[alg_name]])
    })

    names(split_by_k) <- algorithm_names[clustering_algorithm]

    list(
        split_by_resolution = result_object,
        split_by_k = split_by_k
    )
}

#' Clustering Method per value Stability Boxplot
#'
#' @description Display EC consistency across clustering methods, calculated
#' for each value of the resolution parameter or the number of clusters.
#'
#' @param clust_object An object returned by the
#' `assess_clustering_stability` method.
#' @param value_type A string that specifies the type of value that was used
#' for grouping the partitions and calculating the ECC score. It can be either
#' `k` or `resolution`. Defaults to `k`.
#'
#' @return A ggplot2 object with the EC consistency distributions grouped by
#' the clustering methods. Higher consistency indicates a more stable clustering.
#' The X axis is decided by the `value_type` parameter.
#' @export
#'
#'
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_embedding <- matrix(runif(100 * 30), nrow = 100)
#' rownames(pca_embedding) <- paste0("cell_", seq_len(nrow(pca_embedding)))
#' colnames(pca_embedding) <- paste0("PC_", 1:30)
#'
#'
#' adj_matrix <- getNNmatrix(
#'     RANN::nn2(pca_embedding, k = 10)$nn.idx,
#'     10,
#'     0,
#'     -1
#' )$nn
#' rownames(adj_matrix) <- paste0("cell_", seq_len(nrow(adj_matrix)))
#' colnames(adj_matrix) <- paste0("cell_", seq_len(ncol(adj_matrix)))
#'
#' # alternatively, the adj_matrix can be calculated
#' # using the `Seurat::FindNeighbors` function.
#'
#' clust_diff_obj <- assess_clustering_stability(
#'     graph_adjacency_matrix = adj_matrix,
#'     resolution = c(0.5, 1),
#'     n_repetitions = 10,
#'     clustering_algorithm = 1:2,
#'     verbose = FALSE
#' )
#' plot_clustering_per_value_stability(clust_diff_obj)
plot_clustering_per_value_stability <- function(clust_object,
                                                value_type = c("k", "resolution")) {
    value_type <- value_type[value_type %in% c("k", "resolution")]
    # TODO add empty boxplots for the missing values for k at least to help differentiate

    if (length(value_type) > 1) {
        value_type <- value_type[1]
    }

    if (length(value_type) == 0) {
        stop("`value_type` should contain either `k` or `resolution`")
    }

    ecc_vals <- lapply(clust_object[[paste0("split_by_", value_type)]], function(by_alg) {
        lapply(by_alg, function(by_value) {
            by_value$ecc
        })
    })

    melted_df <- melt_named_list(ecc_vals)
    colnames(melted_df) <- c("ecc", value_type, "method")
    melted_df$method <- factor(melted_df$method)
    unique_vals <- sort_numeric_labels(unique(melted_df[[value_type]]))
    melted_df[[value_type]] <- factor(melted_df[[value_type]], levels = unique_vals)


    ggplot2::ggplot(
        melted_df,
        ggplot2::aes(x = .data[[value_type]], y = .data$ecc, fill = .data$method)
    ) +
        ggplot2::geom_boxplot() +
        ggplot2::theme_bw() +
        ggplot2::ggtitle(paste0("Clustering stability per ", value_type))
}



#' Clustering Method Overall Stability Boxplot
#'
#' @description Display EC consistency across clustering methods by summarising
#' the distribution of the EC consistency for each number of clusters.
#'
#' @param clust_object An object returned by the
#' `assess_clustering_stability` method.
#' @param value_type A string that specifies the type of value that was used
#' for grouping the partitions and calculating the ECC score. It can be either
#' `k` or `resolution`. Defaults to `k`.
#' @param summary_function The function that will be used to summarize the
#' distribution of the ECC values obtained for each number of clusters. Defaults
#' to `median`.
#'
#' @return A ggplot2 object with the EC consistency distributions grouped by
#' the clustering methods. Higher consistency indicates
#' a more stable clustering.
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_embedding <- matrix(runif(100 * 30), nrow = 100)
#' rownames(pca_embedding) <- paste0("cell_", seq_len(nrow(pca_embedding)))
#' colnames(pca_embedding) <- paste0("PC_", 1:30)
#'
#'
#' adj_matrix <- getNNmatrix(
#'     RANN::nn2(pca_embedding, k = 10)$nn.idx,
#'     10,
#'     0,
#'     -1
#' )$nn
#' rownames(adj_matrix) <- paste0("cell_", seq_len(nrow(adj_matrix)))
#' colnames(adj_matrix) <- paste0("cell_", seq_len(ncol(adj_matrix)))
#'
#' # alternatively, the adj_matrix can be calculated
#' # using the `Seurat::FindNeighbors` function.
#'
#' clust_diff_obj <- assess_clustering_stability(
#'     graph_adjacency_matrix = adj_matrix,
#'     resolution = c(0.5, 1),
#'     n_repetitions = 10,
#'     clustering_algorithm = 1:2,
#'     verbose = FALSE
#' )
#' plot_clustering_overall_stability(clust_diff_obj)
plot_clustering_overall_stability <- function(clust_object,
                                              value_type = c("k", "resolution"),
                                              summary_function = stats::median) {
    value_type <- value_type[value_type %in% c("k", "resolution")]

    if (length(value_type) > 1) {
        value_type <- value_type[1]
    }

    if (length(value_type) == 0) {
        stop("`value_type` should contain either `k` or `resolution`")
    }

    ecc_vals <- lapply(
        clust_object[[paste0("split_by_", value_type)]],
        function(by_alg) {
            lapply(by_alg, function(by_value) {
                summary_function(by_value$ecc)
            })
        }
    )

    melted_df <- melt_named_list(ecc_vals)
    colnames(melted_df) <- c("ecc", value_type, "method")
    melted_df$method <- factor(melted_df$method)
    melted_df[[value_type]] <- factor(melted_df[[value_type]])

    ggplot2::ggplot(
        melted_df,
        ggplot2::aes(x = .data$method, y = .data$ecc, fill = .data$method)
    ) +
        ggplot2::geom_boxplot() +
        ggplot2::theme_bw() +
        ggplot2::ggtitle(paste0("Overall clustering stability grouped by ", value_type))
}

#' Clustering Method Stability Facet Plot
#'
#' @description Display the distribution of the EC consistency for each
#' clustering method and each resolution value on a given embedding The `all`
#' field of the object returned by the `get_clustering_difference_object` method is used.
#'
#' @param clust_object An object returned by the
#' `assess_clustering_stability` method.
#' @param embedding An embedding (only the first two dimensions will be used for
#' visualization).
#' @param low_limit The lowest value of ECC that will be displayed on the embedding.
#' @param high_limit The highest value of ECC that will be displayed on the embedding.
#' @param grid Boolean value indicating whether the facet should be a grid (where each
#' row is associated with a resolution value and each column with a clustering method) or
#' a wrap.
#'
#' @return A ggplot2 object.
#' #TODO should export
#'
#'
#' @examples
#' # FIXME fix the examples
#' # set.seed(2021)
#' # # create an artificial PCA embedding
#' # pca_embedding <- matrix(runif(100 * 30), nrow = 100)
#' # rownames(pca_embedding) <- as.character(1:100)
#' # colnames(pca_embedding) <- paste0("PCA_", 1:30)
#'
#' # adj_matrix <- Seurat::FindNeighbors(pca_embedding,
#' #     k.param = 10,
#' #     nn.method = "rann",
#' #     verbose = FALSE,
#' #     compute.SNN = FALSE
#' # )$nn
#' # clust_diff_obj <- assess_clustering_stability(
#' #     graph_adjacency_matrix = adj_matrix,
#' #     resolution = c(0.5, 1),
#' #     n_repetitions = 10,
#' #     algorithm = 1:2,
#' #     verbose = FALSE
#' # )
#' # plot_clustering_difference_facet(clust_diff_obj, pca_embedding)
plot_clustering_difference_facet <- function(clust_object,
                                             embedding,
                                             low_limit = 0,
                                             high_limit = 1,
                                             grid = TRUE) {
    # check parameters

    # TODO adapt to the new object
    return(1)
    if (!is.logical(grid)) {
        stop("grid parameter should be logical")
    }

    if (!is.numeric(low_limit)) {
        stop("low_limit parameter should be numeric")
    }

    if (!is.numeric(high_limit)) {
        stop("high_limit parameter should be numeric")
    }

    npoints <- nrow(embedding)
    if (length(clust_object$all[[1]][[1]]) != npoints) {
        stop("The provided embedding and the consistency arrays must have the same number of elements!")
    }

    if (ncol(embedding) < 2) {
        stop("The embedding should have at least two dimensions!")
    }

    melt_obj <- melt_named_list(clust_object$all)

    n_embeeding_repetitions <- nrow(melt_obj) / npoints

    melt_obj["x"] <- rep(embedding[, 1], n_embeeding_repetitions)
    melt_obj["y"] <- rep(embedding[, 2], n_embeeding_repetitions)

    melt_obj["value"][melt_obj["value"] < low_limit] <- low_limit
    melt_obj["value"][melt_obj["value"] > high_limit] <- high_limit

    return_plot <- ggplot2::ggplot(
        melt_obj,
        ggplot2::aes(
            x = .data$x,
            y = .data$y,
            color = .data$value
        )
    ) +
        ggplot2::geom_point() +
        ggplot2::scale_color_viridis_c() +
        ggplot2::theme_bw() +
        ggplot2::theme(
            panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank()
        ) +
        ggplot2::labs(
            color = "ECC",
            x = colnames(embedding)[1],
            y = colnames(embedding)[2]
        )

    if (grid) {
        return(return_plot + ggplot2::facet_grid(L2 ~ L1))
    }

    return_plot + ggplot2::facet_wrap(~ L2 + L1)
}



#' Correspondence Between Resolution and the Number of Clusters
#'
#' @description For each configuration provided in the clust_object, display
#' what number of clusters appear for different values of the
#' resolution parameters.
#'
#'
#' @param clust_object An object returned by the
#' `assess_clustering_stability` method.
#' @param colour_information String that specifies the information type that
#' will be illustrated using gradient colour: either `freq_part` for the
#' frequency of the most common partition or `ecc` for the
#' Element-Centric Consistency of the partitions obtained when the the number
#' of clusters is fixed. Defaults to `ecc`.
#' @param dodge_width Used for adjusting the distance between the boxplots
#' representing a clustering method. Defaults to `0.3`.
#' @param pt_size_range Indicates the minimum and the maximum size a point
#' on the plot can have. Defaults to `c(1.5, 4)`.
#' @param summary_function The function that will be used to summarize the
#' distribution of the ECC values obtained for each number of clusters. Defaults
#' to `median`.
#'
#' @return A ggplot2 object. Different shapes of points indicate different
#' parameter configuration, while the color
#' illustrates the frequency of the most common partition or the Element-Centric Consistency
#' of the partitions. The frequency is calculated
#' as the fraction between the number of total appearances of partitions with a specific
#' number of clusters and resolution value and the number of
#' runs. The size
#' illustrates the frequency of the most common partition with *k* clusters relative to the
#' partitions obtained with the same resolution value and have *k* clusters.
#' @export
#'
#'
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_embedding <- matrix(runif(100 * 30), nrow = 100)
#' rownames(pca_embedding) <- paste0("cell_", seq_len(nrow(pca_embedding)))
#' colnames(pca_embedding) <- paste0("PC_", 1:30)
#'
#'
#' adj_matrix <- getNNmatrix(
#'     RANN::nn2(pca_embedding, k = 10)$nn.idx,
#'     10,
#'     0,
#'     -1
#' )$nn
#' rownames(adj_matrix) <- paste0("cell_", seq_len(nrow(adj_matrix)))
#' colnames(adj_matrix) <- paste0("cell_", seq_len(ncol(adj_matrix)))
#'
#' # alternatively, the adj_matrix can be calculated
#' # using the `Seurat::FindNeighbors` function.
#'
#' clust_diff_obj <- assess_clustering_stability(
#'     graph_adjacency_matrix = adj_matrix,
#'     resolution = c(0.5, 1),
#'     n_repetitions = 10,
#'     clustering_algorithm = 1:2,
#'     verbose = FALSE
#' )
#' plot_k_resolution_corresp(clust_diff_obj)
plot_k_resolution_corresp <- function(clust_object,
                                      colour_information = c("ecc", "freq_k"),
                                      dodge_width = 0.3,
                                      pt_size_range = c(1.5, 4),
                                      summary_function = stats::median) {
    # TODO check the colors and the vertical lines, try to help the user
    if (length(colour_information) > 1) {
        colour_information <- colour_information[1]
    }

    if (!(colour_information %in% c("ecc", "freq_k"))) {
        stop("colour_information can be either `ecc` or `freq_k`")
    }

    clust_object <- clust_object$split_by_resolution

    # use the names of the fields from the list
    res_object_names <- names(clust_object)

    # create a dataframe that contains the number of cases when,
    # for a given resolution, a number of clusters was obtained
    for (i in seq_along(clust_object)) {
        res_object <- clust_object[[i]]

        n_runs <- sum(sapply(res_object[[names(res_object)[1]]]$clusters, function(x) {
            sum(sapply(x$partitions, function(y) {
                y$freq
            }))
        }))

        list_appereances <- lapply(res_object, function(x) {
            lapply(x$clusters, function(y) {
                y$partitions[[1]]$freq
            })
        })
        temp_appereances <- melt_named_list(list_appereances)
        colnames(temp_appereances) <- c(
            "freq_partition",
            "number_clusters",
            "resolution_value"
        )

        temp_appereances[["freq_k"]] <- unlist(lapply(res_object, function(x) {
            lapply(x$clusters, function(y) {
                sum(sapply(y$partitions, function(z) {
                    z$freq
                }))
            })
        }))

        temp_appereances[["configuration"]] <- rep(res_object_names[i], nrow(temp_appereances))
        temp_appereances$freq_partition <- temp_appereances$freq_partition / temp_appereances$freq_k
        temp_appereances$freq_k <- temp_appereances$freq_k / n_runs
        temp_appereances$ecc <- unlist(lapply(res_object, function(x) {
            sapply(x$clusters, function(k) {
                summary_function(k$ecc)
            })
        }))

        if (i == 1) {
            appearances_df <- temp_appereances
        } else {
            appearances_df <- rbind(appearances_df, temp_appereances)
        }
    }

    appearances_df[["configuration"]] <- factor(appearances_df[["configuration"]])
    appearances_df[["number_clusters"]] <- factor(as.numeric(appearances_df[["number_clusters"]]))
    appearances_df[["resolution_value"]] <- factor(
        appearances_df[["resolution_value"]],
        levels = sort_numeric_labels(unique(appearances_df[["resolution_value"]]))
    )

    main_plot <- ggplot2::ggplot(
        appearances_df,
        ggplot2::aes(
            y = .data$number_clusters,
            x = .data$resolution_value,
            size = .data$freq_partition,
            fill = .data[[colour_information]],
            shape = .data$configuration,
            group = .data$configuration
        )
    ) +
        ggplot2::geom_hline(
            yintercept = unique(appearances_df$number_clusters),
            linetype = "dashed",
            color = "#e3e3e3"
        ) +
        ggplot2::geom_vline(
            xintercept = unique(appearances_df$resolution_value),
            linetype = "dashed",
            color = "#e3e3e3"
        ) +
        ggplot2::geom_point(position = ggplot2::position_dodge(width = dodge_width)) +
        ggplot2::theme_classic() +
        ggplot2::scale_fill_viridis_c(guide = "colorbar") +
        ggplot2::scale_shape_manual(
            name = "Clustering method",
            values = method_shapes(nlevels(appearances_df$configuration)),
            guide = "legend"
        ) +
        ggplot2::labs(
            x = "resolution",
            y = "k"
        ) +
        ggplot2::scale_size_continuous(range = pt_size_range, guide = "legend") +
        ggplot2::theme(axis.text.x = ggplot2::element_text(
            angle = 90,
            vjust = 0.5,
            hjust = 1
        )) +
        ggplot2::guides(
            shape = ggplot2::guide_legend(override.aes = list(size = max(pt_size_range)))
        )

    return(main_plot)
}

#' Relationship Between the Number of Clusters and the Number of Unique Partitions
#'
#' @description For each configuration provided in clust_object, display how
#' many different partitions with the same number of clusters can be obtained
#' by changing the seed.
#'
#' @param clust_object An object returned by the
#' `assess_clustering_stability` method.
#' @param colour_information String that specifies the information type that will be
#' illustrated using gradient colour: either `freq_part` for the frequency of the
#' most common partition or `ecc` for the Element-Centric Consistency
#' of the partitions obtained when the the number of clusters is fixed. Defaults to `ecc`.
#' @param dodge_width Used for adjusting the distance between the boxplots representing
#' a clustering method. Defaults to `0.3`.
#' @param pt_size_range Indicates the minimum and the maximum size a point on the plot can have.
#' Defaults to `c(1.5, 4)`.
#' @param summary_function The function that will be used to summarize the
#' distribution of the ECC values obtained for each number of clusters. Defaults
#' to `median`.
#' @param y_step The step used for the y-axis. Defaults to `5`.
#'
#' @return A ggplot2 object. The color gradient suggests the frequency of the most
#' common partition relative to the total number of appearances of that specific
#' number of clusters or the Element-Centric Consistency of the partitions. The size
#' illustrates the frequency of the partitions with *k* clusters relative to the
#' total number of partitions. The shape of the points indicates the clustering method.
#' @export
#'
#'
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_embedding <- matrix(runif(100 * 30), nrow = 100)
#' rownames(pca_embedding) <- paste0("cell_", seq_len(nrow(pca_embedding)))
#' colnames(pca_embedding) <- paste0("PC_", 1:30)
#'
#'
#' adj_matrix <- getNNmatrix(
#'     RANN::nn2(pca_embedding, k = 10)$nn.idx,
#'     10,
#'     0,
#'     -1
#' )$nn
#' rownames(adj_matrix) <- paste0("cell_", seq_len(nrow(adj_matrix)))
#' colnames(adj_matrix) <- paste0("cell_", seq_len(ncol(adj_matrix)))
#'
#' # alternatively, the adj_matrix can be calculated
#' # using the `Seurat::FindNeighbors` function.
#'
#' clust_diff_obj <- assess_clustering_stability(
#'     graph_adjacency_matrix = adj_matrix,
#'     resolution = c(0.5, 1),
#'     n_repetitions = 10,
#'     clustering_algorithm = 1:2,
#'     verbose = FALSE
#' )
#' plot_k_n_partitions(clust_diff_obj)
plot_k_n_partitions <- function(clust_object,
                                colour_information = c("ecc", "freq_part"),
                                dodge_width = 0.3,
                                pt_size_range = c(1.5, 4),
                                summary_function = stats::median,
                                y_step = 5) {
    if (length(colour_information) > 1) {
        colour_information <- colour_information[1]
    }

    if ("split_by_k" %in% names(clust_object)) {
        clust_object <- clust_object$split_by_k
    }

    if (!(colour_information %in% c("ecc", "freq_part"))) {
        stop("colour_information can be either `ecc` or `freq_part`")
    }

    # use the names of the fields from the list
    object_names <- names(clust_object)

    max_n_part <- 0

    # creates a dataframe that contains, for each configuration
    # the number of different partitions with a given number of clusters
    for (i in seq_along(clust_object)) {
        partition_object <- clust_object[[i]]

        unique_parts_temp <- melt_named_list(lapply(partition_object, function(x) {
            length(x$partitions)
        }))
        colnames(unique_parts_temp) <- c("n.partitions", "n.clusters")

        unique_parts_temp[["configuration"]] <- rep(object_names[i], nrow(unique_parts_temp))

        unique_parts_temp[["first.occ"]] <- as.numeric(lapply(partition_object, function(x) {
            max(sapply(x$partitions, function(y) {
                y$freq
            }))
        }))
        unique_parts_temp[["total.occ"]] <- as.numeric(lapply(partition_object, function(x) {
            sum(sapply(x$partitions, function(y) {
                y$freq
            }))
        }))
        unique_parts_temp[["freq_part"]] <- unique_parts_temp$first.occ / unique_parts_temp$total.occ
        unique_parts_temp[["ecc"]] <- sapply(partition_object, function(x) {
            summary_function(x$ecc)
        })
        overall_total_occ <- sum(unique_parts_temp$total.occ)
        unique_parts_temp[["frequency_k"]] <- unique_parts_temp$total.occ / overall_total_occ

        max_n_part <- max(c(max(
            unique_parts_temp$n.partitions
        ), max_n_part))

        if (i == 1) {
            unique_parts <- unique_parts_temp
        } else {
            unique_parts <- rbind(unique_parts, unique_parts_temp)
        }
    }

    unique_parts$configuration <- factor(unique_parts$configuration)
    unique_parts$n.clusters <- factor(unique_parts$n.clusters,
        levels = sort_numeric_labels(unique(
            unique_parts$n.clusters
        ))
    )

    main_plot <- ggplot2::ggplot(
        unique_parts,
        ggplot2::aes(
            x = .data$n.clusters,
            y = .data$n.partitions,
            shape = .data$configuration,
            size = .data$frequency_k,
            fill = .data[[colour_information]],
            group = .data$configuration
        )
    ) +
        ggplot2::scale_y_continuous(breaks = seq(
            from = 0,
            to = max_n_part,
            by = y_step
        )) +
        ggplot2::scale_size_continuous(range = pt_size_range, guide = "legend") +
        ggplot2::geom_hline(
            yintercept = seq(from = 0, to = max_n_part, by = y_step),
            linetype = "dashed",
            color = "#C3C3d3"
        ) +
        ggplot2::geom_vline(
            xintercept = unique(unique_parts$n.clusters),
            linetype = "dashed",
            color = "#c3c3c3d3"
        ) +
        ggplot2::geom_point(position = ggplot2::position_dodge(dodge_width)) +
        ggplot2::theme_classic() +
        ggplot2::scale_shape_manual(
            name = "Clustering method",
            values = method_shapes(nlevels(unique_parts$configuration)),
            guide = "legend"
        ) +
        ggplot2::scale_fill_viridis_c(
            name = ifelse(colour_information == "ecc",
                "ECC",
                "partition\nfrequency"
            ),
            guide = "colorbar"
        ) +
        ggplot2::theme_classic() +
        ggplot2::xlab("k") +
        ggplot2::ylab("# partitions") +
        ggplot2::guides(
            shape = ggplot2::guide_legend(override.aes = list(size = max(pt_size_range)))
        )

    return(main_plot)
}

#' @description Given a data frame that has a partitioning on each column, this
#' function determines the unique number of clusters. Based on the maximum
#' number of clusters, the lower k values will be remapped on the y axis such
#' that they are equally spaced.
#' @noRd
clust_hierplot_get_y_mapping <- function(df) {
    cl_names <- colnames(df)
    y_mapping <- list()
    n_max_cl <- 0

    for (i in cl_names) {
        if (is.factor(df[, i])) {
            unique_cl <- levels(df[, i])
        } else {
            unique_cl <- stringr::str_sort(unique(df[, i]), numeric = TRUE)
        }
        y_mapping[[i]] <- lapply(unique_cl, I)
        names(y_mapping[[i]]) <- unique_cl

        n_max_cl <- max(n_max_cl, length(unique_cl))
    }

    for (i in cl_names) {
        y_fact <- n_max_cl / length(y_mapping[[i]])
        for (j in seq_along(y_mapping[[i]])) {
            y_mapping[[i]][[j]] <- y_fact * j - y_fact / 2
        }
    }

    return(y_mapping)
}

#' @description Given a data frame that has a partitioning on each column, this
#' function creates a data frame describing each node. A node is defined as
#' a cluster in a partition. The data frame will contain the information about
#' the cluster name and the partition name it belongs to, as well the average
#' ECC score of the cluster and its size.
#' @noRd
clust_hierplot_create_node_df <- function(df, consistency_list, y_mapping) {
    nodes_df <- NA
    for (i in seq(from = 1, to = length(y_mapping))) {
        cl <- df[, i]
        unique_cl <- names(y_mapping[[names(y_mapping)[i]]])

        for (cl_name in unique_cl) {
            temp_df <- data.frame(
                part_name = names(y_mapping)[i],
                clust_name = cl_name,
                ecc = mean(consistency_list[[names(y_mapping)[i]]][cl == cl_name]),
                cluster_size = sum(cl == cl_name),
                actual_y = y_mapping[[names(y_mapping)[i]]][[cl_name]]
            )

            if (!is.data.frame(nodes_df) && is.na(nodes_df)) {
                nodes_df <- temp_df
            } else {
                nodes_df <- rbind(nodes_df, temp_df)
            }
        }
    }
    nodes_df$part_name <- factor(nodes_df$part_name, levels = names(y_mapping))
    nodes_df$clust_name <- as.character(nodes_df$clust_name)

    return(nodes_df)
}

#' @description Given a data frame that has a partitioning on each column, this
#' function creates a data frame describing the edges between the nodes. An edge
#' defines the relationship between two clusters from two different partitions.
#' The data frame will contain information about the cluster names, the
#' partition names, the number of shared points and the average ECS score.
#' @noRd
clust_hierplot_create_edge_df <- function(df, y_mapping) {
    if (length(y_mapping) < 2L) {
        return(data.frame(
            part_name_from = factor(character(0), levels = names(y_mapping)),
            part_name_to = factor(character(0), levels = names(y_mapping)),
            clust_name_from = numeric(0),
            clust_name_to = numeric(0),
            ecs = numeric(0),
            intersect_size = numeric(0)
        ))
    }

    edge_chunks <- list()
    edge_idx <- 0L
    for (i in seq_len(length(y_mapping) - 1L)) {
        cl1 <- df[, i]
        cl2 <- df[, i + 1]

        ctg_table <- table(cl1, cl2)
        cl_sizes1 <- rowSums(ctg_table)
        cl_sizes2 <- colSums(ctg_table)

        for (j in rownames(ctg_table)) {
            for (k in colnames(ctg_table)) {
                if (ctg_table[j, k] == 0) {
                    next
                }
                ecs_val <- ctg_table[j, k] / max(cl_sizes1[j], cl_sizes2[k])

                edge_idx <- edge_idx + 1L
                edge_chunks[[edge_idx]] <- data.frame(
                    part_name_from = names(y_mapping)[i],
                    part_name_to = names(y_mapping)[i + 1],
                    clust_name_from = y_mapping[[names(y_mapping)[i]]][[j]],
                    clust_name_to = y_mapping[[names(y_mapping)[i + 1]]][[k]],
                    ecs = ecs_val,
                    intersect_size = ctg_table[j, k]
                )
            }
        }
    }
    if (edge_idx == 0L) {
        return(data.frame(
            part_name_from = factor(character(0), levels = names(y_mapping)),
            part_name_to = factor(character(0), levels = names(y_mapping)),
            clust_name_from = numeric(0),
            clust_name_to = numeric(0),
            ecs = numeric(0),
            intersect_size = numeric(0)
        ))
    }
    edges_df <- do.call(rbind, edge_chunks)
    edges_df$part_name_from <- factor(edges_df$part_name_from, levels = names(y_mapping))
    edges_df$part_name_to <- factor(edges_df$part_name_to, levels = names(y_mapping))

    return(edges_df %>% dplyr::arrange(.data$intersect_size))
}

#' @description Give a data frame that has a partitioning on each column, this
#' function generates the list with the node and edge data frames. The edge
#' data frame is trimmed based on the `edge_threshold` parameter, which removes
#' the edges with the intersection size below the quantile threshold.
#' @noRd
clust_hierplot_create_dfs <- function(df, consistency_list, edge_threshold = 0.3) {
    y_mapping <- clust_hierplot_get_y_mapping(df)
    node_df <- clust_hierplot_create_node_df(df, consistency_list, y_mapping)
    edge_df <- clust_hierplot_create_edge_df(df, y_mapping)
    if (nrow(edge_df) > 0L) {
        quantile_thresh <- stats::quantile(edge_df$intersect_size, edge_threshold)
        edge_df <- edge_df %>% dplyr::filter(.data$intersect_size >= quantile_thresh)
    }
    return(list(
        node_df,
        edge_df
    ))
}

#' clusters - Default Case
#' @description The default case for the `plot_clust_hierarchical` function. It
#' creates the built based on a clustering data frame and a consistency list.
#' The data frame should have a partition on each column and the number of
#' clusters should be ordered. The consistency list should contain the ECC
#' distribution vector for each partition.
#'
#' @note All partitions should have the same number of cells.
#' @noRd
plot_clust_hierarchical_default <- function(clustering_df,
                                            consistency_list,
                                            edge_threshold = 0.3,
                                            range_point_size = c(1, 6),
                                            range_edge_width = c(0.01, 3),
                                            edge_palette_name = "RColorBrewer::Greys",
                                            edge_palette_inverse = FALSE,
                                            node_palette_name = "viridis::rocket",
                                            node_palette_inverse = TRUE) {
    node_edge_list <- clust_hierplot_create_dfs(clustering_df, consistency_list, edge_threshold)
    edge_pal_colours <- get_colour_vector_from_palette(edge_palette_name, edge_palette_inverse, "RColorBrewer::Greys")
    node_pal_colours <- get_colour_vector_from_palette(node_palette_name, node_palette_inverse, "viridis::viridis")
    
    gplot_obj <- ggplot2::ggplot() +
        ggplot2::geom_segment(data = node_edge_list[[2]], ggplot2::aes(x = .data$part_name_from, y = .data$clust_name_from, xend = .data$part_name_to, yend = .data$clust_name_to, colour = .data$ecs, linewidth = .data$intersect_size), show.legend = TRUE) +
        ggplot2::scale_colour_gradientn(colours = edge_pal_colours, name = "ECS") +
        ggplot2::scale_linewidth_continuous(range = range_edge_width, name = "Intersection size") +
        ggnewscale::new_scale("colour") +
        ggplot2::geom_point(data = node_edge_list[[1]], ggplot2::aes(x = .data$part_name, y = .data$actual_y, colour = .data$ecc, size = .data$cluster_size), show.legend = TRUE) +
        ggplot2::scale_colour_gradientn(colours = node_pal_colours, name = "ECC") +
        ggplot2::scale_size_continuous(range = range_point_size, name = "Cluster size") +
        ggplot2::scale_y_continuous(breaks = NULL) +
        ggplot2::theme_classic() +
        ggplot2::xlab("k") +
        ggplot2::theme(
            axis.text.y = ggplot2::element_blank(),
            axis.ticks.y = ggplot2::element_blank(),
            axis.title.y = ggplot2::element_blank(),
            panel.grid.major.y = ggplot2::element_blank()
        )

    return(gplot_obj)
}

#' @title Hierarchical relationship between partitions with different number of
#' clusters
#'
#' @description After assessing the stability of the clustering step, the user
#' can visualise the relationship between the partitions as the number of
#' clusters changes. The aim is to understand the hierarchical relationship
#' between super and sub celltypes. The function will create a plot that will
#' represent the clusters of each partition as nodes. The colours of the nodes
#' will indicate the stability of the cluster. The size is proportional to the
#' number of cells in the cluster. The edges will represent the relationship
#' between the clusters of two partitions. The colour of the edges will indicate
#' the stability of the relationship between the clusters. The thickness of the
#' edges will indicate the number of cells that are shared between the two
#' clusters.
#'
#' @param clustering_assessment An object returned by the
#' `assess_clustering_stability` method.
#' @param clustering_method A string that specifies the clustering method.
#' Should be one of the following: 'Louvain', 'Louvain.refined', 'SLM', 'Leiden',
#' 'Leiden_matrix', 'Leidenbase', or 'Leiden_igraph'.
#' If `NULL`, the first clustering method will be used. Defaults to `NULL`.
#' @param k A vector of integers that specifies the number of clusters. If
#' `NULL`, all available values will be used. Defaults to `NULL`.
#' @param edge_threshold A numeric value that specifies the quantile threshold
#' for the edges. The edges with the intersection size below the quantile
#' threshold will be removed. Defaults to `0.3`.
#' @param range_point_size A numeric vector of length 2 that specifies the
#' minimum and the maximum size of the nodes. Defaults to `c(1, 6)`.
#' @param range_edge_width A numeric vector of length 2 that specifies the
#' minimum and the maximum width of the edges. Defaults to `c(0.01, 3)`.
#' @param edge_palette_name A string that specifies the name of the palette
#' that will be used for the edges. Defaults to `"RColorBrewer::Greys"`.
#' @param edge_palette_inverse A boolean value that specifies whether the
#' palette should be inverted. Defaults to `FALSE`.
#' @param node_palette_name A string that specifies the name of the palette
#' that will be used for the nodes. Defaults to `"viridis::rocket"`.
#' @param node_palette_inverse A boolean value that specifies whether the
#' palette should be inverted. Defaults to `TRUE`.
#'
#' @note The names of the colour palettes should follow the format defined in
#' the `paletteer` package.
#'
#' @return A ggplot object following the details from description.
#'
#' @export
#' @examples
#' set.seed(2024)
#' # create an artificial PCA embedding
#' pca_embedding <- matrix(runif(100 * 30), nrow = 100)
#' rownames(pca_embedding) <- paste0("cell_", seq_len(nrow(pca_embedding)))
#' colnames(pca_embedding) <- paste0("PC_", 1:30)
#'
#'
#' adj_matrix <- getNNmatrix(
#'     RANN::nn2(pca_embedding, k = 10)$nn.idx,
#'     10,
#'     0,
#'     -1
#' )$nn
#' rownames(adj_matrix) <- paste0("cell_", seq_len(nrow(adj_matrix)))
#' colnames(adj_matrix) <- paste0("cell_", seq_len(ncol(adj_matrix)))
#'
#' # alternatively, the adj_matrix can be calculated
#' # using the `Seurat::FindNeighbors` function.
#'
#' clust_diff_obj <- assess_clustering_stability(
#'     graph_adjacency_matrix = adj_matrix,
#'     resolution = c(0.5, 1),
#'     n_repetitions = 10,
#'     clustering_algorithm = 1:2,
#'     verbose = TRUE
#' )
#' plot_clust_hierarchical(clust_diff_obj)
plot_clust_hierarchical <- function(clustering_assessment,
                                    clustering_method = NULL,
                                    k = NULL,
                                    edge_threshold = 0.3,
                                    range_point_size = c(1, 6),
                                    range_edge_width = c(0.01, 3),
                                    edge_palette_name = "RColorBrewer::Greys",
                                    edge_palette_inverse = FALSE,
                                    node_palette_name = "viridis::rocket",
                                    node_palette_inverse = TRUE) {
    clustering_assessment <- clustering_assessment$split_by_k
    cl_methods <- names(clustering_assessment)
    if (is.null(clustering_method) || !(clustering_method %in% cl_methods)) {
        clustering_method <- cl_methods[1]
    }
    clustering_assessment <- clustering_assessment[[clustering_method]]
    available_k <- names(clustering_assessment)
    if (is.null(k)) {
        k <- available_k
    } else {
        k <- intersect(k, available_k)
        if (length(k) == 0) {
            k <- available_k
        }
    }
    clustering_assessment <- clustering_assessment[k]
    ecc_list <- lapply(k, function(x) clustering_assessment[[x]]$ecc)
    names(ecc_list) <- k
    clustering_assessment <- data.frame(lapply(k, function(x) clustering_assessment[[x]]$partitions[[1]]$mb))
    colnames(clustering_assessment) <- k

    plot_clust_hierarchical_default(
        clustering_df = clustering_assessment,
        consistency_list = ecc_list,
        edge_threshold = edge_threshold,
        range_point_size = range_point_size,
        range_edge_width = range_edge_width,
        edge_palette_name = edge_palette_name,
        edge_palette_inverse = edge_palette_inverse,
        node_palette_name = node_palette_name,
        node_palette_inverse = node_palette_inverse
    )
}
