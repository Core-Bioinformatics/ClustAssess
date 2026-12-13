# TODO close the socket connections in case of interruptions
# TODO use the marker JSI as indicator for stabiliity instead of / together with the ECC

#' Assess the stability for configurations of feature types and sizes
#'
#' @description Evaluate the stability of clusterings obtained
#' based on incremental subsets of a given feature set.
#'
#' @param data_matrix A data matrix having the features on the rows
#' and the observations on the columns.
#' @param feature_set A set of feature names that can be found on the rownames
#' of the data matrix.
#' @param steps Numeric vector containing the subset sizes. Values below one or
#' above the feature-set size, including infinities, use all features. Remaining
#' values are truncated to integers; counts are sorted and deduplicated. Missing
#' values (`NA` and `NaN`) are omitted.
#' @param feature_type A name associated to the feature_set.
#' @param resolution A vector containing the resolution values used for
#' clustering.
#' @param n_repetitions The number of repetitions of applying the pipeline with
#' different seeds; ignored if seed_sequence is provided by the user. Defaults
#' to `100`.
#' @param seed_sequence A custom seed sequence; if the value is NULL, the
#' sequence will be built starting from 1 with a step of 100. Defaults to
#' `NULL`.
#' @param graph_reduction_type The graph reduction type, denoting if the graph
#' should be built on either the PCA or the UMAP embedding. Defaults to `PCA`.
#' @param ecs_thresh The ECS threshold used for merging similar clusterings. We
#' recommend using the 1 value. Defaults to `1`.
#' @param matrix_processing A function that will be used to process the data
#' matrix
#' by using a dimensionality reduction technique. The function should have
#' one parameter, the data matrix, and should return an embedding describing the
#' reduced space. By default, the function will use the precise PCA method with
#' `prcomp`. The processor receives a cells-by-features matrix, including for a
#' single feature. If `RhpcBLASctl` is installed, the default temporarily uses
#' the registered worker count for BLAS threads and sets it to one afterward;
#' otherwise it leaves the caller's BLAS settings unchanged.
#' @param umap_arguments A list containing the arguments that will be passed
#' to the UMAP function. Refer to the `uwot::umap` function for more details.
#' @param prune_value Argument indicating whether to prune the SNN graph. If the
#' value is 0, the graph won't be pruned. If the value is between 0 and 1, the
#' edges with weight under the pruning value will be removed. If the value is
#' -1, the highest pruning value will be calculated automatically and used.
#' @param clustering_algorithm An index indicating which community detection
#' algorithm will be used: Louvain (1), Louvain refined (2), SLM (3),
#' Leiden with the `leiden` package (4, or 5 for a dense matrix, deprecated),
#' Leiden with the `leidenbase` package (6), or native C Leiden with
#' `igraph::cluster_leiden()` (7). More details can be found in Seurat's
#' `FindClusters` function.
#' @param clustering_arguments A list containing the arguments that will be
#' passed to the community detection algorithm, such as the number of iterations
#' and the number of starts. Refer to the Seurat's `FindClusters` function
#' for more details.
#' @param verbose A boolean indicating if the intermediate progress will
#' be printed or not.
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
#'
#' @return A list having one field associated with a step value. Each step
#' contains a list with three fields:
#'
#' * ecc - the EC-Consistency of the partitions obtained on all repetitions
#' * embedding - one UMAP embedding generated on the feature subset
#' * most_frequent_partition - the most common partition obtained across
#' repetitions
#'
#' @note The algorithm assumes that the feature_set is already sorted when
#' performing the subsetting based on the steps values. For example, if the
#' user wants to analyze highly variable feature set, they should provide them
#' sorted by their variability.
#'
#'
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial expression matrix
#' expr_matrix <- matrix(
#'     c(runif(100 * 10), runif(100 * 10, min = 3, max = 4)),
#'     nrow = 200, byrow = TRUE
#' )
#' rownames(expr_matrix) <- as.character(1:200)
#' colnames(expr_matrix) <- paste("feature", 1:10)
#'
#' feature_stability_result <- assess_feature_stability(
#'     data_matrix = t(expr_matrix),
#'     feature_set = colnames(expr_matrix),
#'     steps = 5,
#'     feature_type = "feature_name",
#'     resolution = c(0.1, 0.5, 1),
#'     n_repetitions = 10,
#'     umap_arguments = list(
#'         # the following parameters are used by the umap function
#'         # and are not mandatory
#'         n_neighbors = 3,
#'         approx_pow = TRUE,
#'         n_epochs = 0,
#'         init = "random",
#'         min_dist = 0.3
#'     ),
#'     clustering_algorithm = 1
#' )
#' plot_feature_overall_stability_boxplot(feature_stability_result)
assess_feature_stability <- function(data_matrix,
                                     feature_set,
                                     steps,
                                     feature_type,
                                     resolution,
                                     n_repetitions = 100,
                                     seed_sequence = NULL,
                                     graph_reduction_type = "PCA",
                                     ecs_thresh = 1,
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
                                     clustering_algorithm = 1,
                                     clustering_arguments = list(),
                                     verbose = FALSE,
                                     compute_umap_embeddings = TRUE) {
    # TODO create a function that does checks of the parameters
    # NOTE irbla using all cores; fix with RhpcBLASctl::blas_set_num_threads(1)? seems to be fixed, keep under observation
    # check parameters
    if (!is.matrix(data_matrix) && !inherits(data_matrix, "Matrix")) {
        stop("the data matrix parameter should be a matrix")
    }

    # transpose the matrix to have observations on rows and features on columns
    if (inherits(data_matrix, "Matrix")) {
        data_matrix <- Matrix::t(data_matrix)
    } else {
        data_matrix <- t(data_matrix)
    }
    ncells <- nrow(data_matrix)

    if (!is.character(feature_set)) {
        stop("feature_set parameter should be a vector of strings")
    }

    if (!all(feature_set %in% colnames(data_matrix))) {
        stop("all features from the feature_set should be found in the data_matrix")
    }

    steps <- normalize_feature_steps(steps, length(feature_set))

    if (!is.character(feature_type)) {
        stop("feature_type parameter should be a string")
    }

    if (!is.numeric(resolution) || length(resolution) == 0L || any(!is.finite(resolution))) {
        stop("resolution parameter should be a non-empty finite numeric vector")
    }
    resolution <- unique(resolution)
    res_labels <- format_unique_resolution_labels(resolution)

    if (!(graph_reduction_type %in% c("PCA", "UMAP"))) {
        stop("graph_reduction_type parameter should take one of these values: 'PCA' or 'UMAP'")
    }

    if (!is.logical(compute_umap_embeddings) ||
        length(compute_umap_embeddings) != 1 ||
        is.na(compute_umap_embeddings)) {
        stop("compute_umap_embeddings parameter should be a single boolean value")
    }

    if (!is.numeric(ecs_thresh)) {
        stop("ecs_thresh parameter should be numeric")
    }

    if (!is.numeric(clustering_algorithm) || length(clustering_algorithm) != 1L ||
        !is.finite(clustering_algorithm) || !(clustering_algorithm %in% 1:7)) {
        stop("algorithm should be a single number between 1 and 7")
    }

    if (is.null(rownames(data_matrix))) {
        warning("The provided matrix does not have row names. The cell names will be set to the row numbers of the matrix.")
        rownames(data_matrix) <- paste0("cell_", seq_len(nrow(data_matrix)))
    }

    ncores <- foreach::getDoParWorkers()

    partitions_list <- list()

    object_name <- feature_type
    steps_ecc_list <- list()
    steps_ecc_list[[object_name]] <- list()
    embedding_list <- list()
    embedding_list[[object_name]] <- list()
    pca_list <- list()
    pca_list[[object_name]] <- list()

    # create a seed sequence if it's not provided
    seed_sequence <- validate_seed_sequence(seed_sequence, n_repetitions)
    n_repetitions <- length(seed_sequence)

    umap_arguments <- process_umap_arguments(umap_arguments, ncells)

    if (verbose) {
        pb <- progress::progress_bar$new(
            format = glue::glue("{feature_type} - :featuresize [:bar] eta: :eta  total elapsed: :elapsed"),
            total = length(steps),
            show_after = 0,
            clear = FALSE,
            width = 80
        )
    }

    preflight_clustering_algorithms(clustering_algorithm)
    clustering_arguments <- process_clustering_arguments(clustering_arguments, clustering_algorithm)

    for (step in steps) {
        if (verbose) {
            pb$tick(0, tokens = list(featuresize = step))
        }
        used_features <- feature_set[1:step]
        step <- as.character(step)

        partitions_list[[step]] <- list()
        steps_ecc_list[[object_name]][[step]] <- list()

        embedding <- matrix_processing(data_matrix[, used_features, drop = FALSE])
        embedding <- align_embedding_to_cells(
            embedding,
            rownames(data_matrix),
            label = "matrix_processing() output"
        )

        if (is.null(colnames(embedding))) {
            colnames(embedding) <- paste0("PC_", seq_len(ncol(embedding)))
        }

        pca_list[[object_name]][[step]] <- embedding # nolint

        # build the SNN graph before if PCA
        if (graph_reduction_type == "PCA") {
            used_n_neigh <- min(20, ncells - 1)

            if (prune_value >= 0) {
                neigh_matrix <- getNNmatrix(
                    parallel_nn2_idx(embedding, used_n_neigh),
                    used_n_neigh,
                    0,
                    prune_value
                )$snn
            } else {
                neigh_matrix <- get_highest_prune_param(
                    nn_matrix = getNNmatrix(
                        parallel_nn2_idx(embedding, used_n_neigh),
                        used_n_neigh,
                        0,
                        -1
                    )$nn,
                    n_neigh = used_n_neigh
                )$adj_matrix
            }
            rownames(neigh_matrix) <- rownames(embedding)
            colnames(neigh_matrix) <- rownames(embedding)
        }

        # the variables needed in each PSOCK process
        clustering_functions <- prepare_clustering_functions_for_workers()
        needed_vars <- c(
            "graph_reduction_type",
            "umap_arguments",
            "clustering_functions",
            "clustering_arguments",
            "resolution",
            "res_labels",
            "prune_value",
            "ncells"
        )

        workers_have_native <- if (ncores > 1L) workers_have_native_clustassess() else TRUE
        use_parallel <- (ncores > 1L) && (graph_reduction_type == "PCA" || workers_have_native)
        if (ncores > 1L && graph_reduction_type == "UMAP" && !use_parallel) {
            message("Registered parallel workers do not have the ClustAssess native library loaded; falling back to sequential execution for UMAP feature stability.")
        }

        use_shared_obj <- use_parallel && is_package_installed("SharedObject")
        if (graph_reduction_type == "PCA") {
            needed_vars <- c(needed_vars, "shared_neigh_matrix")
            if (use_shared_obj) {
                shared_neigh_matrix <- SharedObject::share(neigh_matrix)
            } else {
                shared_neigh_matrix <- neigh_matrix
            }
        } else {
            umap_input_embedding <- as_umap_embedding_matrix(embedding)
            needed_vars <- c(needed_vars, "shared_embedding")
            if (use_shared_obj) {
                shared_embedding <- SharedObject::share(umap_input_embedding)
            } else {
                shared_embedding <- umap_input_embedding
            }
        }

        package_needed <- if (use_parallel && workers_have_native) {
            worker_packages_if_installed("ClustAssess")
        } else {
            character(0)
        }
        if (length(intersect(clustering_arguments$algorithm, 4:5)) > 0) {
            package_needed <- c(package_needed, "leiden")
        }

        all_vars <- ls()
        seed <- 0
        seed_chunk <- NULL
        par_op <- if (use_parallel) foreach::`%dopar%` else foreach::`%do%`

        # send the name of the umap arguments
        # The results come in seed order, whatever order the workers finish in.
        # In PCA mode with multiple workers, chunk contiguous seed ranges to reduce
        # foreach task scheduling and result-collection overhead while keeping seed order.
        partitions_list[[step]] <- tryCatch(
            if (graph_reduction_type == "PCA" && use_parallel && length(seed_sequence) > ncores) {
                n_chunks <- min(as.integer(ncores), length(seed_sequence))
                seed_chunks <- split(
                    seed_sequence,
                    sort(rep(seq_len(n_chunks), length.out = length(seed_sequence)))
                )
                chunked_results <- par_op(foreach::foreach(
                    seed_chunk = seed_chunks,
                    .inorder = TRUE,
                    .noexport = c(all_vars[!(all_vars %in% needed_vars)], "seed_chunks", "n_chunks", "par_op"),
                    .packages = package_needed
                ), {
                    lapply(seed_chunk, function(seed) {
                        cluster_results <- lapply(resolution, function(r) {
                            cl_res <- do.call(
                                clustering_functions,
                                c(
                                    list(
                                        object = shared_neigh_matrix,
                                        resolution = r,
                                        seed = seed
                                    ),
                                    clustering_arguments
                                )
                            )

                            list(
                                mb = cl_res,
                                freq = 1,
                                seed = seed
                            )
                        })

                        names(cluster_results) <- res_labels
                        cluster_results
                    })
                })
                unlist(chunked_results, recursive = FALSE, use.names = FALSE)
            } else {
                par_op(foreach::foreach(
                    seed = seed_sequence,
                    .inorder = TRUE,
                    .noexport = c(all_vars[!(all_vars %in% needed_vars)], "par_op"),
                    .export = c("run_optional_gc", "getNNmatrix", "get_highest_prune_param", "highest_prune_param_cpp"),
                    .packages = package_needed
                ), {
                    if (graph_reduction_type == "UMAP") {
                        row_names <- rownames(shared_embedding)
                        # calculate the umap embedding from the seed of the
                        # repetition, as graph stability does; a `seed` given in
                        # `umap_arguments` is replaced by that seed
                        set.seed(seed)
                        if ("seed" %in% names(umap_arguments)) {
                            umap_arguments$seed <- seed
                        }

                        ump_embedding <- do.call(
                            uwot::umap,
                            c(
                                list(X = shared_embedding),
                                umap_arguments
                            )
                        )
                        colnames(ump_embedding) <- paste0("UMAP_", seq_len(ncol(ump_embedding)))
                        rownames(ump_embedding) <- row_names
                        run_optional_gc()

                        # build the nn and snn graphs and apply graph clustering
                        used_n_neigh <- min(20, ncells - 1)
                        if (prune_value >= 0) {
                            umap_neigh_matrix <- getNNmatrix(
                                RANN::nn2(ump_embedding, k = used_n_neigh)$nn.idx,
                                used_n_neigh,
                                0,
                                prune_value
                            )$snn
                        } else {
                            umap_neigh_matrix <- get_highest_prune_param(
                                nn_matrix = getNNmatrix(
                                    RANN::nn2(ump_embedding, k = used_n_neigh)$nn.idx,
                                    used_n_neigh,
                                    0,
                                    -1
                                )$nn,
                                n_neigh = used_n_neigh
                            )$adj_matrix
                        }
                        rownames(umap_neigh_matrix) <- row_names
                        colnames(umap_neigh_matrix) <- row_names

                        # apply graph clustering to the snn graph
                        cluster_results <- lapply(resolution, function(r) {
                            cl_res <- do.call(
                                clustering_functions,
                                c(
                                    list(
                                        object = umap_neigh_matrix,
                                        resolution = r,
                                        seed = seed
                                    ),
                                    clustering_arguments
                                )
                            )

                            # return the clustering
                            list(
                                mb = cl_res,
                                freq = 1,
                                seed = seed
                            )
                        })

                        names(cluster_results) <- res_labels
                        return(cluster_results)
                    }

                    # apply graph clustering to the snn graph
                    cluster_results <- lapply(resolution, function(r) {
                        cl_res <- do.call(
                            clustering_functions,
                            c(
                                list(
                                    object = shared_neigh_matrix,
                                    resolution = r,
                                    seed = seed
                                ),
                                clustering_arguments
                            )
                        )

                        # return the clustering
                        list(
                            mb = cl_res,
                            freq = 1,
                            seed = seed
                        )
                    })

                    names(cluster_results) <- res_labels
                    cluster_results
                })
            },
        finally = {
            if (use_shared_obj) {
                if (graph_reduction_type == "PCA" && exists("shared_neigh_matrix", inherits = FALSE)) {
                    shared_neigh_matrix <- SharedObject::unshare(shared_neigh_matrix)
                } else if (graph_reduction_type != "PCA" && exists("shared_embedding", inherits = FALSE)) {
                    shared_embedding <- SharedObject::unshare(shared_embedding)
                }
            }
        })

        if (compute_umap_embeddings) {
            set.seed(42) # to match Seurat's default
            umap_embedding <- base::do.call(
                uwot::umap,
                c(
                    list(X = as_umap_embedding_matrix(embedding)),
                    umap_arguments
                )
            )

            colnames(umap_embedding) <- paste0("UMAP_", seq_len(ncol(umap_embedding)))
            rownames(umap_embedding) <- rownames(data_matrix)
            run_optional_gc()
            embedding_list[[object_name]][[step]] <- umap_embedding
        }

        # merge the identical partitions into the same object
        partitions_list[[step]] <- lapply(res_labels, function(r) {
            merge_partitions(
                lapply(partitions_list[[step]], function(x) {
                    x[[r]]
                }),
                ecs_thresh = ecs_thresh,
                order_logic = "freq" # TODO change to avg agreement
            )
        })

        names(partitions_list[[step]]) <- res_labels

        # update the returned object with a list containing the ecc,
        # the most frequent partition and the number of different partitions
        steps_ecc_list[[object_name]][[step]] <- lapply(res_labels, function(r) {
            list(
                ecc = partitions_list[[step]][[r]]$ecc,
                most_frequent_partition = partitions_list[[step]][[r]]$partitions[[1]],
                n_different_partitions = length(partitions_list[[step]][[r]]$partitions)
            )
        })

        names(steps_ecc_list[[object_name]][[step]]) <- res_labels

        if (verbose) {
            pb$tick(tokens = list(featuresize = step))
        }
    }

    steps <- as.character(steps)
    resolution <- res_labels

    incremental_ecs_list <- list()
    incremental_ecs_list[[object_name]] <- list()

    if (length(steps) > 1) {
        for (i in 2:length(steps)) {
            temp_list <- lapply(resolution, function(r) {
                element_sim_elscore(
                    steps_ecc_list[[object_name]][[steps[i - 1]]][[r]]$most_frequent_partition$mb,
                    steps_ecc_list[[object_name]][[steps[i]]][[r]]$most_frequent_partition$mb
                )
            })
            names(temp_list) <- resolution
            incremental_ecs_list[[object_name]][[paste(steps[i - 1], steps[i], sep = "-")]] <- temp_list
        }
    }

    list(
        by_steps = steps_ecc_list,
        incremental = incremental_ecs_list,
        embedding_list = embedding_list,
        pca_list = pca_list
    )
}

#' Per resolution Feature Stability Boxplot
#'
#' @description Display EC consistency for each feature set and for each step.
#' Above each boxplot there is a number representing
#' the step (or the size of the subset). The ECC values are extracted depdening
#' on the resolution value provided by the user.
#'
#' @param feature_object_list An object or a concatenation of objects returned
#' by the `assess_feature_stability` method
#' @param resolution The resolution value for which the ECC will be extracted.
#' @param violin_plot If TRUE, the function will return a violin plot instead
#' of a boxplot. Default is `FALSE`.
#' @param text_size The size of the labels above boxplots
#' @param boxplot_width Used for adjusting the width of the boxplots; the value
#' will be passed to the `width` argument of the `ggplot2::geom_boxplot` method.
#' @param dodge_width Used for adjusting the horizontal position of the boxplot;
#' the value will be passed to the `width` argument of the
#' `ggplot2::position_dodge` method.
#' @param return_df If TRUE, the function will return the ECS values as a
#' dataframe. Default is `FALSE`.
#'
#' @return A ggplot2 object.
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial expression matrix
#' expr_matrix <- matrix(
#'     c(runif(100 * 10), runif(100 * 10, min = 3, max = 4)),
#'     nrow = 200, byrow = TRUE
#' )
#' rownames(expr_matrix) <- as.character(1:200)
#' colnames(expr_matrix) <- paste("feature", 1:10)
#'
#' feature_stability_result <- assess_feature_stability(
#'     data_matrix = t(expr_matrix),
#'     feature_set = colnames(expr_matrix),
#'     steps = 5,
#'     feature_type = "feature_name",
#'     resolution = c(0.1, 0.5, 1),
#'     n_repetitions = 10,
#'     umap_arguments = list(
#'         # the following parameters are used by the umap function
#'         # and are not mandatory
#'         n_neighbors = 3,
#'         approx_pow = TRUE,
#'         n_epochs = 0,
#'         init = "random",
#'         min_dist = 0.3
#'     ),
#'     clustering_algorithm = 1
#' )
#' plot_feature_per_resolution_stability_boxplot(feature_stability_result, 0.5)
plot_feature_per_resolution_stability_boxplot <- function(feature_object_list,
                                                          resolution,
                                                          violin_plot = FALSE,
                                                          text_size = 4,
                                                          boxplot_width = 0.4,
                                                          dodge_width = 0.7,
                                                          return_df = FALSE) {
    resolution <- as.character(resolution)
    min_index <- -1 # number of steps that will be displayed on the plot
    feature_object_list <- feature_object_list$by_steps
    final_melt_df <- NULL

    # create a dataframe based on the object returned by `get_feature_stability`
    for (config_name in names(feature_object_list)) {
        list_ecc <- lapply(feature_object_list[[config_name]], function(x) {
            # NOTE as.numeric is necessary for the shiny app, which creates arrays, not numeric vectors
            as.numeric(x[[resolution]]$ecc)
        })

        melt_object <- melt_named_list(list_ecc)
        melt_object$L1 <- factor(
            melt_object$L1,
            levels = stringr::str_sort(unique(melt_object$L1), numeric = TRUE)
        )
        melt_object[["feature_set"]] <- rep(config_name, nrow(melt_object))

        temp_steps_df <- data.frame(
            step = levels(melt_object$L1),
            index = 1:nlevels(melt_object$L1),
            stringsAsFactors = FALSE
        )
        temp_steps_df$feature_set <- rep(config_name, nrow(temp_steps_df))

        levels(melt_object$L1) <- 1:nlevels(melt_object$L1)

        if (min_index == -1) {
            final_steps_df <- temp_steps_df
            final_melt_df <- melt_object

            min_index <- nrow(temp_steps_df)
        } else {
            if (nrow(temp_steps_df) < min_index) {
                min_index <- nrow(temp_steps_df)
            }

            final_steps_df <- rbind(final_steps_df, temp_steps_df)
            final_melt_df <- rbind(final_melt_df, melt_object)
        }
    }

    # given that the input object can have multiple configurations with different
    # number of steps, we will use only the first `min_index` steps
    final_melt_df$feature_set <- factor(final_melt_df$feature_set, levels = names(feature_object_list))
    final_steps_df$feature_set <- factor(final_steps_df$feature_set, levels = names(feature_object_list))

    names(final_melt_df) <- c("ecc", "step_index", "feature_set")

    if (return_df) {
        return(final_melt_df)
    }

    # generate the coordinates where the sizes of the steps will be displayed
    text_position <-
        stats::aggregate(ecc ~ step_index + feature_set, final_melt_df, max)
    text_position$ecc <- max(text_position$ecc) + (max(final_melt_df$ecc) - min(final_melt_df$ecc)) / 100

    geom_layer <- if (violin_plot) {
        ggplot2::geom_violin(
            position = ggplot2::position_dodge(width = dodge_width),
            width = boxplot_width
        )
    } else {
        ggplot2::geom_boxplot(
            position = ggplot2::position_dodge(width = dodge_width),
            width = boxplot_width,
            outlier.shape = NA
        )
    }
    # return the ggplot object
    ggplot2::ggplot(
        final_melt_df,
        ggplot2::aes(
            x = .data$step_index,
            y = .data$ecc,
            fill = .data$feature_set
        )
    ) +
        geom_layer +
        ggplot2::geom_text(
            data = text_position,
            ggplot2::aes(label = final_steps_df$step),
            position = ggplot2::position_dodge(width = dodge_width),
            size = text_size
        ) +
        ggplot2::theme_classic() +
        ggplot2::theme(axis.text.x = ggplot2::element_blank()) +
        ggplot2::xlab("# features") +
        ggplot2::ylab("EC consistency") +
        ggplot2::ggtitle(glue::glue("Stability for resolution = {resolution}"))
}

#' Overall Feature Stability Boxplot
#'
#' @description Display EC consistency for each feature set and for each step.
#' Above each boxplot there is a number representing
#' the step (or the size of the subset). The ECC values are extracted for each
#' resolution value and summarized using the `summary_function` parameter.
#'
#' @param feature_object_list An object or a concatenation of objects returned
#' by the `assess_feature_stability` method
#' @param summary_function The function that will be used to summarize the ECC
#' values. Defaults to `median`.
#' @param text_size The size of the labels above boxplots
#' @param boxplot_width Used for adjusting the width of the boxplots; the value
#' will be passed to the `width` argument of the `ggplot2::geom_boxplot` method.
#' @param dodge_width Used for adjusting the horizontal position of the boxplot;
#' the value will be passed to the `width` argument of the
#' `ggplot2::position_dodge` method.
#' @param return_df If TRUE, the function will return the ECS values as a
#' dataframe. Default is `FALSE`.
#'
#' @return A ggplot2 object.
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial expression matrix
#' expr_matrix <- matrix(
#'     c(runif(100 * 10), runif(100 * 10, min = 3, max = 4)),
#'     nrow = 200, byrow = TRUE
#' )
#' rownames(expr_matrix) <- as.character(1:200)
#' colnames(expr_matrix) <- paste("feature", 1:10)
#'
#' feature_stability_result <- assess_feature_stability(
#'     data_matrix = t(expr_matrix),
#'     feature_set = colnames(expr_matrix),
#'     steps = 5,
#'     feature_type = "feature_name",
#'     resolution = c(0.1, 0.5, 1),
#'     n_repetitions = 10,
#'     umap_arguments = list(
#'         # the following parameters are used by the umap function
#'         # and are not mandatory
#'         n_neighbors = 3,
#'         approx_pow = TRUE,
#'         n_epochs = 0,
#'         init = "random",
#'         min_dist = 0.3
#'     ),
#'     clustering_algorithm = 1
#' )
#' plot_feature_overall_stability_boxplot(feature_stability_result)
plot_feature_overall_stability_boxplot <- function(feature_object_list,
                                                   summary_function = stats::median,
                                                   text_size = 4,
                                                   boxplot_width = 0.4,
                                                   dodge_width = 0.7,
                                                   return_df = FALSE) {
    min_index <- -1 # number of steps that will be displayed on the plot
    feature_object_list <- feature_object_list$by_steps
    final_melt_df <- NULL

    # create a dataframe based on the object returned by `get_feature_stability`
    for (config_name in names(feature_object_list)) {
        melt_object <- melt_named_list(lapply(feature_object_list[[config_name]], function(by_step) {
            sapply(by_step, function(by_res) {
                summary_function(by_res$ecc)
            })
        }))
        melt_object$L1 <- factor(
            melt_object$L1,
            levels = stringr::str_sort(unique(melt_object$L1), numeric = TRUE)
        )
        melt_object[["feature_set"]] <- rep(config_name, nrow(melt_object))

        temp_steps_df <- data.frame(
            step = levels(melt_object$L1),
            index = 1:nlevels(melt_object$L1),
            stringsAsFactors = FALSE
        )
        temp_steps_df$feature_set <- rep(config_name, nrow(temp_steps_df))

        levels(melt_object$L1) <- 1:nlevels(melt_object$L1)

        if (min_index == -1) {
            final_steps_df <- temp_steps_df
            final_melt_df <- melt_object

            min_index <- nrow(temp_steps_df)
        } else {
            if (nrow(temp_steps_df) < min_index) {
                min_index <- nrow(temp_steps_df)
            }

            final_steps_df <- rbind(final_steps_df, temp_steps_df)
            final_melt_df <- rbind(final_melt_df, melt_object)
        }
    }

    # given that the input object can have multiple configurations with different
    # number of steps, we will use only the first `min_index` steps
    final_melt_df$feature_set <- factor(final_melt_df$feature_set, levels = names(feature_object_list))
    final_steps_df$feature_set <- factor(final_steps_df$feature_set, levels = names(feature_object_list))

    names(final_melt_df) <- c("ecc", "step_index", "feature_set")

    if (return_df) {
        return(final_melt_df)
    }

    # generate the coordinates where the sizes of the steps will be displayed
    text_position <-
        stats::aggregate(ecc ~ step_index + feature_set, final_melt_df, max)
    text_position$ecc <- max(text_position$ecc) + (max(final_melt_df$ecc) - min(final_melt_df$ecc)) / 100

    # return the ggplot object
    ggplot2::ggplot(
        final_melt_df,
        ggplot2::aes(
            x = .data$step_index,
            y = .data$ecc,
            fill = .data$feature_set
        )
    ) +
        ggplot2::geom_boxplot(
            position = ggplot2::position_dodge(width = dodge_width),
            width = boxplot_width,
            outlier.shape = NA
        ) +
        ggplot2::geom_text(
            data = text_position,
            ggplot2::aes(label = final_steps_df$step),
            position = ggplot2::position_dodge(width = dodge_width),
            size = text_size
        ) +
        ggplot2::theme_classic() +
        ggplot2::theme(axis.text.x = ggplot2::element_blank()) +
        ggplot2::xlab("# features") +
        ggplot2::ylab("EC consistency") +
        ggplot2::ggtitle("Overall stability")
}

#' Feature Stability - Cluster Membership Facet Plot
#'
#' @description Display a facet of plots where each subpanel is associated with
#' a feature set and illustrates the distribution of the most frequent partition
#' over the UMAP embedding.
#'
#' @param feature_object_list An object or a concatenation of objects returned
#' by the `assess_feature_stability` method
#' @param resolution The resolution value for which the ECS will be extracted.
#' @param text_size The size of the cluster label
#' @param n_facet_cols The number of facet's columns.
#' @param point_size The size of the points displayed on the plot.
#'
#' @return A ggplot2 object.
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial expression matrix
#' expr_matrix <- matrix(
#'     c(runif(100 * 10), runif(50 * 10, min = 3, max = 4)),
#'     nrow = 150, byrow = TRUE
#' )
#' rownames(expr_matrix) <- as.character(1:150)
#' colnames(expr_matrix) <- paste("feature", 1:10)
#'
#' feature_stability_result <- assess_feature_stability(
#'     data_matrix = t(expr_matrix),
#'     feature_set = colnames(expr_matrix),
#'     steps = 5,
#'     feature_type = "feature_name",
#'     resolution = c(0.1, 0.5, 1),
#'     n_repetitions = 10,
#'     clustering_algorithm = 1
#' )
#' plot_feature_stability_mb_facet(
#'     feature_stability_result,
#'     0.5,
#'     point_size = 2
#' )
plot_feature_stability_mb_facet <- function(feature_object_list,
                                            resolution,
                                            text_size = 5,
                                            n_facet_cols = 3,
                                            point_size = 0.3) {
    resolution <- as.character(resolution)
    if (!is.numeric(text_size) || length(text_size) > 1) {
        stop("text_size parameter should be numeric")
    }

    first_temp <- TRUE
    umap_object_list <- feature_object_list$embedding_list
    feature_object_list <- feature_object_list$by_steps

    for (config_name in names(feature_object_list)) {
        for (steps in names(feature_object_list[[config_name]])) {
            temp_df <- data.frame(
                x = umap_object_list[[config_name]][[steps]][, 1],
                y = umap_object_list[[config_name]][[steps]][, 2],
                mb = feature_object_list[[config_name]][[steps]][[resolution]]$most_frequent_partition$mb
            )

            temp_df[["config_name"]] <- rep(config_name, nrow(temp_df))
            temp_df[["steps"]] <- rep(steps, nrow(temp_df))

            if (first_temp) {
                first_temp <- FALSE
                final_df <- temp_df
            } else {
                final_df <- rbind(final_df, temp_df)
            }
        }
    }

    final_df$steps <- factor(final_df$steps, levels = sort_numeric_labels(unique(final_df$steps)))
    final_df$mb <- factor(final_df$mb)
    text.labs <- final_df %>%
        dplyr::group_by(.data$config_name, .data$steps, .data$mb) %>%
        dplyr::summarise(
            mean_x = stats::median(.data$x),
            mean_y = stats::median(.data$y)
        )

    ggplot2::ggplot(
        final_df,
        ggplot2::aes(
            x = .data$x,
            y = .data$y,
            color = .data$mb
        )
    ) +
        ggplot2::geom_point(size = point_size) +
        ggplot2::theme_classic() +
        ggplot2::geom_text(
            data = text.labs,
            ggplot2::aes(
                x = .data$mean_x,
                y = .data$mean_y,
                label = .data$mb
            ),
            size = text_size,
            color = "black"
        ) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            legend.position = "none",
            panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank()
        ) +
        ggplot2::labs(x = "UMAP_1", y = "UMAP_2") +
        ggplot2::facet_wrap(~ config_name + steps, ncol = n_facet_cols)
}

#' Feature Stability - EC Consistency Facet Plot
#'
#' @description Display a facet of plots where each subpanel is associated with
#' a feature set and illustrates the distribution of the EC consistency score
#' over the UMAP embedding.
#'
#' @param feature_object_list An object or a concatenation of objects returned
#' by the `assess_feature_stability` method
#' @param resolution The resolution value for which the ECS will be extracted.
#' @param n_facet_cols The number of facet's columns.
#' @param point_size The size of the points displayed on the plot.
#'
#' @return A ggplot2 object
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial expression matrix
#' expr_matrix <- matrix(
#'     c(runif(100 * 10), runif(50 * 10, min = 3, max = 4)),
#'     nrow = 150, byrow = TRUE
#' )
#' rownames(expr_matrix) <- as.character(1:150)
#' colnames(expr_matrix) <- paste("feature", 1:10)
#'
#' feature_stability_result <- assess_feature_stability(
#'     data_matrix = t(expr_matrix),
#'     feature_set = colnames(expr_matrix),
#'     steps = 5,
#'     feature_type = "feature_name",
#'     resolution = c(0.1, 0.5, 1),
#'     n_repetitions = 10,
#'     clustering_algorithm = 1
#' )
#' plot_feature_stability_ecs_facet(
#'     feature_stability_result,
#'     0.5,
#'     point_size = 2
#' )
plot_feature_stability_ecs_facet <- function(feature_object_list,
                                             resolution,
                                             n_facet_cols = 3,
                                             point_size = 0.3) {
    resolution <- as.character(resolution)
    first_temp <- TRUE
    umap_object_list <- feature_object_list$embedding_list
    feature_object_list <- feature_object_list$by_steps

    for (config_name in names(feature_object_list)) {
        for (steps in names(feature_object_list[[config_name]])) {
            temp_df <- data.frame(
                x = umap_object_list[[config_name]][[steps]][, 1],
                y = umap_object_list[[config_name]][[steps]][, 2],
                ecc = feature_object_list[[config_name]][[steps]][[resolution]]$ecc
            )

            temp_df[["config_name"]] <- rep(config_name, nrow(temp_df))
            temp_df[["steps"]] <- rep(steps, nrow(temp_df))

            if (first_temp) {
                first_temp <- FALSE
                final_df <- temp_df
            } else {
                final_df <- rbind(final_df, temp_df)
            }
        }
    }

    final_df$steps <- factor(final_df$steps, levels = sort_numeric_labels(unique(final_df$steps)))

    ggplot2::ggplot(
        final_df,
        ggplot2::aes(
            x = .data$x,
            y = .data$y,
            color = .data$ecc
        )
    ) +
        ggplot2::geom_point(size = point_size) +
        ggplot2::theme_bw() +
        ggplot2::theme(
            panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank()
        ) +
        ggplot2::scale_color_viridis_c() +
        ggplot2::labs(
            color = "ECC",
            x = "UMAP_1",
            y = "UMAP_2"
        ) +
        ggplot2::facet_wrap(~ config_name + steps, ncol = n_facet_cols)
}

#' Per resolution - Feature Stability Incremental Boxplot
#'
#' @description Perform an incremental ECS between two consecutive feature
#' steps. The ECS values are extracted only for a specified resolution value.
#'
#'
#' @param feature_object_list An object or a concatenation of objects returned
#' by the `assess_feature_stability` method.
#' @param resolution The resolution value for which the ECS will be extracted.
#' @param dodge_width Used for adjusting the horizontal position of the boxplot;
#' the value will be passed to the `width` argument of the
#' `ggplot2::position_dodge` method.
#' @param text_size The size of the labels above boxplots.
#' @param boxplot_width Used for adjusting the width of the boxplots; the value
#' will be passed to the `width` argument of the `ggplot2::geom_boxplot` method.
#' @param return_df If TRUE, the function will return the ECS values as a
#' dataframe. Default is `FALSE`.
#'
#' @return A ggplot2 object with ECS distribution will be displayed as a
#' boxplot. Above each boxplot there will be a pair of numbers representing the
#' two steps that are compared.
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial expression matrix
#' expr_matrix <- matrix(
#'     c(runif(50 * 10), runif(50 * 10, min = 3, max = 4)),
#'     nrow = 100, byrow = TRUE
#' )
#' rownames(expr_matrix) <- as.character(1:100)
#' colnames(expr_matrix) <- paste("feature", 1:10)
#'
#' feature_stability_result <- assess_feature_stability(
#'     data_matrix = t(expr_matrix),
#'     feature_set = colnames(expr_matrix),
#'     steps = c(5, 10),
#'     feature_type = "feature_name",
#'     resolution = c(0.1, 0.5),
#'     n_repetitions = 3,
#'     umap_arguments = list(
#'         # the following parameters are used by the umap function
#'         # and are not mandatory
#'         n_neighbors = 3,
#'         approx_pow = TRUE,
#'         n_epochs = 0,
#'         init = "random",
#'         min_dist = 0.3
#'     ),
#'     clustering_algorithm = 1
#' )
#' plot_feature_per_resolution_stability_incremental(feature_stability_result, 0.1)
plot_feature_per_resolution_stability_incremental <- function(feature_object_list,
                                                              resolution,
                                                              dodge_width = 0.7,
                                                              text_size = 4,
                                                              boxplot_width = 0.4,
                                                              return_df = FALSE) {
    resolution <- as.character(resolution)
    if (!is.numeric(dodge_width) || length(dodge_width) > 1) {
        stop("dodge_width parameter should be numeric")
    }

    min_index <- -1
    feature_object_list <- feature_object_list$incremental
    first_df <- TRUE
    ecs_df <- NULL

    for (config_name in names(feature_object_list)) {
        n_pairs <- length(feature_object_list[[config_name]])
        pairs.names <- names(feature_object_list[[config_name]])
        first_from_pair <- sapply(pairs.names, function(x) {
            strsplit(x, "-")[[1]][1]
        })
        second_from_pair <- sapply(pairs.names, function(x) {
            strsplit(x, "-")[[1]][2]
        })

        # treat the case with only one step
        index <- 0
        for (i in stringr::str_order(first_from_pair, numeric = TRUE)) {
            index <- index + 1
            first_n_steps <- first_from_pair[i]
            second_n_steps <- second_from_pair[i]

            temp_df <- data.frame(
                ecs = feature_object_list[[config_name]][[i]][[resolution]],
                index = index,
                feature_set = config_name
            )

            if (first_df) {
                first_df <- FALSE

                steps_df <- data.frame(
                    step = paste(
                        first_n_steps,
                        second_n_steps,
                        sep = "-\n"
                    ),
                    index = index,
                    feature_set = config_name,
                    stringsAsFactors = FALSE
                )

                ecs_df <- temp_df
            } else {
                ecs_df <- rbind(ecs_df, temp_df)

                steps_df <- rbind(steps_df, c(
                    paste(
                        first_n_steps,
                        second_n_steps,
                        sep = "-\n"
                    ),
                    index,
                    config_name
                ))
            }
        }

        if (min_index == -1 || n_pairs < min_index) {
            min_index <- n_pairs
        }
    }

    if (is.null(ecs_df)) {
        return(ggplot2::ggplot() +
            ggplot2::theme_void())
    }

    ecs_df <- ecs_df %>% dplyr::filter(as.numeric(.data$index) <= min_index)
    steps_df <- steps_df %>% dplyr::filter(as.numeric(.data$index) <= min_index)

    ecs_df$feature_set <- factor(ecs_df$feature_set, levels = names(feature_object_list))
    steps_df$feature_set <- factor(steps_df$feature_set, levels = names(feature_object_list))

    ecs_df$index <- factor(ecs_df$index)

    text_position <-
        stats::aggregate(ecs ~ index + feature_set, ecs_df, max)
    text_position$ecs <- max(text_position$ecs) + (max(ecs_df$ecs) - min(ecs_df$ecs)) / 25

    if (return_df) {
        return(ecs_df)
    }

    ggplot2::ggplot(
        ecs_df,
        ggplot2::aes(
            x = .data$index,
            y = .data$ecs,
            fill = .data$feature_set
        )
    ) +
        ggplot2::geom_boxplot(
            position = ggplot2::position_dodge(width = dodge_width),
            width = boxplot_width,
            outlier.shape = NA
        ) +
        ggplot2::geom_text(
            data = text_position,
            ggplot2::aes(label = steps_df$step),
            position = ggplot2::position_dodge(width = dodge_width),
            size = text_size
        ) +
        ggplot2::theme_classic() +
        ggplot2::theme(axis.text.x = ggplot2::element_blank()) +
        ggplot2::xlab("# features") +
        ggplot2::ylab("EC similiarity") +
        ggplot2::ggtitle(glue::glue("Incremental stability for resolution = {resolution}"))
}

#' Overall Feature Stability Incremental Boxplot
#'
#' @description Perform an incremental ECS between two consecutive feature
#' steps. The ECS values are extracted for every resolution value and summarized
#' using a function (e.g. median, mean, etc.).
#'
#'
#' @param feature_object_list An object or a concatenation of objects returned
#' by the `assess_feature_stability` method.
#' @param summary_function The function used to summarize the ECS values.
#' Default is `median`.
#' @param dodge_width Used for adjusting the horizontal position of the boxplot;
#' the value will be passed to the `width` argument of the
#' `ggplot2::position_dodge` method.
#' @param text_size The size of the labels above boxplots.
#' @param boxplot_width Used for adjusting the width of the boxplots; the value
#' will be passed to the `width` argument of the `ggplot2::geom_boxplot` method.
#' @param return_df If TRUE, the function will return the ECS values as
#' a dataframe. Default is `FALSE`.
#'
#' @return A ggplot2 object with ECS distribution will be displayed as a
#' boxplot. Above each boxplot there will be a pair of numbers representing the
#' two steps that are compared.
#' @export
#'
#' @examples
#' set.seed(2024)
#' # create an artificial expression matrix
#' expr_matrix <- matrix(
#'     c(runif(50 * 10), runif(50 * 10, min = 3, max = 4)),
#'     nrow = 100, byrow = TRUE
#' )
#' rownames(expr_matrix) <- as.character(1:100)
#' colnames(expr_matrix) <- paste("feature", 1:10)
#'
#' feature_stability_result <- assess_feature_stability(
#'     data_matrix = t(expr_matrix),
#'     feature_set = colnames(expr_matrix),
#'     steps = c(5, 10),
#'     feature_type = "feature_name",
#'     resolution = c(0.5),
#'     n_repetitions = 3,
#'     umap_arguments = list(
#'         # the following parameters are used by the umap function
#'         # and are not mandatory
#'         n_neighbors = 3,
#'         approx_pow = TRUE,
#'         n_epochs = 0,
#'         init = "random",
#'         min_dist = 0.3
#'     ),
#'     clustering_algorithm = 1
#' )
#' plot_feature_overall_stability_incremental(feature_stability_result)
plot_feature_overall_stability_incremental <- function(feature_object_list,
                                                       summary_function = stats::median,
                                                       dodge_width = 0.7,
                                                       text_size = 4,
                                                       boxplot_width = 0.4,
                                                       return_df = FALSE) {
    if (!is.numeric(dodge_width) || length(dodge_width) > 1) {
        stop("dodge_width parameter should be numeric")
    }

    min_index <- -1
    feature_object_list <- feature_object_list$incremental
    first_df <- TRUE
    ecs_df <- NULL

    for (config_name in names(feature_object_list)) {
        n_pairs <- length(feature_object_list[[config_name]])
        pairs.names <- names(feature_object_list[[config_name]])
        first_from_pair <- sapply(pairs.names, function(x) {
            strsplit(x, "-")[[1]][1]
        })
        second_from_pair <- sapply(pairs.names, function(x) {
            strsplit(x, "-")[[1]][2]
        })

        # treat the case with only one step
        index <- 0
        for (i in stringr::str_order(first_from_pair, numeric = TRUE)) {
            index <- index + 1
            first_n_steps <- first_from_pair[i]
            second_n_steps <- second_from_pair[i]

            temp_df <- data.frame(
                ecs = sapply(feature_object_list[[config_name]][[i]], summary_function),
                index = index,
                feature_set = config_name
            )

            if (first_df) {
                first_df <- FALSE

                steps_df <- data.frame(
                    step = paste(
                        first_n_steps,
                        second_n_steps,
                        sep = "-\n"
                    ),
                    index = index,
                    feature_set = config_name,
                    stringsAsFactors = FALSE
                )

                ecs_df <- temp_df
            } else {
                ecs_df <- rbind(ecs_df, temp_df)

                steps_df <- rbind(steps_df, c(
                    paste(
                        first_n_steps,
                        second_n_steps,
                        sep = "-\n"
                    ),
                    index,
                    config_name
                ))
            }
        }

        if (min_index == -1 || n_pairs < min_index) {
            min_index <- n_pairs
        }
    }

    if (is.null(ecs_df)) {
        return(ggplot2::ggplot() +
            ggplot2::theme_void())
    }

    ecs_df <- ecs_df %>% dplyr::filter(as.numeric(.data$index) <= min_index)
    steps_df <- steps_df %>% dplyr::filter(as.numeric(.data$index) <= min_index)

    ecs_df$feature_set <- factor(ecs_df$feature_set, levels = names(feature_object_list))
    steps_df$feature_set <- factor(steps_df$feature_set, levels = names(feature_object_list))

    ecs_df$index <- factor(ecs_df$index)

    text_position <-
        stats::aggregate(ecs ~ index + feature_set, ecs_df, max)
    text_position$ecs <- max(text_position$ecs) + (max(ecs_df$ecs) - min(ecs_df$ecs)) / 25

    if (return_df) {
        return(ecs_df)
    }

    ggplot2::ggplot(
        ecs_df,
        ggplot2::aes(
            x = .data$index,
            y = .data$ecs,
            fill = .data$feature_set
        )
    ) +
        ggplot2::geom_boxplot(
            position = ggplot2::position_dodge(width = dodge_width),
            width = boxplot_width,
            outlier.shape = NA
        ) +
        ggplot2::geom_text(
            data = text_position,
            ggplot2::aes(label = steps_df$step),
            position = ggplot2::position_dodge(width = dodge_width),
            size = text_size
        ) +
        ggplot2::theme_classic() +
        ggplot2::theme(axis.text.x = ggplot2::element_blank()) +
        ggplot2::xlab("# features") +
        ggplot2::ylab("EC similiarity") +
        ggplot2::ggtitle("Overall incremental stability")
}
