# generate values from an interval that simulates the logarithmic scale
generate_breaks <- function(min.range, max.range) {
    start.point <- min.range + 5 - min.range %% 5
    breaks.list <- list()
    index <- 1
    step <- 5
    while (start.point < max.range) {
        breaks.list[[index]] <- start.point
        index <- index + 1

        start.point <- start.point + step

        # the step is doubled after every two iterations
        if (index %% 2) {
            step <- step * 2
        }
    }

    c(min.range, unlist(breaks.list), max.range)
}

# source: https://github.com/satijalab/seurat/blob/763259d05991d40721dee99c9919ec6d4491d15e/R/objects.R#L2415
get_count_features <- function(counts_matrix) {
    return(list(
        nCount = Matrix::colSums(counts_matrix),
        nFeature = Matrix::colSums(counts_matrix > 0)
    ))
}

process_umap_arguments <- function(umap_arguments, ncells) {
    umap_arguments[["n_threads"]] <- 1
    umap_arguments[["n_sgd_threads"]] <- 1

    if (!("n_neighbors" %in% names(umap_arguments))) {
        umap_arguments[["n_neighbors"]] <- 15 # uwot's default
    }

    umap_arguments[["n_neighbors"]] <- min(umap_arguments[["n_neighbors"]], ncells - 1)
    return(umap_arguments)
}

process_clustering_arguments <- function(clustering_arguments, clustering_method) {
    num_starts <- 1
    num_iters <- 10
    if ("n.start" %in% names(clustering_arguments)) {
        num_starts <- clustering_arguments$n.start
        clustering_arguments$n.start <- NULL
    }

    if ("num_starts" %in% names(clustering_arguments)) {
        num_starts <- clustering_arguments$num_starts
        clustering_arguments$num_starts <- NULL
    }

    if ("n.iter" %in% names(clustering_arguments)) {
        num_iters <- clustering_arguments$n.iter
        clustering_arguments$n.iter <- NULL
    }

    if ("num_iter" %in% names(clustering_arguments)) {
        num_iters <- clustering_arguments$num_iter
        clustering_arguments$num_iter <- NULL
    }

    if ("num_iters" %in% names(clustering_arguments)) {
        num_iters <- clustering_arguments$num_iters
        clustering_arguments$num_iters <- NULL
    }

    if (!("verbose" %in% names(clustering_arguments)) && !(clustering_method %in% 4:5)) {
        clustering_arguments$verbose <- FALSE
    }

    clustering_arguments$num_starts <- num_starts
    clustering_arguments$num_iters <- num_iters

    clustering_arguments$algorithm <- clustering_method

    return(clustering_arguments)
}

#' Extract config-specific clusters from a ClustAssess object
#'
#' @description Given the output of the `automatic_stability_assessment`
#' function, extract the clusters that are specific to a particular
#' configuration of feature type, feature size, clustering method and,
#' optionally, the number of clusters.
#'
#' @param clustassess_object Output of the `automatic_stability_assessment`.
#' @param feature_type Type of feature used for dimensionality reduction. If
#' `NULL`, it will select the first available feature.
#' @param feature_size Size of the feature set used for clustering. If `NULL`,
#' it will select the first available feature size.
#' @param clustering_method Clustering method used. If `NULL`, it will select
#' the first available clustering method.
#' @param nclusters Number of clusters to extract. If `NULL`, all clusters are
#' returned.
#'
#' @return A list of clusters that are specific to the given configuration.
#' Each number of cluster will contain the list of partitions with that
#' specific k and the ECC value indicating the overall stability of k.
#'
#' @export
get_clusters_from_clustassess_object <- function(clustassess_object,
                                                 feature_type = NULL,
                                                 feature_size = NULL,
                                                 clustering_method = NULL,
                                                 nclusters = NULL) {

    if (is.null(feature_type)) {
        feature_type <- setdiff(names(clustassess_object), "feature_stability")[1]
    }

    if (!(feature_type %in% names(clustassess_object))) {
        available_options <- paste(setdiff(names(clustassess_object), "feature_stability"), collapse = ", ")
        stop(glue::glue("Feature type not found in clustassess object.\nAvailable options: {available_options}"))
    }

    clustassess_object <- clustassess_object[[feature_type]]
    if (is.null(feature_size)) {
        feature_size <- setdiff(names(clustassess_object), "feature_list")[1]
    }
    if (!(feature_size %in% names(clustassess_object))) {
        available_options <- paste(setdiff(names(clustassess_object), "feature_list"), collapse = ", ")
        stop(glue::glue("Feature size not found in clustassess object.\nAvailable options: {available_options}"))
    }

    feature_size <- as.character(feature_size)

    clustassess_object <- clustassess_object[[feature_size]]$clustering_stability$split_by_k
    if (is.null(clustering_method)) {
        clustering_method <- names(clustassess_object)[1]
    }

    if (!(clustering_method %in% names(clustassess_object))) {
        available_options <- paste(names(clustassess_object), collapse = ", ")
        stop(glue::glue("Clustering method not found in clustassess object.\nAvailable options: {available_options}"))
    }

    clustassess_object <- clustassess_object[[clustering_method]]

    if (is.null(nclusters)) {
        return(clustassess_object)
    }

    nclusters <- as.character(nclusters)
    nclusters <- intersect(nclusters, names(clustassess_object))

    if (length(nclusters) == 0) {
        available_options <- paste(names(clustassess_object), collapse = ", ")
        stop(glue::glue("Number of clusters not found in clustassess object.\nAvailable options: {available_options}"))
    }

    return(clustassess_object[nclusters])
}

#' Choose stable clusters based on ECC and frequency
#'
#' @description Filter the list of clusters obtained by the automatic
#' ClustAssess pipeline using the ECC and frequency thresholds. The ECC
#' threshold is meant to filter out the partitions that are highly sensitive
#' to the change of the random seed, while the purpose of the frequency
#' threshold is to assure a statistical significance of the inferred stability.
#'
#' @param clusters_list List of clusters obtained from the
#' `get_clusters_from_clustassess_object` function.
#' @param ecc_threshold Minimum ECC value to consider a cluster as stable.
#' Default is 0.9.
#' @param freq_threshold Minimum total frequency of the partitions to consider.
#' Default is 30.
#' @param summary_function Function to summarize the ECC values. Default
#' is `mean`. To match the results from the ClustAssess Shiny App, use
#' `median`.
#'
#' @return A list of stable clusters that satisfy the ECC and frequency.
#'
#' @export
choose_stable_clusters <- function(clusters_list,
                                   ecc_threshold = 0.9,
                                   freq_threshold = 30,
                                   summary_function = mean) {

    if (!all(c("ecc", "partitions") %in% names(clusters_list[[1]]))) {
        stop("Invalid clusters list. Please run `get_clusters_from_clustassess_object` first on the ClustAssess object.")
    }

    ecc_vals <- sapply(clusters_list, function(x) summary_function(x$ecc))
    total_freq <- sapply(clusters_list, function(x) {
        sum(sapply(x$partitions, function(y) y$freq))
    })

    index_ecc <- which(ecc_vals >= ecc_threshold)
    index_freq <- which(total_freq >= freq_threshold)

    index_chosen <- intersect(index_ecc, index_freq)
   
    if (length(index_chosen) == 0) {
        warning("No stable clusters found. Consider lowering the `ecc_threshold` or `freq_threshold`.")
        return(NULL)
    }

    return(clusters_list[index_chosen])
}

is_package_installed <- function(package_name) {
    if (length(package_name) == 0L) {
        return(logical(0))
    }
    vapply(package_name, function(pkg) {
        is.character(pkg) && !is.na(pkg) && nzchar(pkg) &&
            length(find.package(pkg, lib.loc = .libPaths(), quiet = TRUE)) > 0L
    }, logical(1), USE.NAMES = FALSE)
}

worker_packages_if_installed <- function(package_name) {
    package_path <- system.file(package = package_name)
    if (nzchar(package_path) &&
        file.exists(file.path(package_path, "Meta", "package.rds"))) {
        return(package_name)
    }

    character(0)
}

#' @title Get the vector of colours from a palette
#'
#' @description Using the `paletteer` package, this function retrieves a vector
#' of colours from a specified palette. The function will look for both
#' discrete and continuous palettes. If the palette is not found, a default
#' option will be used.
#'
#' @param palette_name The name of the palette to retrieve. The naming should
#' follow the guidelines described in the `paletteer` package.
#' @param is_inverse Logical. If `TRUE`, the colours will be reversed.
#' @param placeholder The default palette to use if the specified palette is not
#' found. The default is "viridis::viridis".
#'
#' @return A vector of colours from the specified palette. If the palette is not
#' found, a default palette will be used. If `paletter` is not installed, an
#' error will be thrown.
get_colour_vector_from_palette <- function(palette_name, is_inverse = FALSE, placeholder = "viridis::viridis") {
    if (!is_package_installed("paletteer")) {
        stop("`paletteer` package is not installed. Please install using the command: `install.packages('paletteer')`.")
    }

    palette_colours <- NULL
    tryCatch({
        palette_colours <- paletteer::paletteer_c(palette_name, 100)
    }, error = function(e) {
        # catch an error if the palette is not found
    })

    if (is.null(palette_colours)) {
        tryCatch({
            palette_colours <- paletteer::paletteer_d(palette_name)
        }, error = function(e) {
            # catch an error if the palette is not found
        })
    }

    if (is.null(palette_colours)) {
        warning(paste("Palette", palette_name, "not found. Using default palette: ", placeholder))
        palette_colours <- paletteer::paletteer_c(placeholder, 100)
    }

    if (is_inverse) {
        palette_colours <- rev(palette_colours)
    }

    return(palette_colours)
}

as_dgc_matrix <- function(x) {
    if (inherits(x, "dgCMatrix")) {
        return(x)
    }
    methods::as(
        methods::as(
            methods::as(Matrix::Matrix(x, sparse = TRUE), "dMatrix"),
            "generalMatrix"
        ),
        "CsparseMatrix"
    )
}

read_sparse_matrix_from_app <- function(app_folder, nrows_chunk = 1000, refresh_interval = 1) {
    app_path <- file.path(app_folder, "expression.h5")
    if (!file.exists(app_path)) {
        stop("The file 'expression.h5' does not exist in the specified app folder.")
    }

    h5_contents <- rhdf5::h5ls(app_path, recursive = 1)
    if (!("expression_matrix" %in% h5_contents$name)) {
        stop("The 'expression_matrix' dataset is not found in the 'expression.h5' file.")
    }

    matrix_size <- strsplit(h5_contents[h5_contents$name == "expression_matrix", "dim"], " x ")[[1]]
    total_rows <- as.numeric(matrix_size[1])
    nchunks <- ceiling(total_rows / nrows_chunk)

    chunks <- vector("list", nchunks)
    for (i in seq_len(nchunks)) {
        start_row <- (i - 1) * nrows_chunk + 1
        end_row <- min(i * nrows_chunk, total_rows)

        chunks[[i]] <- as_dgc_matrix(
            rhdf5::h5read(app_path, "expression_matrix", index = list(start_row:end_row, NULL))
        )

        if (i %% refresh_interval == 0) {
            gc()
        }
    }

    final_matrix <- if (length(chunks) == 1L) chunks[[1L]] else do.call(rbind, chunks)

    rownames(final_matrix) <- as.character(rhdf5::h5read(app_path, "genes"))
    colnames(final_matrix) <- as.character(rhdf5::h5read(app_path, "cells"))

    gc()

    return(final_matrix)
}

with_storage_mode <- function(value, mode) {
    storage.mode(value) <- mode
    value
}

normalize_feature_steps <- function(steps, n_features) {
    if (!is.numeric(steps)) {
        stop("steps parameter should be numeric")
    }
    steps[!is.na(steps) & (steps < 1 | steps > n_features)] <- n_features
    steps <- as.integer(steps)
    sort(unique(steps))
}

.nn2_idx_cache <- new.env(parent = emptyenv())

with_nn2_idx_cache <- function(expr) {
    prev_active <- isTRUE(.nn2_idx_cache$active)
    prev_entries <- .nn2_idx_cache$entries
    .nn2_idx_cache$active <- TRUE
    .nn2_idx_cache$entries <- list()
    on.exit({
        .nn2_idx_cache$active <- prev_active
        .nn2_idx_cache$entries <- prev_entries
    }, add = TRUE)
    force(expr)
}

parallel_nn2_idx <- function(embedding, k) {
    use_cache <- isTRUE(.nn2_idx_cache$active) &&
        !(is_package_installed("SharedObject") && SharedObject::is.shared(embedding))
    if (use_cache) {
        entries <- .nn2_idx_cache$entries
        for (idx in seq_along(entries)) {
            if (identical(entries[[idx]]$k, k) &&
                identical(entries[[idx]]$embedding, embedding)) {
                return(entries[[idx]]$nn_idx)
            }
        }
    }

    ncores <- foreach::getDoParWorkers()
    n_rows <- nrow(embedding)

    if (ncores <= 1L || n_rows <= 1L) {
        nn_result <- RANN::nn2(embedding, k = k)$nn.idx
        if (use_cache) {
            .nn2_idx_cache$entries[[length(.nn2_idx_cache$entries) + 1L]] <- list(
                embedding = embedding,
                k = k,
                nn_idx = nn_result
            )
        }
        return(nn_result)
    }

    n_chunks <- min(as.integer(ncores), n_rows)
    chunk_size <- n_rows %/% n_chunks
    chunks <- split(seq_len(chunk_size * n_chunks), rep(seq_len(n_chunks), each = chunk_size))

    if (chunk_size * n_chunks != n_rows) {
        chunks[[n_chunks]] <- c(chunks[[n_chunks]], (chunk_size * n_chunks + 1L):n_rows)
    }

    use_shared <- is_package_installed("SharedObject")
    shared_emb <- if (use_shared) SharedObject::share(embedding) else embedding
    on.exit({
        if (use_shared && exists("shared_emb", inherits = FALSE)) {
            shared_emb <- SharedObject::unshare(shared_emb)
        }
    }, add = TRUE)
    i <- NULL

    # HACK check if there is another way to not get the `already exported variable` warning
    nn_result <- suppressWarnings(foreach::foreach (
        i = seq_len(n_chunks),
        .inorder = TRUE,
        .combine = rbind,
        .export = c("shared_emb", "chunks", "k")
    ) %dopar% {
        RANN::nn2(
            data = shared_emb,
            query = shared_emb[chunks[[i]], , drop = FALSE],
            k = k,
            eps = 0
        )$nn.idx
    })

    if (use_shared) {
        shared_emb <- SharedObject::unshare(shared_emb)
        rm(shared_emb)
    }

    if (use_cache) {
        .nn2_idx_cache$entries[[length(.nn2_idx_cache$entries) + 1L]] <- list(
            embedding = embedding,
            k = k,
            nn_idx = nn_result
        )
    }

    nn_result
}

run_optional_gc <- function() {
    if (isTRUE(getOption("ClustAssess.force_gc", FALSE))) {
        invisible(gc())
    } else {
        invisible(NULL)
    }
}
