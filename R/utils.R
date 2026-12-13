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

preflight_clustering_algorithms <- function(clustering_algorithm) {
    if (any(clustering_algorithm %in% 4:5)) {
        require_optional_packages(
            "leiden",
            "Leiden clustering via the Python 'leiden' package (clustering_algorithm = 4 or 5)"
        )
    }
    if (any(clustering_algorithm == 5)) {
        warning(
            "clustering_algorithm = 5 ('Leiden_matrix') densifies the full adjacency matrix and is deprecated; prefer clustering_algorithm = 7 ('Leiden_igraph') or 6 ('Leidenbase').",
            call. = FALSE
        )
    }
    if (any(clustering_algorithm == 6)) {
        require_optional_packages(
            "leidenbase",
            "Leiden clustering via 'leidenbase' (clustering_algorithm = 6)"
        )
    }
    invisible(TRUE)
}

process_clustering_arguments <- function(clustering_arguments, clustering_method) {
    if (is.null(clustering_arguments)) {
        clustering_arguments <- list()
    }
    if (!is.list(clustering_arguments)) {
        stop("clustering_arguments must be a list.", call. = FALSE)
    }

    start_aliases <- intersect(c("n.start", "num_starts"), names(clustering_arguments))
    if (length(start_aliases) > 0L) {
        start_vals <- lapply(start_aliases, function(a) clustering_arguments[[a]])
        if (length(start_vals) > 1L && any(vapply(start_vals[-1], function(v) !identical(as.numeric(v), as.numeric(start_vals[[1]])), logical(1)))) {
            stop(
                sprintf("Conflicting start-count aliases supplied in clustering_arguments: %s.", paste(start_aliases, collapse = ", ")),
                call. = FALSE
            )
        }
        num_starts <- start_vals[[1]]
        for (a in start_aliases) clustering_arguments[[a]] <- NULL
    } else {
        num_starts <- 1
    }

    iter_aliases <- intersect(c("n.iter", "num_iter", "num_iters", "n_iterations"), names(clustering_arguments))
    if (length(iter_aliases) > 0L) {
        iter_vals <- lapply(iter_aliases, function(a) clustering_arguments[[a]])
        if (length(iter_vals) > 1L && any(vapply(iter_vals[-1], function(v) !identical(as.numeric(v), as.numeric(iter_vals[[1]])), logical(1)))) {
            stop(
                sprintf("Conflicting iteration-count aliases supplied in clustering_arguments: %s.", paste(iter_aliases, collapse = ", ")),
                call. = FALSE
            )
        }
        num_iters <- iter_vals[[1]]
        for (a in iter_aliases) clustering_arguments[[a]] <- NULL
    } else {
        num_iters <- 10
    }

    if (!is.numeric(num_starts) || length(num_starts) != 1L || !is.finite(num_starts) ||
        num_starts < 1 || num_starts != floor(num_starts) || num_starts > .Machine$integer.max) {
        stop("num_starts (or n.start) must be a single positive 32-bit integer.", call. = FALSE)
    }
    if (!is.numeric(num_iters) || length(num_iters) != 1L || !is.finite(num_iters) ||
        num_iters < 1 || num_iters != floor(num_iters) || num_iters > .Machine$integer.max) {
        stop("num_iters (or n.iter/num_iter/n_iterations) must be a single positive 32-bit integer.", call. = FALSE)
    }

    reserved_args <- c("algorithm", "resolution", "resolution_parameter", "random_seed", "seed", "edge_weights")
    arg_names <- names(clustering_arguments)
    if (length(clustering_arguments) > 0L && (is.null(arg_names) || any(!nzchar(arg_names)))) {
        stop("All elements of clustering_arguments must be named.", call. = FALSE)
    }
    if (length(arg_names) > 0L) {
        bad_reserved <- intersect(arg_names, reserved_args)
        if (length(bad_reserved) > 0L) {
            stop(
                sprintf(
                    "clustering_arguments entry '%s' is managed internally by ClustAssess; pass resolution/seed via top-level parameters or encode weights on the graph (or use 'weights' with clustering_algorithm = 7).",
                    paste(bad_reserved, collapse = ", ")
                ),
                call. = FALSE
            )
        }

        backend_allowed <- if (clustering_method %in% 1:3) {
            c("verbose", "modularity.fxn", "group.singletons", "temp.file.location", "edge.file.name", "method", "leiden_method", "partition_type", "initial_membership", "node_sizes")
        } else if (clustering_method %in% 4:5) {
            c("verbose", "method", "leiden_method", "partition_type", "initial_membership", "node_sizes", "weights")
        } else if (clustering_method == 6) {
            c("verbose", "partition_type", "initial_membership", "node_sizes")
        } else {
            c("verbose", "objective_function", "beta", "initial_membership", "weights", "vertex_weights", "partition_type")
        }
        unsupported_args <- setdiff(arg_names, backend_allowed)
        if (length(unsupported_args) > 0L) {
            stop(
                sprintf(
                    "Unsupported clustering_arguments entry for clustering_algorithm = %s: %s.",
                    as.character(clustering_method),
                    paste(unsupported_args, collapse = ", ")
                ),
                call. = FALSE
            )
        }
    }

    if (clustering_method == 7 && "partition_type" %in% names(clustering_arguments)) {
        pt <- as.character(clustering_arguments$partition_type)
        obj_fn <- if ("objective_function" %in% names(clustering_arguments)) {
            as.character(clustering_arguments$objective_function)
        } else {
            "modularity"
        }
        valid_mod_pt <- c("RBConfigurationVertexPartition")
        valid_cpm_pt <- c("CPMVertexPartition")
        is_compatible <- length(pt) == 1L && (
            (identical(obj_fn, "modularity") && pt %in% valid_mod_pt) ||
            (identical(obj_fn, "CPM") && pt %in% valid_cpm_pt)
        )
        if (!is_compatible) {
            stop(
                sprintf(
                    "partition_type = '%s' is not compatible with clustering_algorithm = 7 ('Leiden_igraph', objective_function = '%s'). Use 'RBConfigurationVertexPartition' with 'modularity', 'CPMVertexPartition' with 'CPM', or run backends separately.",
                    paste(pt, collapse = ","),
                    paste(obj_fn, collapse = ",")
                ),
                call. = FALSE
            )
        }
    }

    if (!("verbose" %in% names(clustering_arguments)) && !(clustering_method %in% c(4, 5, 7))) {
        clustering_arguments$verbose <- FALSE
    }

    clustering_arguments$num_starts <- as.integer(num_starts)
    clustering_arguments$num_iters <- as.integer(num_iters)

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

    reserved_top_names <- c("feature_stability", "feature_ordering", "colors", "cells")
    if (is.null(feature_type)) {
        feature_type <- setdiff(names(clustassess_object), reserved_top_names)[1]
    }

    if (!(feature_type %in% names(clustassess_object))) {
        available_options <- paste(setdiff(names(clustassess_object), reserved_top_names), collapse = ", ")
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

workers_have_native_clustassess <- function() {
    n_workers <- foreach::getDoParWorkers()
    if (is.na(n_workers) || n_workers <= 1L) {
        return(TRUE)
    }
    pkgs <- worker_packages_if_installed("ClustAssess")
    ok <- tryCatch(
        all(vapply(
            foreach::foreach(i = seq_len(n_workers), .packages = pkgs) %dopar% {
                is.loaded("_ClustAssess_getNNmatrix", PACKAGE = "ClustAssess")
            },
            isTRUE,
            logical(1)
        )),
        error = function(e) FALSE
    )
    isTRUE(ok)
}

sort_numeric_labels <- function(x) {
    x_chr <- as.character(x)
    if (length(x_chr) == 0L) {
        return(x_chr)
    }
    nums <- suppressWarnings(as.numeric(x_chr))
    if (all(is.finite(nums))) {
        return(x_chr[order(nums, x_chr)])
    }
    stringr::str_sort(x_chr, numeric = TRUE)
}

format_unique_resolution_labels <- function(resolution) {
    res_labels <- as.character(resolution)
    if (anyDuplicated(res_labels)) {
        res_labels <- sprintf("%.17g", resolution)
        if (anyDuplicated(res_labels)) {
            stop("Distinct resolution values collide even at full double precision formatting.", call. = FALSE)
        }
    }
    res_labels
}

validate_positive_int_scalar <- function(val, name) {
    if (!is.numeric(val) || length(val) != 1L || !is.finite(val) ||
        val < 1 || val != floor(val) || val > .Machine$integer.max) {
        stop(sprintf("%s parameter should be a positive 32-bit integer", name), call. = FALSE)
    }
    as.integer(val)
}

validate_seed_sequence <- function(seed_sequence, n_repetitions) {
    if (is.null(seed_sequence)) {
        n_reps <- validate_positive_int_scalar(n_repetitions, "n_repetitions")
        return(seq(from = 1L, by = 100L, length.out = n_reps))
    }
    if (!is.numeric(seed_sequence) || length(seed_sequence) == 0L ||
        any(!is.finite(seed_sequence)) ||
        any(seed_sequence != floor(seed_sequence)) ||
        any(seed_sequence < -.Machine$integer.max | seed_sequence > .Machine$integer.max)) {
        stop("seed_sequence parameter should be a non-empty vector of finite 32-bit integers", call. = FALSE)
    }
    as.integer(seed_sequence)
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

as_umap_embedding_matrix <- function(embedding) {
    if (inherits(embedding, "Matrix")) {
        emb <- as.matrix(embedding)
        storage.mode(emb) <- "double"
        return(emb)
    }
    embedding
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
    embedding <- as_umap_embedding_matrix(embedding)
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

    use_shared <- is_package_installed("SharedObject") && !SharedObject::is.shared(embedding)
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

.umap_conn_comps_cache <- new.env(parent = emptyenv())
.umap_conn_comps_cache$active <- FALSE
.umap_conn_comps_cache$last <- NULL

with_umap_conn_comps_capture <- function(expr) {
    old_active <- isTRUE(.umap_conn_comps_cache$active)
    old_last <- .umap_conn_comps_cache$last
    .umap_conn_comps_cache$active <- TRUE
    .umap_conn_comps_cache$last <- NULL
    on.exit({
        .umap_conn_comps_cache$active <- old_active
        .umap_conn_comps_cache$last <- old_last
    }, add = TRUE)
    force(expr)
}

require_optional_packages <- function(pkgs, feature = "This feature") {
    missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing_pkgs) > 0L) {
        bioc_pkgs <- c("rhdf5", "ComplexHeatmap", "DelayedMatrixStats", "DelayedArray", "SingleCellExperiment", "SummarizedExperiment")
        special_hints <- c(
            monocle3 = 'install.packages("monocle3", repos = c("https://blaserlab.r-universe.dev", getOption("repos")))',
            SharedObject = 'remotes::install_github("Jiefei-Wang/SharedObject")'
        )
        missing_special <- intersect(missing_pkgs, names(special_hints))
        missing_bioc <- intersect(missing_pkgs, bioc_pkgs)
        missing_cran <- setdiff(missing_pkgs, c(bioc_pkgs, names(special_hints)))
        hints <- character()
        if (length(missing_cran) > 0L) {
            hints <- c(hints, sprintf("install.packages(c(%s))", paste(sprintf('"%s"', missing_cran), collapse = ", ")))
        }
        if (length(missing_bioc) > 0L) {
            hints <- c(hints, sprintf("BiocManager::install(c(%s))", paste(sprintf('"%s"', missing_bioc), collapse = ", ")))
        }
        if (length(missing_special) > 0L) {
            hints <- c(hints, unname(special_hints[missing_special]))
        }
        stop(
            sprintf(
                "%s requires the following optional package(s): %s. Install them with %s.",
                feature,
                paste(missing_pkgs, collapse = ", "),
                paste(hints, collapse = " and ")
            ),
            call. = FALSE
        )
    }
    invisible(TRUE)
}

validate_feature_set_names <- function(nms, label = "feature-set names") {
    if (is.null(nms) || !is.character(nms) || length(nms) == 0L ||
        anyNA(nms) || any(!nzchar(trimws(nms))) || anyDuplicated(nms)) {
        stop(sprintf("%s must be unique non-empty names.", label), call. = FALSE)
    }
    bad_path <- nms[grepl("[/\\\\]", nms) | nms %in% c(".", "..")]
    if (length(bad_path) > 0L) {
        stop(sprintf(
            "%s cannot contain path separators ('/' or '\\') or be '.'/'..': %s.",
            label, paste(bad_path, collapse = ", ")
        ), call. = FALSE)
    }
    reserved_names <- c("feature_stability", "feature_ordering", "colors", "cells")
    bad_reserved <- nms[trimws(nms) %in% reserved_names]
    if (length(bad_reserved) > 0L) {
        stop(sprintf(
            "%s cannot use reserved HDF5/ClustAssess name(s): %s.",
            label, paste(bad_reserved, collapse = ", ")
        ), call. = FALSE)
    }
    invisible(nms)
}

validate_cell_ids <- function(cell_ids, label = "cell names") {
    if (is.null(cell_ids) || !is.character(cell_ids) || length(cell_ids) == 0L) {
        stop(sprintf("%s must be a non-empty character vector.", label), call. = FALSE)
    }
    if (anyNA(cell_ids) || any(!nzchar(cell_ids))) {
        stop(sprintf("%s must not contain missing or empty identifiers.", label), call. = FALSE)
    }
    if (anyDuplicated(cell_ids)) {
        stop(sprintf("%s must be unique (found duplicated cell identifiers).", label), call. = FALSE)
    }
    cell_ids
}

align_embedding_to_cells <- function(embedding, expected_cells, label = "embedding") {
    if (!is.matrix(embedding) && !inherits(embedding, "Matrix")) {
        stop(sprintf("%s must be a matrix.", label), call. = FALSE)
    }
    if (nrow(embedding) != length(expected_cells)) {
        stop(
            sprintf(
                "%s has %d rows, expected %d to match input cells.",
                label, nrow(embedding), length(expected_cells)
            ),
            call. = FALSE
        )
    }
    if (ncol(embedding) < 1L) {
        stop(sprintf("%s must have at least one column.", label), call. = FALSE)
    }
    emb_rows <- rownames(embedding)
    if (is.null(emb_rows)) {
        rownames(embedding) <- expected_cells
        return(embedding)
    }
    validate_cell_ids(emb_rows, paste0(label, " rownames"))
    idx <- match(expected_cells, emb_rows)
    if (anyNA(idx)) {
        stop(sprintf("%s rownames do not match the expected cell identifiers.", label), call. = FALSE)
    }
    if (!identical(idx, seq_along(expected_cells))) {
        embedding <- embedding[idx, , drop = FALSE]
    }
    embedding
}

extract_clustassess_cell_order <- function(clustassess_object, expected_n_cells = NULL) {
    canonical_cells <- NULL
    check_dim_count <- function(n_obs, source_label) {
        if (is.null(n_obs) || length(n_obs) != 1L || is.na(n_obs)) {
            stop(sprintf("%s has invalid cell dimension.", source_label), call. = FALSE)
        }
        n_target <- if (!is.null(expected_n_cells)) expected_n_cells else if (!is.null(canonical_cells)) length(canonical_cells) else NULL
        if (!is.null(n_target) && n_obs != n_target) {
            stop(
                sprintf("%s has %d cells, expected %d.", source_label, n_obs, n_target),
                call. = FALSE
            )
        }
    }
    check_named_cells <- function(cells, source_label) {
        if (is.null(cells)) {
            return(invisible(NULL))
        }
        validate_cell_ids(cells, source_label)
        check_dim_count(length(cells), source_label)
        if (is.null(canonical_cells)) {
            canonical_cells <<- cells
        } else if (!identical(canonical_cells, cells)) {
            stop(
                sprintf(
                    "Inconsistent cell ordering detected inside clustassess_object (%s does not match earlier configurations).",
                    source_label
                ),
                call. = FALSE
            )
        }
    }

    if (!is.null(clustassess_object$feature_stability$embedding_list)) {
        for (ft in names(clustassess_object$feature_stability$embedding_list)) {
            by_step <- clustassess_object$feature_stability$embedding_list[[ft]]
            for (sz in names(by_step)) {
                emb <- by_step[[sz]]
                if (!is.null(emb)) {
                    lbl <- sprintf("feature_stability$embedding_list$%s$%s", ft, sz)
                    check_dim_count(nrow(emb), lbl)
                    check_named_cells(rownames(emb), lbl)
                }
            }
        }
    }
    if (!is.null(clustassess_object$feature_stability$by_steps)) {
        for (ft in names(clustassess_object$feature_stability$by_steps)) {
            by_step <- clustassess_object$feature_stability$by_steps[[ft]]
            for (sz in names(by_step)) {
                for (res_nm in names(by_step[[sz]])) {
                    entry <- by_step[[sz]][[res_nm]]
                    if (is.list(entry) && !is.null(entry$ecc)) {
                        lbl <- sprintf("feature_stability$by_steps$%s$%s$%s$ecc", ft, sz, res_nm)
                        check_dim_count(length(entry$ecc), lbl)
                        check_named_cells(names(entry$ecc), lbl)
                    }
                    if (is.list(entry) && is.list(entry$most_frequent_partition) && !is.null(entry$most_frequent_partition$mb)) {
                        lbl_mb <- sprintf("feature_stability$by_steps$%s$%s$%s$mb", ft, sz, res_nm)
                        check_dim_count(length(entry$most_frequent_partition$mb), lbl_mb)
                        check_named_cells(names(entry$most_frequent_partition$mb), lbl_mb)
                    }
                }
            }
        }
    }
    if (!is.null(clustassess_object$feature_stability$incremental)) {
        for (ft in names(clustassess_object$feature_stability$incremental)) {
            inc_list <- clustassess_object$feature_stability$incremental[[ft]]
            for (step_pair in names(inc_list)) {
                for (res_nm in names(inc_list[[step_pair]])) {
                    inc_vec <- inc_list[[step_pair]][[res_nm]]
                    if (!is.null(inc_vec)) {
                        lbl <- sprintf("feature_stability$incremental$%s$%s$%s", ft, step_pair, res_nm)
                        check_dim_count(length(inc_vec), lbl)
                        check_named_cells(names(inc_vec), lbl)
                    }
                }
            }
        }
    }

    top_ftypes <- setdiff(names(clustassess_object), c("feature_stability", "feature_ordering", "colors", "cells"))
    for (ft in top_ftypes) {
        ft_obj <- clustassess_object[[ft]]
        if (!is.list(ft_obj)) {
            next
        }
        sz_names <- setdiff(names(ft_obj), "feature_list")
        for (sz in sz_names) {
            cfg <- ft_obj[[sz]]
            if (!is.list(cfg)) {
                next
            }
            if (!is.null(cfg$pca)) {
                lbl <- sprintf("%s[[%s]]$pca", ft, sz)
                check_dim_count(nrow(cfg$pca), lbl)
                check_named_cells(rownames(cfg$pca), lbl)
            }
            if (!is.null(cfg$umap)) {
                lbl <- sprintf("%s[[%s]]$umap", ft, sz)
                check_dim_count(nrow(cfg$umap), lbl)
                check_named_cells(rownames(cfg$umap), lbl)
            }
            if (!is.null(cfg$adj_matrix)) {
                lbl <- sprintf("%s[[%s]]$adj_matrix", ft, sz)
                check_dim_count(nrow(cfg$adj_matrix), paste0(lbl, " rows"))
                check_dim_count(ncol(cfg$adj_matrix), paste0(lbl, " cols"))
                check_named_cells(rownames(cfg$adj_matrix), paste0(lbl, " rownames"))
                check_named_cells(colnames(cfg$adj_matrix), paste0(lbl, " colnames"))
            }
            n_check <- if (!is.null(canonical_cells)) length(canonical_cells) else expected_n_cells
            if (!is.null(n_check) && !is.null(cfg$clustering_stability$split_by_k)) {
                for (alg in names(cfg$clustering_stability$split_by_k)) {
                    for (k_nm in names(cfg$clustering_stability$split_by_k[[alg]])) {
                        entry <- cfg$clustering_stability$split_by_k[[alg]][[k_nm]]
                        if (!is.null(entry$ecc)) {
                            if (length(entry$ecc) != n_check) {
                                stop(sprintf("%s[[%s]] ECC length (%d) does not match cell count (%d).", ft, sz, length(entry$ecc), n_check), call. = FALSE)
                            }
                            check_named_cells(names(entry$ecc), sprintf("%s[[%s]]$split_by_k$%s$%s$ecc", ft, sz, alg, k_nm))
                        }
                        if (!is.null(entry$partitions) && length(entry$partitions) > 0L) {
                            mb1 <- entry$partitions[[1]]$mb
                            if (length(mb1) != n_check) {
                                stop(sprintf("%s[[%s]] membership length (%d) does not match cell count (%d).", ft, sz, length(mb1), n_check), call. = FALSE)
                            }
                            check_named_cells(names(mb1), sprintf("%s[[%s]]$split_by_k$%s$%s$mb", ft, sz, alg, k_nm))
                        }
                    }
                }
            }
            if (!is.null(n_check) && !is.null(cfg$clustering_stability$split_by_resolution)) {
                for (alg in names(cfg$clustering_stability$split_by_resolution)) {
                    for (res_nm in names(cfg$clustering_stability$split_by_resolution[[alg]])) {
                        entry <- cfg$clustering_stability$split_by_resolution[[alg]][[res_nm]]
                        if (!is.null(entry$ecc)) {
                            if (length(entry$ecc) != n_check) {
                                stop(sprintf("%s[[%s]] resolution ECC length (%d) does not match cell count (%d).", ft, sz, length(entry$ecc), n_check), call. = FALSE)
                            }
                            check_named_cells(names(entry$ecc), sprintf("%s[[%s]]$split_by_resolution$%s$%s$ecc", ft, sz, alg, res_nm))
                        }
                        if (!is.null(entry$clusters)) {
                            for (k_nm in names(entry$clusters)) {
                                c_ent <- entry$clusters[[k_nm]]
                                if (!is.null(c_ent$ecc)) {
                                    if (length(c_ent$ecc) != n_check) {
                                        stop(sprintf("%s[[%s]] resolution cluster ECC length (%d) does not match cell count (%d).", ft, sz, length(c_ent$ecc), n_check), call. = FALSE)
                                    }
                                    check_named_cells(names(c_ent$ecc), sprintf("%s[[%s]]$split_by_resolution$%s$%s$%s$ecc", ft, sz, alg, res_nm, k_nm))
                                }
                                if (!is.null(c_ent$partitions) && length(c_ent$partitions) > 0L) {
                                    mb_r <- c_ent$partitions[[1]]$mb
                                    if (length(mb_r) != n_check) {
                                        stop(sprintf("%s[[%s]] resolution membership length (%d) does not match cell count (%d).", ft, sz, length(mb_r), n_check), call. = FALSE)
                                    }
                                    check_named_cells(names(mb_r), sprintf("%s[[%s]]$split_by_resolution$%s$%s$%s$mb", ft, sz, alg, res_nm, k_nm))
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    canonical_cells
}

save_rds_atomic <- function(object, path) {
    path <- path.expand(path)
    dir_abs <- normalizePath(dirname(path), winslash = "/", mustWork = TRUE)
    path <- file.path(dir_abs, basename(path))
    tmp_path <- tempfile(pattern = paste0(".", basename(path), ".tmp."), tmpdir = dir_abs)
    on.exit({
        if (file.exists(tmp_path)) {
            unlink(tmp_path, expand = FALSE)
        }
    }, add = TRUE)
    saveRDS(object, tmp_path)
    ok <- isTRUE(suppressWarnings(file.rename(tmp_path, path)))
    if (!ok) {
        stop(sprintf("Failed to atomically finalize '%s'.", path), call. = FALSE)
    }
    invisible(path)
}

melt_matrix <- function(mat, preserve_dimnames = FALSE) {
    mat <- as.matrix(mat)
    nr <- nrow(mat)
    nc <- ncol(mat)

    convert_dim <- function(nms, n) {
        if (is.null(nms)) {
            return(seq_len(n))
        }
        if (isTRUE(preserve_dimnames)) {
            return(factor(nms, levels = unique(nms)))
        }
        parsed <- utils::type.convert(nms, as.is = TRUE)
        if (is.character(parsed)) {
            return(factor(nms, levels = unique(nms)))
        }
        parsed
    }

    r_vals <- convert_dim(rownames(mat), nr)
    c_vals <- convert_dim(colnames(mat), nc)

    data.frame(
        Var1 = rep(r_vals, times = nc),
        Var2 = rep(c_vals, each = nr),
        value = as.vector(mat),
        stringsAsFactors = FALSE
    )
}

melt_named_list <- function(x) {
    vals <- list()
    paths <- list()
    lens <- integer()
    k <- 0L
    max_depth <- 0L

    walk <- function(node, path) {
        if (is.null(node)) {
            return(invisible(NULL))
        }
        if (is.list(node) && !is.data.frame(node)) {
            n <- length(node)
            if (n == 0L) {
                return(invisible(NULL))
            }
            nms <- names(node)
            for (i in seq_len(n)) {
                nm <- if (!is.null(nms) && !is.na(nms[[i]]) && nzchar(nms[[i]])) nms[[i]] else as.character(i)
                walk(node[[i]], c(path, nm))
            }
        } else {
            v <- as.vector(node)
            lv <- length(v)
            if (lv == 0L) {
                return(invisible(NULL))
            }
            k <<- k + 1L
            vals[[k]] <<- v
            paths[[k]] <<- path
            lens[[k]] <<- lv
            if (length(path) > max_depth) {
                max_depth <<- length(path)
            }
        }
    }

    walk(x, character())

    if (k == 0L) {
        return(data.frame(value = logical(0), stringsAsFactors = FALSE))
    }

    out <- list(value = unlist(vals, use.names = FALSE))
    if (max_depth > 0L) {
        for (d in seq.int(max_depth, 1L, by = -1L)) {
            col_labels <- vapply(paths, function(p) {
                if (length(p) >= d) p[[d]] else NA_character_
            }, character(1))
            out[[paste0("L", d)]] <- rep.int(col_labels, lens)
        }
    }

    as.data.frame(out, stringsAsFactors = FALSE)
}
