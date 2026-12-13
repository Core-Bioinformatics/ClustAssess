
get_dim_reduction_from_clustassess_app <- function(app_folder,
                                                   dim_type = c("pca", "umap"),
                                                   dim_key = "PC_",
                                                   stable_feature_type,
                                                   stable_feature_set_size) {
    dim_type <- dim_type[1]

    expr_path <- file.path(app_folder, "expression.h5")
    stab_path <- file.path(app_folder, "stability.h5")

    if (!file.exists(expr_path)) {
        stop(paste0("The expression.h5 file does not exist in the provided app_folder: ", app_folder))
    }

    if (!file.exists(stab_path)) {
        stop(paste0("The stability.h5 file does not exist in the provided app_folder: ", app_folder))
    }

    require_optional_packages("rhdf5", "get_dim_reduction_from_clustassess_app()")
    cell_names <- as.character(rhdf5::h5read(expr_path, "cells"))
    if ("cells" %in% rhdf5::h5ls(stab_path)$name) {
        stab_cells <- as.character(rhdf5::h5read(stab_path, "cells"))
        if (!identical(stab_cells, cell_names)) {
            stop("Cell ordering in stability.h5 does not match expression.h5.")
        }
    }

    available_configs <- rhdf5::h5read(stab_path, "feature_ordering/stable")
    available_ftypes <- names(available_configs)

    if (!stable_feature_type %in% available_ftypes) {
        stop(paste0("The provided stable_feature_type: ", stable_feature_type, " is not available in the app.\nAvailable options: ", paste(available_ftypes, collapse = ", ")))
    }

    available_fsizes <- available_configs[[stable_feature_type]]

    if (!stable_feature_set_size %in% available_fsizes) {
        stop(paste0("The provided stable_feature_set_size: ", stable_feature_set_size, " is not available in the app.\nAvailable options: ", paste(available_fsizes, collapse = ", ")))
    }

    prefix <- paste0(stable_feature_type, "/", stable_feature_set_size)
    stab_structure <- rhdf5::h5ls(stab_path)
    avail_options <- stab_structure$name[stab_structure$group == paste0("/", prefix)]

    if (!(dim_type %in% avail_options)) {
        stop(paste0("The provided dim_type: ", dim_type, " is not available in the app.\nAvailable options: ", paste(avail_options, collapse = ", ")))
    }

    dim_emb <- rhdf5::h5read(stab_path, paste0(prefix, "/", dim_type))
    rownames(dim_emb) <- cell_names
    colnames(dim_emb) <- paste0(dim_key, seq_len(ncol(dim_emb)))

    return(dim_emb)
}

get_clusters_from_clustassess_app <- function(app_folder,
                                              stable_feature_type,
                                              stable_feature_set_size,
                                              stable_clustering_method) {
    stab_path <- file.path(app_folder, "stability.h5")
    if (!file.exists(stab_path)) {
        stop(paste0("The stability.h5 file does not exist in the provided app_folder: ", app_folder))
    }

    require_optional_packages("rhdf5", "get_clusters_from_clustassess_app()")
    expr_path <- file.path(app_folder, "expression.h5")
    if (file.exists(expr_path) && "cells" %in% rhdf5::h5ls(stab_path)$name) {
        expr_cells <- as.character(rhdf5::h5read(expr_path, "cells"))
        stab_cells <- as.character(rhdf5::h5read(stab_path, "cells"))
        if (!identical(stab_cells, expr_cells)) {
            stop("Cell ordering in stability.h5 does not match expression.h5.")
        }
    }
    available_configs <- rhdf5::h5read(stab_path, "feature_ordering/stable")
    available_ftypes <- names(available_configs)

    if (!stable_feature_type %in% available_ftypes) {
        stop(paste0("The provided stable_feature_type: ", stable_feature_type, " is not available in the app.\nAvailable options: ", paste(available_ftypes, collapse = ", ")))
    }

    available_fsizes <- available_configs[[stable_feature_type]]

    if (!stable_feature_set_size %in% available_fsizes) {
        stop(paste0("The provided stable_feature_set_size: ", stable_feature_set_size, " is not available in the app.\nAvailable options: ", paste(available_fsizes, collapse = ", ")))
    }

    prefix <- paste0(stable_feature_type, "/", stable_feature_set_size)
    cl_mb_prefix <- paste0(prefix, "/clustering_stability/split_by_k/mbs/", stable_clustering_method)
    cl_ecc_prefix <- paste0(prefix, "/clustering_stability/split_by_k/ecc")

    tryCatch({
        available_n_clusters <- names(rhdf5::h5read(stab_path, cl_mb_prefix))
    }, error = function(e) {
        stop(paste0("The provided stable_clustering_method: ", stable_clustering_method, " is not available in the app."))
    })

    df_list <- lapply(available_n_clusters, function(k) {
        mb <- factor(as.integer(rhdf5::h5read(stab_path, paste0(cl_mb_prefix, "/", k))))
        ecc <- as.numeric(rhdf5::h5read(
            stab_path,
            paste0(cl_ecc_prefix, sprintf("/%06d;%s", as.integer(k), stable_clustering_method))
        ))
        ecc_order <- as.numeric(rhdf5::h5read(
            stab_path,
            paste0(cl_ecc_prefix, sprintf("_order/%06d;%s", as.integer(k), stable_clustering_method))
        ))

        temp_df <- data.frame(mb, ecc[ecc_order])
        colnames(temp_df) <- c(paste0("stable_", k, "_clusters"), paste0("ecc_", k))
        return(temp_df)
    })

    return(do.call(cbind, df_list))
}

get_metadata_from_clustassess_app <- function(app_folder) {
    metadata_df <- readRDS(file.path(app_folder, "metadata.rds"))$metadata
    metadata_values <- colnames(metadata_df)
    metadata_values[which(metadata_values == "sample_name")] <- "sample_names"
    colnames(metadata_df) <- metadata_values

    return(metadata_df)
}

get_expression_matrix_from_clustassess_app <- function(app_folder,
                                                       stable_feature_type,
                                                       stable_feature_set_size,
                                                       use_all_genes = FALSE) {
    expr_path <- file.path(app_folder, "expression.h5")
    stab_path <- file.path(app_folder, "stability.h5")
    if (!file.exists(expr_path)) {
        stop(paste0("The expression.h5 file does not exist in the provided app_folder: ", app_folder))
    }

    require_optional_packages("rhdf5", "get_expression_matrix_from_clustassess_app()")
    available_configs <- rhdf5::h5read(stab_path, "feature_ordering/stable")
    available_ftypes <- names(available_configs)

    if (!stable_feature_type %in% available_ftypes) {
        stop(paste0("The provided stable_feature_type: ", stable_feature_type, " is not available in the app.\nAvailable options: ", paste(available_ftypes, collapse = ", ")))
    }

    available_fsizes <- available_configs[[stable_feature_type]]

    if (!stable_feature_set_size %in% available_fsizes) {
        stop(paste0("The provided stable_feature_set_size: ", stable_feature_set_size, " is not available in the app.\nAvailable options: ", paste(available_fsizes, collapse = ", ")))
    }

    gene_names <- as.character(rhdf5::h5read(expr_path, "genes"))

    if (!use_all_genes) {
        used_genes <- as.character(rhdf5::h5read(stab_path, paste0(stable_feature_type, "/feature_list")))
        used_genes <- used_genes[seq_len(as.integer(stable_feature_set_size))]
        row_idx <- match(used_genes, gene_names)
        if (anyNA(row_idx)) {
            missing_genes <- used_genes[is.na(row_idx)]
            stop(paste0(
                "Some requested genes were not found in expression.h5: ",
                paste(utils::head(missing_genes, 5), collapse = ", ")
            ))
        }
        unique_idx <- sort(unique(row_idx))
        expr_matrix <- rhdf5::h5read(
            expr_path,
            "expression_matrix",
            index = list(unique_idx, NULL)
        )
        expr_matrix <- expr_matrix[match(row_idx, unique_idx), , drop = FALSE]
        gc()
        gene_names <- used_genes
    } else {
        expr_matrix <- rhdf5::h5read(expr_path, "expression_matrix")
    }

    rownames(expr_matrix) <- gene_names
    colnames(expr_matrix) <- as.character(rhdf5::h5read(expr_path, "cells"))

    return(expr_matrix)
}

get_info_from_clustassess_app <- function(app_folder,
                                          info_type = c("expression_matrix", "metadata", "dim_reduction", "clusters"),
                                          stable_feature_type,
                                          stable_feature_set_size,
                                          stable_clustering_method,
                                          stable_n_clusters = NULL,
                                          dim_type = c("pca", "umap"),
                                          dim_key = "PC_",
                                          use_all_genes = FALSE) {
    info_type <- info_type[1]
    if (!(info_type %in% c("expression_matrix", "metadata", "dim_reduction", "clusters"))) {
        stop(paste0("The provided info_type: ", info_type, " is not available."))
    }

    if (info_type == "expression_matrix") {
        return(get_expression_matrix_from_clustassess_app(
            app_folder,
            stable_feature_type,
            stable_feature_set_size,
            use_all_genes
        ))
    }

    if (info_type == "dim_reduction") {
        return(get_dim_reduction_from_clustassess_app(
            app_folder,
            dim_type,
            dim_key,
            stable_feature_type,
            stable_feature_set_size
        ))
    }

    clusters_df <- get_clusters_from_clustassess_app(
        app_folder,
        stable_feature_type,
        stable_feature_set_size,
        stable_clustering_method
    )

    if (info_type == "clusters") {
        return(clusters_df)
    }

    metadata_df <- get_metadata_from_clustassess_app(app_folder)
    expr_cells <- as.character(rhdf5::h5read(file.path(app_folder, "expression.h5"), "cells"))
    metadata_df <- align_cell_table(metadata_df, expr_cells, "metadata.rds")

    if (is.null(stable_n_clusters)) {
        for (col_name in colnames(clusters_df)) {
            metadata_df[[col_name]] <- clusters_df[[col_name]]
        }
        return(metadata_df)
    }

    stable_n_clusters <- as.character(stable_n_clusters)
    present_k <- character(0)
    for (k in stable_n_clusters) {
        col_name <- paste0("stable_", k, "_clusters")
        ecc_col_name <- paste0("ecc_", k)
        if (!(col_name %in% colnames(clusters_df))) {
            metadata_df[[col_name]] <- NULL
            metadata_df[[ecc_col_name]] <- NULL
            next
        }
        present_k <- c(present_k, k)
        metadata_df[[col_name]] <- clusters_df[[col_name]]
        metadata_df[[ecc_col_name]] <- clusters_df[[ecc_col_name]]
    }
    if (length(unique(present_k)) != length(unique(stable_n_clusters))) {
        warning(paste0(
            "Only the n clusters of ",
            paste(unique(present_k), collapse = " "),
            " are obtained for the provided configuration."
        ))
    }

    return(metadata_df)
}

align_cell_table <- function(obj, cell_names, label) {
    if (nrow(obj) != length(cell_names)) {
        stop(paste0(
            "The number of rows in ", label,
            " should be equal to the number of cells in normalized_expression_matrix"
        ))
    }
    has_explicit <- if (is.data.frame(obj)) {
        .row_names_info(obj, 1L) > 0L
    } else {
        !is.null(rownames(obj))
    }
    if (!is.null(cell_names) && has_explicit) {
        obj_names <- rownames(obj)
        if (anyNA(obj_names) || anyDuplicated(obj_names)) {
            stop(paste0(label, " rownames must be unique and non-missing."))
        }
        if (anyNA(cell_names) || anyDuplicated(cell_names)) {
            stop("normalized_expression_matrix colnames must be unique and non-missing.")
        }
        idx <- match(cell_names, obj_names)
        if (anyNA(idx)) {
            stop(paste0(label, " rownames do not match normalized_expression_matrix cell names."))
        }
        obj <- obj[idx, , drop = FALSE]
    }
    rownames(obj) <- cell_names
    obj
}

#' Create monocle object
#'
#' @description Use a normalized expression matrix and, potentially, an already
#' generated PCA / UMAP embedding, to create a Monocle object.
#'
#' @param normalized_expression_matrix The normalized expression matrix
#' having genes on rows and cells on columns.
#' @param count_matrix The count matrix having genes on rows and cells on
#' columns. If NULL, the normalized_expression_matrix will be used.
#' @param pca_embedding The PCA embedding of the expression matrix. If NULL, the
#' pca will be created using the `monocle3` package (default parameters).
#' @param umap_embedding The UMAP embedding of the expression matrix. If NULL, the
#' umap will be created using the `monocle3` package (default parameters).
#' @param metadata_df The metadata dataframe having the cell names as rownames.
#' If NULL, a dataframe with a single column named `identical_ident` will be
#' created.
#'
#' @return A Monocle object of the expression matrix, having the stable number
#' of clusters identified by ClustAssess.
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
#' # uncomment to create the monocle object
#' mon_obj <- create_monocle_default(
#'     normalized_expression_matrix = expr_matrix,
#'     pca_emb = NULL,
#'     umap_emb = NULL,
#'     metadata_df = NULL
#' )
#' }
create_monocle_default <- function(normalized_expression_matrix,
                                   count_matrix = NULL,
                                   pca_embedding = NULL,
                                   umap_embedding = NULL,
                                   metadata_df = NULL) {
    require_optional_packages("monocle3", "create_monocle_default()")
    if (is.null(count_matrix)) {
        count_matrix <- normalized_expression_matrix
    } else {
        count_matrix <- count_matrix[rownames(normalized_expression_matrix), colnames(normalized_expression_matrix), drop = FALSE]
    }

    # check if normalized expression matrix is sparse
    if (!inherits(normalized_expression_matrix, "dgCMatrix")) {
        normalized_expression_matrix <- as_dgc_matrix(normalized_expression_matrix)
        gc()
    }

    gene_names <- rownames(normalized_expression_matrix)
    cell_names <- colnames(normalized_expression_matrix)

    if (is.null(metadata_df)) {
        metadata_df <- data.frame(
            one_level = rep("one", ncol(normalized_expression_matrix)),
            row.names = cell_names
        )
    } else {
        metadata_df <- align_cell_table(metadata_df, cell_names, "metadata_df")
    }

    monocle_cds <- monocle3::new_cell_data_set(
        expression_data = count_matrix,
        cell_metadata = metadata_df,
        gene_metadata = data.frame("gene_short_name" = gene_names, row.names = gene_names)
    )

    monocle_cds <- monocle3::preprocess_cds(
        cds = monocle_cds,
        num_dim = ifelse(is.null(pca_embedding), 30, ncol(pca_embedding)),
        norm_method = "none",
        scaling = FALSE
    )

    monocle_cds@assays@data$normalized_data <- normalized_expression_matrix

    if (!is.null(pca_embedding)) {
        pca_embedding <- as_umap_embedding_matrix(align_cell_table(pca_embedding, cell_names, "pca_embedding"))
        colnames(pca_embedding) <- paste0("PC_", seq_len(ncol(pca_embedding)))
        monocle_cds@int_colData$reducedDims$PCA <- pca_embedding
    }

    if (!is.null(umap_embedding)) {
        umap_embedding <- as_umap_embedding_matrix(align_cell_table(umap_embedding, cell_names, "umap_embedding"))
        colnames(umap_embedding) <- paste0("UMAP_", seq_len(ncol(umap_embedding)))
        monocle_cds@int_colData$reducedDims$UMAP <- umap_embedding
    } else {
        monocle_cds <- monocle3::reduce_dimension(
            cds = monocle_cds,
            reduction_method = "UMAP",
            umap.n_neighbors = 25,
            umap.min_dist = 0.3,
            umap.metric = "cosine"
        )
    }

    return(monocle_cds)
}

#' Create monocle object from a ClustAssess object
#'
#' @description Use the object generated using the ClustAssess
#' `automatic_stability_assessment` function to create a Monocle object
#' which has the stable number of clusters.
#'
#' @param normalized_expression_matrix The normalized expression matrix
#' having genes on rows and cells on columns.
#' @param count_matrix The count matrix having genes on rows and cells on
#' columns. If NULL, the normalized_expression_matrix will be used.
#' @param clustassess_object The output of the `automatic_stability_assessment`.
#' @param metadata_df The metadata dataframe having the cell names as rownames.
#' If NULL, a dataframe with a single column named `identical_ident` will be
#' created.
#' @param stable_feature_type The feature type which leads to stable clusters.
#' @param stable_feature_set_size The feature size which leads to stable
#' clusters.
#' @param stable_clustering_method The clustering method which leads to stable
#' clusters.
#' @param stable_n_clusters The number of clusters that are stable. If NULL,
#' all the clusters will be provided. Defaults to `NULL`.
#' @param use_all_genes A boolean value indicating if the expression matrix
#' should be truncated to the genes used in the stability assessment. Defaults
#' to `FALSE`.
#'
#' @return A Monocle object of the expression matrix, having the stable number
#' of clusters identified by ClustAssess.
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
#'         # from the default values to ensure that the function
#'         # will run under 5 seconds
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
#'
#' # uncomment to create the monocle object
#' # mon_obj <- create_monocle_from_clustassess(
#' #     normalized_expression_matrix = expr_matrix,
#' #     clustassess_object = autom_object,
#' #     metadata = NULL,
#' #     stable_feature_type = "set1",
#' #     stable_feature_set_size = "5",
#' #     stable_clustering_method = "Louvain"
#' # )
#' }
create_monocle_from_clustassess <- function(normalized_expression_matrix,
                                            count_matrix = NULL,
                                            clustassess_object,
                                            metadata_df,
                                            stable_feature_type,
                                            stable_feature_set_size,
                                            stable_clustering_method,
                                            stable_n_clusters = NULL,
                                            use_all_genes = FALSE) {
    gene_names <- rownames(normalized_expression_matrix)
    cell_names <- colnames(normalized_expression_matrix)

    if (is.null(gene_names)) {
        stop("The expression matrix should contain gene names as rownames.")
    }

    if (is.null(cell_names)) {
        stop("The expression matrix should contain cell names as colnames.")
    }

    if (!use_all_genes) {
        used_genes <- clustassess_object[[stable_feature_type]]$feature_list[seq_len(as.integer(stable_feature_set_size))]
        normalized_expression_matrix <- normalized_expression_matrix[used_genes, , drop = FALSE]
        if (!is.null(count_matrix)) {
            count_matrix <- count_matrix[used_genes, , drop = FALSE]
        }

        gene_names <- used_genes
    }

    clustassess_object <- clustassess_object[[stable_feature_type]][[as.character(stable_feature_set_size)]]
    gc()
    available_n_clusters <- names(clustassess_object$clustering_stability$split_by_k[[stable_clustering_method]])

    unavailable_k <- character(0)
    if (is.null(stable_n_clusters)) {
        stable_n_clusters <- available_n_clusters
    } else {
        stable_n_clusters <- as.character(stable_n_clusters)
        which_present <- which(available_n_clusters %in% stable_n_clusters)
        unavailable_k <- setdiff(unique(stable_n_clusters), available_n_clusters)

        if (length(which_present) != length(unique(stable_n_clusters))) {
            warning(paste0("Only the n clusters of ", paste(available_n_clusters[which_present], collapse = " "), " are obtained for the provided configuration."))
        }

        stable_n_clusters <- available_n_clusters[which_present]
    }

    if (!is.data.frame(metadata_df) || nrow(metadata_df) == 0) {
        metadata_df <- data.frame(
            one_level = rep(1, length(cell_names)),
            row.names = cell_names
        )
    } else {
        metadata_values <- colnames(metadata_df)
        metadata_values[which(metadata_values == "sample_name")] <- "sample_names"
        colnames(metadata_df) <- metadata_values
        metadata_df <- align_cell_table(metadata_df, cell_names, "metadata_df")
        for (k_miss in unavailable_k) {
            metadata_df[[paste0("stable_", k_miss, "_clusters")]] <- NULL
            metadata_df[[paste0("ecc_", k_miss)]] <- NULL
        }
    }

    ca_perm <- seq_along(cell_names)
    ca_ref_cells <- if (!is.null(rownames(clustassess_object$pca))) {
        rownames(clustassess_object$pca)
    } else if (!is.null(rownames(clustassess_object$umap))) {
        rownames(clustassess_object$umap)
    } else if (!is.null(rownames(clustassess_object$adj_matrix))) {
        rownames(clustassess_object$adj_matrix)
    } else {
        NULL
    }
    if (!is.null(ca_ref_cells)) {
        validate_cell_ids(ca_ref_cells, "clustassess_object cell names")
        ca_perm <- match(cell_names, ca_ref_cells)
        if (anyNA(ca_perm)) {
            stop("clustassess_object cell names do not match normalized_expression_matrix colnames.")
        }
    }

    pca_aligned <- if (!is.null(clustassess_object$pca)) {
        align_embedding_to_cells(clustassess_object$pca, cell_names, "clustassess_object$pca")
    } else {
        NULL
    }
    umap_aligned <- if (!is.null(clustassess_object$umap)) {
        align_embedding_to_cells(clustassess_object$umap, cell_names, "clustassess_object$umap")
    } else {
        NULL
    }

    align_named_cell_vector <- function(vec, expected_cells, fallback_perm, label) {
        if (length(vec) != length(expected_cells)) {
            stop(paste0(label, " length must match ncol(normalized_expression_matrix)."))
        }
        vec_names <- names(vec)
        if (!is.null(vec_names)) {
            validate_cell_ids(vec_names, paste0(label, " names"))
            idx <- match(expected_cells, vec_names)
            if (anyNA(idx)) {
                stop(paste0(label, " names do not match normalized_expression_matrix colnames."))
            }
            return(vec[idx])
        }
        vec[fallback_perm]
    }

    for (k in stable_n_clusters) {
        mb_vec <- clustassess_object$clustering_stability$split_by_k[[stable_clustering_method]][[k]]$partitions[[1]]$mb
        ecc_vec <- clustassess_object$clustering_stability$split_by_k[[stable_clustering_method]][[k]]$ecc
        mb_aligned <- align_named_cell_vector(mb_vec, cell_names, ca_perm, paste0("stable_", k, "_clusters"))
        ecc_aligned <- align_named_cell_vector(ecc_vec, cell_names, ca_perm, paste0("ecc_", k))
        metadata_df[[paste0("stable_", k, "_clusters")]] <- factor(mb_aligned)
        metadata_df[[paste0("ecc_", k)]] <- ecc_aligned
    }

    return(create_monocle_default(
        normalized_expression_matrix,
        count_matrix,
        pca_aligned,
        umap_aligned,
        metadata_df
    ))
}

#' Create monocle object from a ClustAssess shiny app
#'
#' @description Use the files generated in the ClustAssess app to create a
#' Monocle object which has the stable number of clusters.
#'
#' @param app_folder Path pointing to the folder containing a ClustAssess app.
#' @param stable_feature_type The feature type which leads to stable clusters.
#' @param stable_feature_set_size The feature size which leads to stable
#' clusters.
#' @param stable_clustering_method The clustering method which leads to stable
#' clusters.
#' @param stable_n_clusters The number of clusters that are stable. If NULL,
#' all the clusters will be provided. Defaults to `NULL`.
#' @param use_all_genes A boolean value indicating if the expression matrix
#' should be truncated to the genes used in the stability assessment. Defaults
#' to `FALSE`.
#' @param nrows_chunk The size of the chunk (in number of rows) to read from
#' the expression.h5 file to form the sparse matrix. Defaults to 1000.
#' @param refresh_interval The periodicity of chunks reading prior to running
#' the garbage collector. Defaults to 1 iteration. 
#'
#' @return A Monocle object of the expression matrix, having the stable number
#' of clusters identified by ClustAssess.
#'
#' @export
create_monocle_from_clustassess_app <- function(app_folder,
                                                stable_feature_type,
                                                stable_feature_set_size,
                                                stable_clustering_method,
                                                stable_n_clusters = NULL,
                                                use_all_genes = FALSE,
                                                nrows_chunk = 1000,
                                                refresh_interval = 1) {
    if (!dir.exists(app_folder)) {
        stop(paste0("The provided app_folder: ", app_folder, " does not exist."))
    }

    require_optional_packages("rhdf5", "create_monocle_from_clustassess_app()")
    expr_path <- file.path(app_folder, "expression.h5")
    stab_path <- file.path(app_folder, "stability.h5")
    gene_names <- as.character(rhdf5::h5read(expr_path, "genes"))
    cell_names <- as.character(rhdf5::h5read(expr_path, "cells"))
    if ("cells" %in% rhdf5::h5ls(stab_path)$name) {
        stab_cells <- as.character(rhdf5::h5read(stab_path, "cells"))
        if (!identical(stab_cells, cell_names)) {
            stop("Cell ordering in stability.h5 does not match expression.h5.")
        }
    }

    expr_matrix <- read_sparse_matrix_from_app(app_folder, nrows_chunk, refresh_interval)

    available_configs <- rhdf5::h5read(stab_path, "feature_ordering/stable")
    available_ftypes <- names(available_configs)

    if (!stable_feature_type %in% available_ftypes) {
        stop(paste0("The provided stable_feature_type: ", stable_feature_type, " is not available in the app.\nAvailable options: ", paste(available_ftypes, collapse = ", ")))
    }

    available_fsizes <- available_configs[[stable_feature_type]]

    if (!stable_feature_set_size %in% available_fsizes) {
        stop(paste0("The provided stable_feature_set_size: ", stable_feature_set_size, " is not available in the app.\nAvailable options: ", paste(available_fsizes, collapse = ", ")))
    }
 
    if (!use_all_genes) {
        used_genes <- as.character(rhdf5::h5read(stab_path, paste0(stable_feature_type, "/feature_list")))
        used_genes <- used_genes[seq_len(as.integer(stable_feature_set_size))]
        missing_genes <- setdiff(used_genes, rownames(expr_matrix))
        if (length(missing_genes) > 0L) {
            stop(paste0(
                "Some requested genes were not found in expression.h5: ",
                paste(utils::head(missing_genes, 5), collapse = ", ")
            ))
        }
        expr_matrix <- expr_matrix[used_genes, , drop = FALSE]
        gc()
        gene_names <- used_genes
    }

    prefix <- paste0(stable_feature_type, "/", stable_feature_set_size)
    cl_mb_prefix <- paste0(prefix, "/clustering_stability/split_by_k/mbs/", stable_clustering_method)
    cl_ecc_prefix <- paste0(prefix, "/clustering_stability/split_by_k/ecc")
    metadata_df <- readRDS(file.path(app_folder, "metadata.rds"))$metadata
    metadata_df <- align_cell_table(metadata_df, colnames(expr_matrix), "metadata.rds")

    tryCatch({
        available_n_clusters <- names(rhdf5::h5read(stab_path, cl_mb_prefix))

    }, error = function(e) {
        stop(paste0("The provided stable_clustering_method: ", stable_clustering_method, " is not available in the app."))
    })

    unavailable_k <- character(0)
    if (is.null(stable_n_clusters)) {
        stable_n_clusters <- available_n_clusters
    } else {
        stable_n_clusters <- as.character(stable_n_clusters)
        which_present <- which(available_n_clusters %in% stable_n_clusters)
        unavailable_k <- setdiff(unique(stable_n_clusters), available_n_clusters)

        if (length(which_present) != length(unique(stable_n_clusters))) {
            warning(paste0("Only the n clusters of ", paste(available_n_clusters[which_present], collapse = " "), " are obtained for the provided configuration."))
        }

        stable_n_clusters <- available_n_clusters[which_present]
    }

    metadata_values <- colnames(metadata_df)
    metadata_values[which(metadata_values == "sample_name")] <- "sample_names"
    colnames(metadata_df) <- metadata_values
    for (k_miss in unavailable_k) {
        metadata_df[[paste0("stable_", k_miss, "_clusters")]] <- NULL
        metadata_df[[paste0("ecc_", k_miss)]] <- NULL
    }

    for (k in stable_n_clusters) {
        metadata_df[[paste0("stable_", k, "_clusters")]] <- factor(as.integer(rhdf5::h5read(stab_path, paste0(cl_mb_prefix, "/", k))))
        ecc <- as.numeric(rhdf5::h5read(
            stab_path,
            paste0(cl_ecc_prefix, sprintf("/%06d;%s", as.integer(k), stable_clustering_method))
        ))
        ecc_order <- as.numeric(rhdf5::h5read(
            stab_path,
            paste0(cl_ecc_prefix, sprintf("_order/%06d;%s", as.integer(k), stable_clustering_method))
        ))
        metadata_df[[paste0("ecc_", k)]] <- ecc[ecc_order]
    }

    return(create_monocle_default(
        expr_matrix,
        NULL,
        rhdf5::h5read(stab_path, paste0(prefix, "/pca")),
        rhdf5::h5read(stab_path, paste0(prefix, "/umap")),
        metadata_df
    ))
}

# TODO create this funciton
update_seurat_object <- function(original_seurat_object,
                                 clustassess_object,
                                 stable_feature_type,
                                 stable_feature_set_size,
                                 stable_clustering_method,
                                 stable_n_clusters,
                                 seurat_assay = "SCT") {


}

#' Create Seurat object
#'
#' @description Use a normalized expression matrix and, potentially, an already
#' generated PCA / UMAP embedding, to create a Seurat object.
#'
#' @param normalized_expression_matrix The normalized expression matrix
#' having genes on rows and cells on columns.
#' @param count_matrix The count matrix having genes on rows and cells on
#' columns. If NULL, the normalized_expression_matrix will be used.
#' @param pca_embedding The PCA embedding of the expression matrix. If NULL, the
#' pca will be created using the `Seurat` package (default parameters).
#' @param umap_embedding The UMAP embedding of the expression matrix. If NULL, the
#' umap will be created using the `Seurat` package (default parameters).
#' @param metadata_df The metadata dataframe having the cell names as rownames.
#' If NULL, a dataframe with a single column named `identical_ident` will be
#' created.
#' @param verbose Set the level of verbosity of the Seurat functions. Defaults
#' to `FALSE`.
#'
#' @return A Seurat object of the expression matrix, having the stable number
#' of clusters identified by ClustAssess.
#'
#' @export
create_seurat_object_default <- function(normalized_expression_matrix,
                                         count_matrix = NULL,
                                         pca_embedding = NULL,
                                         umap_embedding = NULL,
                                         metadata_df = NULL,
                                         verbose = FALSE) {
    if (!inherits(normalized_expression_matrix, "dgCMatrix")) {
        normalized_expression_matrix <- as_dgc_matrix(normalized_expression_matrix)
    }

    if (is.null(count_matrix)) {
        if (length(normalized_expression_matrix@x) > 0L && min(normalized_expression_matrix@x) < 0) {
            stop("normalized_expression_matrix contains negative values; provide an explicit non-negative count_matrix.")
        }
        count_matrix <- normalized_expression_matrix
    } else {
        count_matrix <- count_matrix[rownames(normalized_expression_matrix), colnames(normalized_expression_matrix), drop = FALSE]
    }

    cell_names <- colnames(normalized_expression_matrix)
    orig_features <- rownames(normalized_expression_matrix)
    if (!is.null(orig_features)) {
        seurat_features <- gsub("_", "-", orig_features, fixed = TRUE)
        if (anyDuplicated(seurat_features)) {
            dup_feats <- unique(seurat_features[duplicated(seurat_features)])
            stop(paste0(
                "Feature names collide after Seurat's '_' to '-' normalization: ",
                paste(utils::head(dup_feats, 5), collapse = ", ")
            ))
        }
        rownames(normalized_expression_matrix) <- seurat_features
        rownames(count_matrix) <- seurat_features
    }

    if (is.null(metadata_df)) {
        metadata_df <- data.frame(
            one_level = rep("one", ncol(normalized_expression_matrix)),
            row.names = cell_names
        )
    } else {
        metadata_df <- align_cell_table(metadata_df, cell_names, "metadata_df")
    }

    seurat_obj <- Seurat::CreateSeuratObject(
        counts = count_matrix,
        meta.data = metadata_df
    )

    seurat_obj <- Seurat::NormalizeData(seurat_obj, verbose = verbose)
    if (nrow(seurat_obj) != nrow(normalized_expression_matrix) ||
        ncol(seurat_obj) != ncol(normalized_expression_matrix) ||
        !identical(rownames(seurat_obj), rownames(normalized_expression_matrix)) ||
        !identical(colnames(seurat_obj), colnames(normalized_expression_matrix))) {
        stop("Created Seurat object dimnames do not match normalized_expression_matrix.")
    }
    SeuratObject::LayerData(seurat_obj, assay = "RNA", layer = "data") <- normalized_expression_matrix
    seurat_obj <- Seurat::ScaleData(seurat_obj, verbose = verbose)
    seurat_obj <- Seurat::FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000, verbose = verbose)

    if (!is.null(pca_embedding)) {
        pca_embedding <- as_umap_embedding_matrix(align_cell_table(pca_embedding, cell_names, "pca_embedding"))
        rownames(pca_embedding) <- colnames(seurat_obj)
        colnames(pca_embedding) <- paste0("PC_", seq_len(ncol(pca_embedding)))
        seurat_obj$pca <- SeuratObject::CreateDimReducObject(
            embedding = pca_embedding,
            key = "PC_",
            assay = "RNA"
        )
        npcs <- ncol(pca_embedding)
    } else {
        npcs <- max(1L, min(30L, ncol(normalized_expression_matrix) %/% 2L))
        seurat_obj <- Seurat::RunPCA(seurat_obj, npcs = npcs, verbose = verbose)
        npcs <- ncol(Seurat::Embeddings(seurat_obj, "pca"))
    }

    if (!is.null(umap_embedding)) {
        umap_embedding <- as_umap_embedding_matrix(align_cell_table(umap_embedding, cell_names, "umap_embedding"))
        rownames(umap_embedding) <- colnames(seurat_obj)
        colnames(umap_embedding) <- paste0("UMAP_", seq_len(ncol(umap_embedding)))
        seurat_obj$umap <- SeuratObject::CreateDimReducObject(
            embedding = umap_embedding,
            key = "UMAP_",
            assay = "RNA"
        )
    } else {
        n_umap_neigh <- max(2L, min(30L, ncol(seurat_obj) - 1L))
        seurat_obj <- Seurat::RunUMAP(
            seurat_obj,
            reduction = "pca",
            dims = seq_len(npcs),
            n.neighbors = n_umap_neigh,
            verbose = verbose
        )
    }

    return(seurat_obj)
}

#' Create Seurat object from a ClustAssess shiny app
#'
#' @description Use the files generated in the ClustAssess app to create a
#' Seurat object which has the stable number of clusters.
#'
#' @param app_folder Path pointing to the folder containing a ClustAssess app.
#' @param stable_feature_type The feature type which leads to stable clusters.
#' @param stable_feature_set_size The feature size which leads to stable
#' clusters.
#' @param stable_clustering_method The clustering method which leads to stable
#' clusters.
#' @param stable_n_clusters The number of clusters that are stable. If NULL,
#' all the clusters will be provided. Defaults to `NULL`.
#' @param use_all_genes A boolean value indicating if the expression matrix
#' should be truncated to the genes used in the stability assessment. Defaults
#' to `FALSE`.
#'
#' @return A Seurat object of the expression matrix, having the stable number
#' of clusters identified by ClustAssess.
#'
#' @export
create_seurat_object_from_clustassess_app <- function(app_folder,
                                                      stable_feature_type,
                                                      stable_feature_set_size,
                                                      stable_clustering_method,
                                                      stable_n_clusters = NULL,
                                                      use_all_genes = FALSE) {
    create_seurat_object_default(
        normalized_expression_matrix = get_info_from_clustassess_app(
            app_folder,
            info_type = "expression_matrix",
            stable_feature_type = stable_feature_type,
            stable_feature_set_size = stable_feature_set_size,
            stable_clustering_method = stable_clustering_method,
            stable_n_clusters = stable_n_clusters,
            use_all_genes = use_all_genes
        ),
        pca_embedding = get_info_from_clustassess_app(
            app_folder,
            info_type = "dim_reduction",
            dim_type = "pca",
            dim_key = "PC_",
            stable_feature_type = stable_feature_type,
            stable_feature_set_size = stable_feature_set_size,
            stable_clustering_method = stable_clustering_method,
            stable_n_clusters = stable_n_clusters
        ),
        umap_embedding = get_info_from_clustassess_app(
            app_folder,
            info_type = "dim_reduction",
            dim_type = "umap",
            dim_key = "UMAP_",
            stable_feature_type = stable_feature_type,
            stable_feature_set_size = stable_feature_set_size,
            stable_clustering_method = stable_clustering_method,
            stable_n_clusters = stable_n_clusters
        ),
        metadata_df = get_info_from_clustassess_app(
            app_folder,
            info_type = "metadata",
            stable_feature_type = stable_feature_type,
            stable_feature_set_size = stable_feature_set_size,
            stable_clustering_method = stable_clustering_method,
            stable_n_clusters = stable_n_clusters
        )
    )
}
