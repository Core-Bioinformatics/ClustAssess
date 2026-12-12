# BUG the app doesn't work fully on Windows - check the problems
ppi <- 72
single_color <- "#025147"
generate_colours <- function(n_unique_values, qualpalr_colorspace, single_color = "#017c6b") {
    if (n_unique_values > 500) {
        warning("Number of unique values is too high for visualisation. The metadata column will not be shown in the ShinyApp.")
        return(NULL)
    }

    # if (n_unique_values > 99) {
        # return(sample(grDevices::colors(distinct = TRUE), n_unique_values))
    # }

    if (n_unique_values > 1) {
        return(qualpalr::qualpal(n_unique_values, colorspace = qualpalr_colorspace)$hex)
    }

    single_color
}

# The rows of `expression_matrix` (dense or sparse) whose variance is above
# `threshold`, as a dense matrix with their names, read `chunk_size` rows at a
# time. A chunk of one row stays a matrix of one row: a matrix with one row
# more than a multiple of `chunk_size` has such a last chunk.
dense_rows_above_variance <- function(expression_matrix, chunk_size, threshold) {
    num_rows <- nrow(expression_matrix)
    num_chunks <- ceiling(num_rows / chunk_size)
    dense_chunks <- lapply(seq_len(num_chunks), function(i) {
        start_row <- (i - 1) * chunk_size + 1
        end_row <- min(i * chunk_size, num_rows)
        chunk_matrix <- as.matrix(expression_matrix[start_row:end_row, , drop = FALSE])
        gene_vars <- matrixStats::rowVars(chunk_matrix)
        # filter by var threshold
        mask <- !is.na(gene_vars) & (gene_vars > threshold)
        if (sum(mask) == 0L) {
            return(NULL)
        }
        return(chunk_matrix[mask, , drop = FALSE])
    })

    dense_chunks <- dense_chunks[!vapply(dense_chunks, is.null, logical(1))]
    if (length(dense_chunks) == 0L) {
        stop("No genes have variance strictly above gene_variance_threshold.")
    }
    print("merging chunks")
    do.call(rbind, dense_chunks)
}

#' Write the objects for the ClustAssess ShinyApp
#'
#' @description Given the output of the ClustAssess pipeline, the expression matrix
#' and the metadata, this function creates the files needed for the ClustAssess
#' ShinyApp. The files are written in the project_folder and are the following:
#' - metadata.rds: the metadata file
#' - stability.h5: contains the stability results
#' - expression.h5: contains the expression matrix and the rank matrix
#'
#' @param clustassess_object The output of the ClustAssess automatic pipeline
#' @param expression_matrix The expression matrix
#' @param metadata The metadata
#' @param project_folder The folder where the files will be written
#' @param compression_level The compression level for the h5 files (See `rhdf5::h5createFile`` for more details)
#' @param chunk_size The chunk size for the rank matrix (See `rhdf5::h5createDataset` for more details)
#' @param gene_variance_threshold The threshold for the gene variance; genes with variance below this threshold will be removed
#' @param summary_function The function used for summarizing the stability values; the default is `median`
#' @param qualpalr_colorspace The colorspace used for generating the colors; we use the default as defined in the `qualpalr` package
#'
#' @return NULL (the files are written in the project_folder)
#'
#' @export
write_objects <- function(clustassess_object,
                          expression_matrix,
                          metadata,
                          project_folder = ".",
                          compression_level = 6,
                          chunk_size = 100,
                          gene_variance_threshold = 0,
                          summary_function = stats::median,
                          qualpalr_colorspace = list(h = c(0, 360), s = c(0.1, 0.5), l = c(0.6, 0.85))) {
    metadata_file_name <- file.path(project_folder, "metadata.rds")
    stability_file_name <- file.path(project_folder, "stability.h5")
    expr_file_name <- file.path(project_folder, "expression.h5")

    if (file.exists(expr_file_name)) {
        stop(glue::glue("File {expr_file_name} already exists!"))
    }

    if (file.exists(stability_file_name)) {
        stop(glue::glue("File {stability_file_name} already exists!"))
    }

    if (file.exists(metadata_file_name)) {
        stop(glue::glue("File {metadata_file_name} already exists!"))
    }

    # metadata file
    print(glue::glue("[{Sys.time()}] Writing the metadata"))
    if (is.null(metadata)) {
        metadata <- data.frame(
            one_level = rep("one_level", ncol(expression_matrix)),
            row.names = colnames(expression_matrix)
        )
    } else {
        if (nrow(metadata) != ncol(expression_matrix)) {
            stop("The number of rows in metadata must equal ncol(expression_matrix).")
        }
        cell_names <- colnames(expression_matrix)
        if (!is.null(cell_names) && .row_names_info(metadata, 1L) > 0L) {
            mtd_names <- rownames(metadata)
            if (anyNA(mtd_names) || anyDuplicated(mtd_names)) {
                stop("metadata rownames must be unique and non-missing.")
            }
            idx <- match(cell_names, mtd_names)
            if (anyNA(idx)) {
                stop("metadata rownames do not match expression_matrix cell names.")
            }
            metadata <- metadata[idx, , drop = FALSE]
        }
        metadata$one_level <- factor(rep("one_level", nrow(metadata)))
    }

    metadata_columns <- colnames(metadata)
    metadata_colors <- list()
    metadata_unique <- list()
    for (mtd_col in metadata_columns) {
        if (is.factor(metadata[, mtd_col])) {
            metadata[, mtd_col] <- as.character(metadata[, mtd_col])
            metadata[, mtd_col][is.na(metadata[, mtd_col])] <- "N/A"
            metadata[, mtd_col] <- factor(metadata[, mtd_col])
            metadata_unique[[mtd_col]] <- levels(metadata[, mtd_col])

            metadata_colors[[mtd_col]] <- generate_colours(length(metadata_unique[[mtd_col]]), qualpalr_colorspace)
            if (is.null(metadata_colors[[mtd_col]])) {
                metadata_unique[[mtd_col]] <- NULL
                metadata[, mtd_col] <- NULL
            }
        } else if (is.character(metadata[, mtd_col])) {
            metadata[, mtd_col][is.na(metadata[, mtd_col])] <- "N/A"
            metadata[, mtd_col] <- factor(metadata[, mtd_col])
            metadata_unique[[mtd_col]] <- levels(metadata[, mtd_col])

            metadata_colors[[mtd_col]] <- generate_colours(length(metadata_unique[[mtd_col]]), qualpalr_colorspace)
            if (is.null(metadata_colors[[mtd_col]])) {
                metadata_unique[[mtd_col]] <- NULL
                metadata[, mtd_col] <- NULL
            }
        } else if (is.logical(metadata[, mtd_col])) {
            metadata_unique[[mtd_col]] <- c(FALSE, TRUE)
            metadata_colors[[mtd_col]] <- qualpalr::qualpal(2, colorspace = qualpalr_colorspace)$hex
        }
    }

    saveRDS(
        list(
            metadata = metadata,
            metadata_colors = metadata_colors,
            metadata_unique = metadata_unique
        ),
        metadata_file_name
    )

    if (!is.null(clustassess_object)) {
        # establish the feature ordering (original and stable) and convert to data.table
        feature_ordering <- list(original = list(), stable = list(), original_incremental = list())
        resolution_values <- c()

        ftype_index <- 1
        nftypes <- length(clustassess_object$feature_stability$by_steps)
        unique_n_colors <- c(nftypes)

        clustassess_object$feature_stability$colours <- generate_colours(nftypes, qualpalr_colorspace)

        overall_by_step_list <- list()
        overall_incremental_list <- list()
        overall_summary_by_step_list <- list()
        overall_summary_incremental_list <- list()

        for (ftype in names(clustassess_object$feature_stability$by_steps)) {
            feature_ordering$original[[ftype]] <- names(clustassess_object$feature_stability$by_steps[[ftype]])
            fsize_names <- feature_ordering$original[[ftype]]
            upper_limit <- length(clustassess_object$feature_stability$incremental[[ftype]])

            ftype_by_step_chunks <- vector("list", length(fsize_names))
            ftype_summary_by_step_chunks <- vector("list", length(fsize_names))
            ftype_incremental_chunks <- if (upper_limit > 0L) vector("list", upper_limit) else list()
            ftype_summary_incremental_chunks <- if (upper_limit > 0L) vector("list", upper_limit) else list()

            for (fsize_index in seq_along(fsize_names)) {
                fsize <- fsize_names[fsize_index]
                res_names <- names(clustassess_object$feature_stability$by_steps[[ftype]][[fsize]])
                resolution_values <- union(resolution_values, res_names)

                summary_values_by_step <- numeric(length(res_names))
                res_by_step_chunks <- vector("list", length(res_names))
                if (fsize_index <= upper_limit) {
                    summary_values_incremental <- numeric(length(res_names))
                    res_incremental_chunks <- vector("list", length(res_names))
                }

                for (res_index in seq_along(res_names)) {
                    resval <- res_names[res_index]
                    ecc_by_step <- clustassess_object$feature_stability$by_steps[[ftype]][[fsize_index]][[resval]]$ecc
                    summary_values_by_step[res_index] <- summary_function(ecc_by_step)
                    res_by_step_chunks[[res_index]] <- data.frame(ecc = ecc_by_step, res = resval)

                    if (fsize_index <= upper_limit) {
                        ecc_incremental <- clustassess_object$feature_stability$incremental[[ftype]][[fsize_index]][[resval]]
                        summary_values_incremental[res_index] <- summary_function(ecc_incremental)
                        res_incremental_chunks[[res_index]] <- data.frame(ecc = ecc_incremental, res = resval)
                    }
                }

                size_dt_by_step <- do.call(rbind, res_by_step_chunks)
                size_dt_by_step[, "fsize"] <- fsize_index
                ftype_by_step_chunks[[fsize_index]] <- size_dt_by_step
                ftype_summary_by_step_chunks[[fsize_index]] <- data.frame(ecc = summary_values_by_step, fsize = fsize_index)

                if (fsize_index <= upper_limit) {
                    size_dt_incremental <- do.call(rbind, res_incremental_chunks)
                    size_dt_incremental[, "fsize"] <- fsize_index
                    ftype_incremental_chunks[[fsize_index]] <- size_dt_incremental
                    ftype_summary_incremental_chunks[[fsize_index]] <- data.frame(ecc = summary_values_incremental, fsize = fsize_index)
                }
            }

            ftype_dt_by_step <- do.call(rbind, ftype_by_step_chunks)
            ftype_summary_dt_by_step <- do.call(rbind, ftype_summary_by_step_chunks)
            ftype_dt_by_step[, "ftype"] <- ftype
            ftype_summary_dt_by_step[, "ftype"] <- ftype

            if (upper_limit > 0L) {
                ftype_dt_incremental <- do.call(rbind, ftype_incremental_chunks)
                ftype_summary_dt_incremental <- do.call(rbind, ftype_summary_incremental_chunks)
                ftype_dt_incremental[, "ftype"] <- ftype
                ftype_summary_dt_incremental[, "ftype"] <- ftype
            } else {
                ftype_dt_incremental <- data.frame(
                    ecc = numeric(0),
                    res = character(0),
                    fsize = integer(0),
                    ftype = character(0)
                )
                ftype_summary_dt_incremental <- data.frame(
                    ecc = numeric(0),
                    fsize = integer(0),
                    ftype = character(0)
                )
            }

            overall_by_step_list[[ftype_index]] <- ftype_dt_by_step
            overall_incremental_list[[ftype_index]] <- ftype_dt_incremental
            overall_summary_by_step_list[[ftype_index]] <- ftype_summary_dt_by_step
            overall_summary_incremental_list[[ftype_index]] <- ftype_summary_dt_incremental

            ftype_index <- ftype_index + 1
        }

        overall_dtable_by_step <- do.call(rbind, overall_by_step_list)
        overall_dtable_incremental <- do.call(rbind, overall_incremental_list)
        overall_summary_dt_by_step <- do.call(rbind, overall_summary_by_step_list)
        overall_summary_dt_incremental <- do.call(rbind, overall_summary_incremental_list)

        feature_ordering$resolution <- stringr::str_sort(resolution_values, numeric = TRUE)
        # split the data tables by resolution
        clustassess_object$feature_stability$by_steps <- lapply(feature_ordering$resolution, function(resval) {
            subdt <- overall_dtable_by_step %>% dplyr::filter(.data$res == resval)
            subdt$fsize <- factor(subdt$fsize)

            return(subdt)
        })
        names(clustassess_object$feature_stability$by_steps) <- feature_ordering$resolution

        if (nrow(overall_dtable_incremental) > 0L) {
            clustassess_object$feature_stability$incremental <- lapply(feature_ordering$resolution, function(resval) {
                subdt <- overall_dtable_incremental %>%
                    dplyr::filter(.data$res == resval) %>%
                    dplyr::arrange(.data$ecc)
                subdt$fsize <- factor(subdt$fsize)

                return(subdt)
            })
            names(clustassess_object$feature_stability$incremental) <- feature_ordering$resolution

            clustassess_object$feature_stability$overall <- list(
                by_step = overall_summary_dt_by_step,
                incremental = overall_summary_dt_incremental
            )
        } else {
            clustassess_object$feature_stability$incremental <- list()
            clustassess_object$feature_stability$overall <- list(
                by_step = overall_summary_dt_by_step
            )
        }

        # store the names and ordering of the stable feature sizes
        for (ftype in names(feature_ordering$original)) {
            nsteps <- length(clustassess_object[[ftype]]) - 1
            feature_ordering$stable[[ftype]] <- names(clustassess_object[[ftype]])[seq_len(nsteps)]

            n_orig <- length(feature_ordering$original[[ftype]])
            if (n_orig > 1L) {
                feature_ordering$original_incremental[[ftype]] <- paste(
                    feature_ordering$original[[ftype]][seq_len(n_orig - 1L)],
                    feature_ordering$original[[ftype]][seq.int(2L, n_orig)],
                    sep = "-"
                )
            } else {
                feature_ordering$original_incremental[[ftype]] <- character(0)
            }
        }

        # ---
        # create the clustering data tables
        # ecc_by_k_dt - columns: clustering method, k and ecc
        # ecc_by_res_dt - columns: clustering method, res and ecc
        for (ftype in names(feature_ordering$stable)) {
            for (fsize in feature_ordering$stable[[ftype]]) {
                # remove the adjacency matrix, not needed for the shiny app
                clustassess_object[[ftype]][[fsize]]$adj_matrix <- NULL
                mbs_list <- list()
                ecc_list <- list()
                ecc_list_by_res <- list()
                ecc_order_list <- list()
                ecc_order_list_by_res <- list()
                structure_list <- list()

                # remove the list of unecessary partitions
                cl_methods <- names(clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_k)
                by_res_summary_chunks <- list()
                by_k_summary_chunks <- list()
                by_res_idx <- 0L
                by_k_idx <- 0L

                for (cl_method in cl_methods) {
                    cl_method_index <- algorithm_names_mapping[[cl_method]]
                    # --- split by resolution ---
                    for (res in names(clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_resolution[[cl_method]])) {
                        # update the ecc lists for the boxplots
                        ecc <- clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_resolution[[cl_method]][[res]]$ecc
                        ecc_order <- order(ecc)
                        res_format <- sprintf("%.6f", as.numeric(res))
                        ecc_list_by_res[[paste(res_format, cl_method, sep = ";")]] <- ecc[ecc_order]
                        ecc_order_list_by_res[[paste(res_format, cl_method, sep = ";")]] <- Matrix::invPerm(ecc_order)

                        # create the summary table for the complex plot
                        for (n_clusters in names(clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_resolution[[cl_method]][[res]]$clusters)) {
                            by_res_idx <- by_res_idx + 1L
                            by_res_summary_chunks[[by_res_idx]] <- data.frame(
                                k = as.integer(n_clusters),
                                res = as.numeric(res),
                                cl_method = cl_method,
                                first_freq = clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_resolution[[cl_method]][[res]]$clusters[[n_clusters]]$partitions[[1]]$freq,
                                total_freq = sum(
                                    sapply(
                                        clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_resolution[[cl_method]][[res]]$clusters[[n_clusters]]$partitions,
                                        function(x) {
                                            x$freq
                                        }
                                    )
                                ),
                                ecc = summary_function(clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_resolution[[cl_method]][[res]]$clusters[[n_clusters]]$ecc)
                            )
                        }
                    }

                    # --- split by k ---
                    structure_list[[cl_method]] <- names(clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_k[[cl_method]])
                    for (n_clusters in structure_list[[cl_method]]) {
                        unique_n_colors <- union(unique_n_colors, n_clusters)
                        mbs_list[[cl_method]][[n_clusters]] <- as.integer(clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_k[[cl_method]][[n_clusters]]$partitions[[1]]$mb)

                        ecc <- clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_k[[cl_method]][[n_clusters]]$ecc
                        ecc_order <- order(ecc)
                        n_clusters_format <- sprintf("%06d", as.integer(n_clusters))
                        ecc_list[[paste(n_clusters_format, cl_method, sep = ";")]] <- ecc[ecc_order]
                        ecc_order_list[[paste(n_clusters_format, cl_method, sep = ";")]] <- Matrix::invPerm(ecc_order)

                        by_k_idx <- by_k_idx + 1L
                        by_k_summary_chunks[[by_k_idx]] <- data.frame(
                            k = as.integer(n_clusters),
                            cl_method = cl_method,
                            n_partitions = length(clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_k[[cl_method]][[n_clusters]]$partitions),
                            total_freq = sum(
                                sapply(
                                    clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_k[[cl_method]][[n_clusters]]$partitions,
                                    function(x) {
                                        x$freq
                                    }
                                )
                            ),
                            first_freq = clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_k[[cl_method]][[n_clusters]]$partitions[[1]]$freq,
                            ecc = summary_function(ecc)
                        )
                    }
                }
                by_res_summary <- do.call(rbind, by_res_summary_chunks)
                by_k_summary <- do.call(rbind, by_k_summary_chunks)

                clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_k <- list(
                    mbs = mbs_list,
                    summary = by_k_summary %>% dplyr::arrange(.data$k, .data$cl_method),
                    ecc = ecc_list,
                    ecc_order = ecc_order_list,
                    structure_list = structure_list
                )

                clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_resolution <- list(
                    summary = by_res_summary %>% dplyr::arrange(.data$res, .data$cl_method),
                    ecc = ecc_list_by_res,
                    ecc_order = ecc_order_list_by_res
                )
            }
        }
        unique_n_colors <- union(unique_n_colors, 1:4)
        unique_colors <- lapply(unique_n_colors, function(n) {
            n <- as.integer(n)
            if (n == 1) {
                return(single_color)
            }
            generate_colours(n, qualpalr_colorspace)
        })
        names(unique_colors) <- as.character(unique_n_colors)

        clustassess_object$feature_ordering <- feature_ordering
        feature_names <- names(feature_ordering$original)
    }

    # should sparse matrix be used for storing?
    # advantages: lower required space
    # disadvantages: would the rows be as easily accesible as in a normal matrix?
    print(glue::glue("[{Sys.time()}] Removing the genes from the expression matrix with low variance"))
    expression_matrix <- dense_rows_above_variance(
        expression_matrix,
        chunk_size,
        gene_variance_threshold
    )
    print("chunks merged")
 
    gene_avg_expression <- matrixStats::rowMeans2(expression_matrix)
    order_expression <- order(gene_avg_expression, decreasing = TRUE)
    # order the genes based on their average expression
    expression_matrix <- expression_matrix[order_expression, , drop = FALSE]
    gene_avg_expression <- gene_avg_expression[order_expression]

    print(glue::glue("[{Sys.time()}] Writing the gene matrix"))

    rhdf5::h5createFile(expr_file_name)

    rhdf5::h5createDataset(expr_file_name, "rank_matrix",
        level = compression_level,
        dims = c(nrow(expression_matrix), ncol(expression_matrix)),
        storage.mode = "integer",
        chunk = c(min(chunk_size, nrow(expression_matrix)), ncol(expression_matrix))
    )

    rhdf5::h5createDataset(expr_file_name, "expression_matrix",
        level = compression_level,
        dims = c(nrow(expression_matrix), ncol(expression_matrix)),
        maxdims = c(nrow(expression_matrix), ncol(expression_matrix)),
        storage.mode = "double",
        chunk = c(1, ncol(expression_matrix))
    )

    rhdf5::h5write(rownames(expression_matrix), expr_file_name, "genes")
    rhdf5::h5write(colnames(expression_matrix), expr_file_name, "cells")
    rhdf5::h5write(gene_avg_expression, expr_file_name, "average_expression")
    rhdf5::h5write(chunk_size, expr_file_name, "chunk_size")
    rhdf5::h5write(expression_matrix, expr_file_name, "expression_matrix")

    print(glue::glue("[{Sys.time()}] Writing the rank matrix"))
    nchunks <- ceiling(nrow(expression_matrix) / chunk_size)
    for (i in seq_len(nchunks)) {
        start_row <- chunk_size * (i - 1) + 1
        end_row <- min(chunk_size * i, nrow(expression_matrix))
        index_list <- seq(from = start_row, to = end_row, by = 1)
        rank_chunk <- matrixStats::rowRanks(
            expression_matrix[index_list, , drop = FALSE],
            ties.method = "min"
        )
        rhdf5::h5write(
            rank_chunk,
            expr_file_name,
            "rank_matrix",
            index = list(index_list, NULL)
        )
    }

    if (!is.null(clustassess_object)) {
        print(glue::glue("[{Sys.time()}] Writing the feature stability"))

        # the object for stability
        rhdf5::h5createFile(stability_file_name)
        rhdf5::h5write(
            clustassess_object$feature_stability,
            stability_file_name,
            "feature_stability",
            level = compression_level
        )
        rhdf5::h5write(clustassess_object$feature_ordering, stability_file_name, "feature_ordering", level = compression_level)
        print(glue::glue("[{Sys.time()}] Writing the stability object"))

        for (feature_type in names(clustassess_object$feature_ordering[[1]])) {
            rhdf5::h5write(clustassess_object[[feature_type]], stability_file_name, feature_type, level = compression_level)
        }
        rhdf5::h5write(unique_colors, stability_file_name, "colors", level = compression_level)
    }
    print(glue::glue("[{Sys.time()}] Done"))
}

#' @rdname write_shiny_app
#' @export
write_shiny_app.Seurat <- function(object,
                                   metadata = NULL,
                                   assay_name = NULL,
                                   clustassess_object = NULL,
                                   project_folder,
                                   compression_level = 6,
                                   summary_function = stats::median,
                                   shiny_app_title = "",
                                   organism_enrichment = "hsapiens",
                                   height_ratio = 0.6,
                                   qualpalr_colorspace = list(h = c(0, 360), s = c(0.1, 0.5), l = c(0.6, 0.85)),
                                   prompt_feature_choice = TRUE) {
    mtd_df <- object@meta.data
    if ("umap" %in% names(object@reductions)) {
        mtd_df <- cbind(mtd_df, object@reductions$umap@cell.embeddings)
        colnames(mtd_df)[(ncol(mtd_df) - 1):ncol(mtd_df)] <- c("UMAP_1", "UMAP_2")
    }
    write_shiny_app(
        object = Seurat::GetAssayData(object, assay = assay_name, layer = "data"),
        metadata = mtd_df,
        clustassess_object = clustassess_object,
        project_folder = project_folder,
        compression_level = compression_level,
        summary_function = summary_function,
        shiny_app_title = shiny_app_title,
        organism_enrichment = organism_enrichment,
        height_ratio = height_ratio,
        qualpalr_colorspace = qualpalr_colorspace,
        prompt_feature_choice = prompt_feature_choice
    )
}


#' @rdname write_shiny_app
#' @export
write_shiny_app.default <- function(object,
                                    metadata = NULL,
                                    assay_name = NULL,
                                    clustassess_object = NULL,
                                    project_folder,
                                    compression_level = 6,
                                    summary_function = stats::median,
                                    shiny_app_title = "",
                                    organism_enrichment = "hsapiens",
                                    height_ratio = 0.6,
                                    qualpalr_colorspace = list(h = c(0, 360), s = c(0.1, 0.5), l = c(0.6, 0.85)),
                                    prompt_feature_choice = TRUE) {
    if (inherits(object, "dgCMatrix")) {
        nFeature <- Matrix::colSums(object > 0)
    } else {
        nFeature <- matrixStats::colSums2(object > 0)
    }

    warning_message <- ""
    shiny_app_title <- paste("ClustAssess ShinyApp -", shiny_app_title)

    if (!is.null(clustassess_object)) {
        for (ftype in names(clustassess_object$feature_stability$by_steps)) {
            fsizes <- as.integer(names(clustassess_object$feature_stability$by_steps[[ftype]]))
            fsizes <- fsizes[which(fsizes > stats::median(nFeature))]
            if (length(fsizes) > 0) {
                warning_message <- paste0(warning_message, ftype, " - ", paste(fsizes, collapse = ", "), "; ")
            }
        }

        if (prompt_feature_choice && stringr::str_length(warning_message) > 0) {
            while (TRUE) {
                warning(glue::glue("WARNING: The following configurations -- {warning_message} have a size above the average number of nFeatures per cell - {median(nFeature)}.\nIncreasing the number of features above the average will lead to introduction of noise in the data, thus we recommed re-running ClustAssess with lower values for the feature steps.\nPlease type `yes` or `no` if you want to continue creating the ClustAssess shiny app."), immediate. = TRUE)
                if (interactive()) {
                    user_input <- readline()
                } else {
                    user_input <- readLines("stdin", n = 1)
                }

                if (user_input == "no") {
                    return()
                }

                if (user_input == "yes") {
                    break
                }
            }
        }
    }

    if (!dir.exists(project_folder)) {
        dir.create(project_folder)
    }

    write_objects(
        clustassess_object = clustassess_object,
        expression_matrix = object,
        metadata = metadata,
        project_folder = project_folder,
        compression_level = compression_level,
        summary_function = summary_function,
        qualpalr_colorspace = qualpalr_colorspace
    )

    file_content <- paste0("
        library(ggplot2)
        library(shiny)
        library(shinyjs)
        library(rhdf5)
        library(ClustAssess)
        library(dplyr)

        tabs_numbers <- seq_len(6)
        names(tabs_numbers) <- c(
            \"Home\",
            \"Dimensionality Reduction\",
            \"Graph Construction\",
            \"Graph Clustering\",
            \"Comparison\",
            \"Sandbox\"
        )

        ui <- fluidPage(
        tags$head(
            tags$style(
            HTML(
                \".first-element-tab {
                margin-top: 150px;
                }\",
                \".page-info {
                top: 0px;
                margin-top: 55px;
                position: fixed;
                z-index: 100;
                }\",
                \"#tabset_id {
                            position: fixed;
                            width: 100%;
                            background-color: white;
                            top: 0;
                            z-index: 100;
                            font-size: 20px;
                            margin-left: 40px;
                            margin-top: 50px;
                            }\",
                \".show_config {
                            z-index: 10000;
                            position: fixed;
                            top: 10px;
                            font-size: 15px;
                            right: 25px;
                        }\",
                \".shiny-split-layout > div {
                            overflow: visible;
                            white-space: normal;
                        }\",
                \"div.vertical-line{
                        width: 1px; /* Line width */
                        background-color: black; /* Line color */
                        height: 100%; /* Override in-line if you want specific height. */
                        float: left; /* Causes the line to float to left of content.
                            You can instead use position:absolute or display:inline-block
                            if this fits better with your design */
                        }\"
            )
            )
        ),
        tags$head(tags$script(HTML('
                    var dimension = [0, 0];
                    var resizeId;
                    $(document).on(\"shiny:connected\", function(e) {
                        dimension[0] = Math.max(window.innerWidth - 20, 400);
                        dimension[1] = Math.max(window.innerHeight - 30, 400);
                        Shiny.onInputChange(\"dimension\", dimension);
                    });

                    function transferWindowSize() {
                        console.log(dimension);
                        console.log(window.innerHeight);

                        let dif_width = Math.abs(Math.max(window.innerWidth - 20, 400) - dimension[0]);
                        let dif_height = Math.abs(Math.max(window.innerHeight - 30, 400) - dimension[1]);
                        console.log(dif_height);

                        if (dif_width >= 200 || dif_height >= 200) {
                        console.log(\"Changed\")
                        dimension[0] = Math.max(window.innerWidth - 20, 400);
                        dimension[1] = Math.max(window.innerHeight - 30, 400);
                        Shiny.onInputChange(\"dimension\", dimension);
                        }
                    }

                    $(window).resize(function() {
                        clearTimeout(resizeId);
                        resizeId = setTimeout(transferWindowSize, 500);
                    });
                    '))),
        tags$head(
            tags$link(rel = \"stylesheet\", type = \"text/css\", href = \"www/shiny.css\")
        ),
        useShinyjs(),
        navbarPage(", deparse1(shiny_app_title), ", windowTitle = ", deparse1(shiny_app_title), ", position = \"fixed-top\", inverse = TRUE),
        tabsetPanel(
            id = \"tabset_id\",
            ui_landing_page(\"landing_page\"),
            ui_dimensionality_reduction(\"dim_reduc\"),
            ui_graph_construction(\"graph_constr\"),
            ui_graph_clustering(\"graph_clust\"),
            ui_comparisons(\"comparison\"),
            ui_sandbox(\"sandbox\")
        )
        )

        server <- function(input, output, session) {
        hideTab(\"tabset_id\", \"Dimensionality Reduction\")
        hideTab(\"tabset_id\", \"Graph Construction\")
        hideTab(\"tabset_id\", \"Graph Clustering\")
        hideTab(\"tabset_id\", \"Comparison\")
        hideTab(\"tabset_id\", \"Sandbox\")
        fchoice <- reactiveVal(
            list(
            chosen_feature_type = \"Highly_Variable\",
            chosen_set_size = \"1500\"
            )
        )
        cchoice <- reactiveVal()
        height_ratio <- ", height_ratio, " # used to control the height of the plot proportional to the window's height
        landing_loaded <- FALSE
        observe({
            runjs(\"window.scrollTo(0, 0)\")
            tab_number <- as.integer(tabs_numbers[input$tabset_id])
            print(tab_number)

            if (tab_number == 1 && !landing_loaded) {
            landing_loaded <<- TRUE
            server_landing_page(\"landing_page\", height_ratio, reactive(input$dimension), session, ", deparse1(organism_enrichment), ")
            }
            
            ",
            ifelse(is.null(clustassess_object), "",
            "if (tab_number == 2) {
            fchoice(server_dimensionality_reduction(\"dim_reduc\", session))
            }

            if (tab_number == 3) {
            server_graph_construction(\"graph_constr\", fchoice())
            }

            if (tab_number == 4) {
            cchoice(server_graph_clustering(\"graph_clust\", fchoice(), session))
            }"),
            "
            if (tab_number == 5) {
            server_comparisons(\"comparison\", fchoice(), cchoice())
            }

            if (tab_number == 6) {
            server_sandbox(\"sandbox\")
            }
        }) %>% bindEvent(input$tabset_id)
        }

        shinyApp(ui, server)
    ")


    write(file_content, file.path(project_folder, "app.R"))
    if (requireNamespace("styler", quietly = TRUE)) {
        styler::style_file(file.path(project_folder, "app.R"))
    }
}

#' Add metadata to ClustAssess ShinyApp
#'
#' @description Adds new metadata into the ClustAssess ShinyApp without having
#' to update the object and re-create the app.
#'
#' @param app_folder The folder containing the ClustAssess ShinyApp
#' @param metadata The new metadata to be added. This parameter should be a
#' dataframe that follows the same row ordering as the already existing
#' metadata from the ClustAssess app.
#' @param qualpalr_colorspace The colorspace to be used for the metadata
#'
#' @return NULL - the metadata object is updated in the app folder
#'
#' @export
add_metadata <- function(app_folder,
                         metadata,
                         qualpalr_colorspace = list(h = c(0, 360), s = c(0.1, 0.5), l = c(0.6, 0.85))) { 
    metadata_file_name <- file.path(app_folder, "metadata.rds")

    if (!file.exists(metadata_file_name)) {
        stop(glue::glue("The app folder {app_folder} should contain a file named `metadata.rds`!"))
    }

    if (!is.data.frame(metadata)) {
        stop("The `metadata` object should be a dataframe!")
    }

    existing_metadata <- readRDS(metadata_file_name)
    if (nrow(metadata) != nrow(existing_metadata$metadata)) {
        stop(glue::glue(
            "The number of rows in `metadata` ({nrow(metadata)}) must match the existing app metadata ({nrow(existing_metadata$metadata)})."
        ))
    }
    existing_cells <- rownames(existing_metadata$metadata)
    if (!is.null(existing_cells) && .row_names_info(metadata, 1L) > 0L) {
        new_cells <- rownames(metadata)
        if (anyNA(new_cells) || anyDuplicated(new_cells)) {
            stop("`metadata` rownames must be unique and non-missing.")
        }
        idx <- match(existing_cells, new_cells)
        if (anyNA(idx)) {
            stop("`metadata` rownames do not match the existing app cell names.")
        }
        metadata <- metadata[idx, , drop = FALSE]
    }
    metadata_columns <- colnames(metadata)
    for (mtd_col in metadata_columns) {
        if (is.factor(metadata[, mtd_col]) || is.character(metadata[, mtd_col])) {
            col_vals <- as.character(metadata[, mtd_col])
            col_vals[is.na(col_vals)] <- "N/A"
            col_factor <- factor(col_vals)
            col_levels <- levels(col_factor)
            col_colours <- generate_colours(length(col_levels), qualpalr_colorspace)
            if (is.null(col_colours)) {
                next
            }
            existing_metadata$metadata_unique[[mtd_col]] <- col_levels
            existing_metadata$metadata_colors[[mtd_col]] <- col_colours
            metadata[, mtd_col] <- col_factor
        } else if (is.logical(metadata[, mtd_col])) {
            existing_metadata$metadata_unique[[mtd_col]] <- c(FALSE, TRUE)
            existing_metadata$metadata_colors[[mtd_col]] <- qualpalr::qualpal(2, colorspace = qualpalr_colorspace)$hex
        }

        existing_metadata$metadata[[mtd_col]] <- metadata[, mtd_col]
    }

    saveRDS(existing_metadata, metadata_file_name)
}
