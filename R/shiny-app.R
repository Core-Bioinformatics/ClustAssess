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
        if (requireNamespace("qualpalr", quietly = TRUE)) {
            return(qualpalr::qualpal(n_unique_values, colorspace = qualpalr_colorspace)$hex)
        }
        return(grDevices::hcl.colors(n_unique_values, palette = "Dark 3"))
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

resolve_project_folder <- function(project_folder, create = FALSE) {
    if (!is.character(project_folder) || length(project_folder) != 1L ||
        is.na(project_folder) || !nzchar(project_folder)) {
        stop("project_folder must be a single non-empty character path.", call. = FALSE)
    }
    expanded <- path.expand(project_folder)
    if (isTRUE(create) && !dir.exists(expanded)) {
        dir.create(expanded, recursive = TRUE)
    }
    if (dir.exists(expanded)) {
        return(normalizePath(expanded, winslash = "/", mustWork = TRUE))
    }
    expanded
}

finalize_staged_file <- function(src, dst, exists_msg, fail_msg) {
    if (file.exists(dst) || dir.exists(dst)) {
        stop(exists_msg, call. = FALSE)
    }
    pin_res <- pin_file_cpp(src)
    if (!identical(pin_res$status, "ok") ||
        length(pin_res$id) != 6L ||
        !inherits(pin_res$pin, "externalptr")) {
        stop(fail_msg, call. = FALSE)
    }
    src_pin_owned <- TRUE
    on.exit({
        if (src_pin_owned) {
            release_pinned_file_cpp(pin_res$pin)
        }
    }, add = TRUE)

    linked <- isTRUE(suppressWarnings(file.link(src, dst)))
    if (linked) {
        # Verify `dst` while holding `pin_res$pin`: zero extra descriptors on
        # POSIX (`lstat` + `fstat`), and in-place handle-slot reuse on Windows.
        ver <- verify_hardlink_pin_cpp(dst, pin_res$id, pin_res$pin)
        if (!identical(ver$status, "ok") || !inherits(ver$pin, "externalptr")) {
            unlink_if_same_file_cpp(dst, pin_res$id, dirname(src), pin_res$pin)
            stop(fail_msg, call. = FALSE)
        }
        if (!identical(ver$pin, pin_res$pin)) {
            release_pinned_file_cpp(pin_res$pin)
        }
        src_pin_owned <- FALSE
        return(list(path = dst, id = pin_res$id, pin = ver$pin))
    }
    release_pinned_file_cpp(pin_res$pin)
    src_pin_owned <- FALSE

    if (file.exists(dst) || dir.exists(dst)) {
        stop(exists_msg, call. = FALSE)
    }
    copy_res <- exclusive_copy_file_cpp(src, dst)
    if (identical(copy_res$status, "exists")) {
        stop(exists_msg, call. = FALSE)
    }
    if (!identical(copy_res$status, "ok") ||
        length(copy_res$id) != 6L ||
        !inherits(copy_res$pin, "externalptr")) {
        stop(fail_msg, call. = FALSE)
    }
    list(path = dst, id = copy_res$id, pin = copy_res$pin)
}

release_pinned_files <- function(entries) {
    for (entry in entries) {
        if (is.list(entry) && !is.null(entry$pin)) {
            release_pinned_file_cpp(entry$pin)
        }
    }
    invisible(NULL)
}

unlink_owned_files <- function(entries, quarantine_dir = "") {
    for (entry in entries) {
        if (is.list(entry) && !is.null(entry$path) && length(entry$id) == 6L) {
            unlink_if_same_file_cpp(entry$path, entry$id, quarantine_dir, entry$pin)
        }
    }
    invisible(NULL)
}

cleanup_stage_dir <- function(stage_dir, owned_stage_files) {
    for (sf in owned_stage_files) {
        if (file.exists(sf) && !dir.exists(sf)) {
            unlink(sf, expand = FALSE)
        }
    }
    if (dir.exists(stage_dir)) {
        rmdir_if_empty_cpp(stage_dir)
    }
    invisible(NULL)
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
    write_objects_impl(
        clustassess_object = clustassess_object,
        expression_matrix = expression_matrix,
        metadata = metadata,
        project_folder = project_folder,
        compression_level = compression_level,
        chunk_size = chunk_size,
        gene_variance_threshold = gene_variance_threshold,
        summary_function = summary_function,
        qualpalr_colorspace = qualpalr_colorspace,
        extra_staged_files = list()
    )
}

write_objects_impl <- function(clustassess_object,
                               expression_matrix,
                               metadata,
                               project_folder = ".",
                               compression_level = 6,
                               chunk_size = 100,
                               gene_variance_threshold = 0,
                               summary_function = stats::median,
                               qualpalr_colorspace = list(h = c(0, 360), s = c(0.1, 0.5), l = c(0.6, 0.85)),
                               extra_staged_files = list()) {
    require_optional_packages("rhdf5", "write_objects()")

    if (!is.numeric(chunk_size) || length(chunk_size) != 1L || !is.finite(chunk_size) ||
        chunk_size < 1 || chunk_size != floor(chunk_size) || chunk_size > .Machine$integer.max) {
        stop("`chunk_size` must be a single positive 32-bit integer.")
    }
    chunk_size <- as.integer(chunk_size)

    if (!is.numeric(gene_variance_threshold) || length(gene_variance_threshold) != 1L ||
        !is.finite(gene_variance_threshold)) {
        stop("`gene_variance_threshold` must be a single finite numeric value.")
    }

    if (is.null(dim(expression_matrix)) || length(dim(expression_matrix)) != 2L ||
        nrow(expression_matrix) < 1L || ncol(expression_matrix) < 1L) {
        stop("`expression_matrix` must be a non-empty 2D matrix.")
    }
    validate_cell_ids(rownames(expression_matrix), "rownames(expression_matrix)")
    expr_cells <- validate_cell_ids(colnames(expression_matrix), "colnames(expression_matrix)")

    # Capture positional metadata cell names from the ORIGINAL expression_matrix
    # column order BEFORE any canonical alignment against clustassess_object.
    if (!is.null(metadata)) {
        if (!is.data.frame(metadata)) {
            stop("`metadata` must be a data.frame.")
        }
        if (nrow(metadata) != length(expr_cells)) {
            stop("The number of rows in metadata must equal ncol(expression_matrix).")
        }
        if (xor("UMAP_1" %in% colnames(metadata), "UMAP_2" %in% colnames(metadata))) {
            stop("`UMAP_1` and `UMAP_2` must be provided together in `metadata`.")
        }
        if (all(c("UMAP_1", "UMAP_2") %in% colnames(metadata))) {
            u1 <- metadata[["UMAP_1"]]
            u2 <- metadata[["UMAP_2"]]
            if (!is.numeric(u1) || !is.numeric(u2) || any(!is.finite(u1)) || any(!is.finite(u2))) {
                stop("`UMAP_1` and `UMAP_2` in `metadata` must be finite numeric columns.")
            }
        }
        if (.row_names_info(metadata, 1L) <= 0L) {
            rownames(metadata) <- expr_cells
        }
    }

    ca_cells <- NULL
    if (!is.null(clustassess_object)) {
        ca_cells <- extract_clustassess_cell_order(clustassess_object, expected_n_cells = ncol(expression_matrix))
        if (is.null(ca_cells)) {
            warning("clustassess_object has no cell identifiers; assuming positional alignment with expression_matrix columns.", call. = FALSE)
        } else {
            cell_idx <- match(ca_cells, expr_cells)
            if (anyNA(cell_idx)) {
                stop("expression_matrix cell names do not match clustassess_object cell identifiers.")
            }
            if (!identical(cell_idx, seq_along(expr_cells))) {
                expression_matrix <- expression_matrix[, cell_idx, drop = FALSE]
                expr_cells <- ca_cells
            }
        }
        reserved_h5_names <- c("feature_stability", "feature_ordering", "colors", "cells")
        if (!is.null(clustassess_object$feature_stability$by_steps) && length(clustassess_object$feature_stability$by_steps) > 0L) {
            validate_feature_set_names(names(clustassess_object$feature_stability$by_steps), "clustassess_object feature_stability$by_steps")
        }
        ca_top_names <- names(clustassess_object)
        if (is.null(ca_top_names) || anyNA(ca_top_names) || any(!nzchar(ca_top_names)) || anyDuplicated(ca_top_names)) {
            stop("clustassess_object must have unique non-empty names.", call. = FALSE)
        }
        top_non_meta <- ca_top_names[!(ca_top_names %in% c("feature_stability", "feature_ordering", "colors"))]
        if (length(top_non_meta) > 0L) {
            validate_feature_set_names(top_non_meta, "clustassess_object feature sets")
        }
        # Preflight required 2D UMAP embeddings (top configs AND feature_stability$embedding_list)
        validate_umap_2d <- function(umap_mat, label) {
            if (is.null(umap_mat)) {
                stop(glue::glue(
                    "{label} is missing a UMAP embedding. Re-run `automatic_stability_assessment()` with `compute_umap_embeddings = TRUE`."
                ))
            }
            if (!is.matrix(umap_mat) && !inherits(umap_mat, "Matrix")) {
                stop(glue::glue(
                    "{label} has an invalid UMAP embedding (must be a finite numeric matrix with at least 2 columns and {ncol(expression_matrix)} rows)."
                ))
            }
            umap_num <- as_umap_embedding_matrix(umap_mat)
            if (!is.numeric(umap_num) || ncol(umap_num) < 2L ||
                nrow(umap_num) != ncol(expression_matrix) || any(!is.finite(umap_num[, 1:2]))) {
                stop(glue::glue(
                    "{label} has an invalid UMAP embedding (must be a finite numeric matrix with at least 2 columns and {ncol(expression_matrix)} rows)."
                ))
            }
        }
        top_ftypes <- setdiff(names(clustassess_object), reserved_h5_names)
        for (ft in top_ftypes) {
            if (!is.list(clustassess_object[[ft]])) next
            for (sz in setdiff(names(clustassess_object[[ft]]), "feature_list")) {
                cfg <- clustassess_object[[ft]][[sz]]
                if (is.list(cfg)) {
                    validate_umap_2d(cfg$umap, glue::glue("Configuration {ft}/{sz}"))
                }
            }
        }
        if (!is.null(clustassess_object$feature_stability$by_steps)) {
            emb_list <- clustassess_object$feature_stability$embedding_list
            for (ft in names(clustassess_object$feature_stability$by_steps)) {
                for (sz in names(clustassess_object$feature_stability$by_steps[[ft]])) {
                    fs_umap <- if (is.list(emb_list) && is.list(emb_list[[ft]])) emb_list[[ft]][[sz]] else NULL
                    validate_umap_2d(fs_umap, glue::glue("feature_stability$embedding_list${ft}${sz}"))
                }
            }
        }
    }

    project_folder <- resolve_project_folder(project_folder, create = TRUE)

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

    # Preflight metadata validation & alignment before writing anything
    if (is.null(metadata)) {
        metadata <- data.frame(
            one_level = rep("one_level", ncol(expression_matrix)),
            row.names = expr_cells
        )
    } else {
        if (!is.data.frame(metadata)) {
            stop("`metadata` must be a data.frame.")
        }
        if (nrow(metadata) != ncol(expression_matrix)) {
            stop("The number of rows in metadata must equal ncol(expression_matrix).")
        }
        if (xor("UMAP_1" %in% colnames(metadata), "UMAP_2" %in% colnames(metadata))) {
            stop("`UMAP_1` and `UMAP_2` must be provided together in `metadata`.")
        }
        if (.row_names_info(metadata, 1L) > 0L) {
            mtd_names <- validate_cell_ids(rownames(metadata), "metadata rownames")
            idx <- match(expr_cells, mtd_names)
            if (anyNA(idx)) {
                stop("metadata rownames do not match expression_matrix cell names.")
            }
            metadata <- metadata[idx, , drop = FALSE]
        } else {
            rownames(metadata) <- expr_cells
        }
        metadata$one_level <- factor(rep("one_level", nrow(metadata)))
    }

    # Preflight Pass 1: chunked variance & mean scan BEFORE touching disk
    print(glue::glue("[{Sys.time()}] Removing the genes from the expression matrix with low variance"))
    num_rows <- nrow(expression_matrix)
    num_cols <- ncol(expression_matrix)
    row_vars <- numeric(num_rows)
    row_means <- numeric(num_rows)
    num_scan_chunks <- as.integer(ceiling(num_rows / chunk_size))
    for (i in seq_len(num_scan_chunks)) {
        start_row <- (i - 1L) * chunk_size + 1L
        end_row <- min(i * chunk_size, num_rows)
        chunk_matrix <- as.matrix(expression_matrix[start_row:end_row, , drop = FALSE])
        row_vars[start_row:end_row] <- matrixStats::rowVars(chunk_matrix)
        row_means[start_row:end_row] <- matrixStats::rowMeans2(chunk_matrix)
    }

    keep_idx <- which(!is.na(row_vars) & (row_vars > gene_variance_threshold))
    if (length(keep_idx) == 0L) {
        stop("No genes have variance above `gene_variance_threshold`.")
    }
    gene_avg_expression <- row_means[keep_idx]
    order_expression <- order(gene_avg_expression, decreasing = TRUE)
    sorted_keep_idx <- keep_idx[order_expression]
    gene_avg_expression <- gene_avg_expression[order_expression]
    n_kept <- length(sorted_keep_idx)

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
            col_vals <- as.character(metadata[, mtd_col])
            col_levels <- c("FALSE", "TRUE")
            if (anyNA(col_vals)) {
                col_vals[is.na(col_vals)] <- "N/A"
                col_levels <- c(col_levels, "N/A")
            }
            metadata[, mtd_col] <- factor(col_vals, levels = col_levels)
            metadata_unique[[mtd_col]] <- col_levels
            metadata_colors[[mtd_col]] <- generate_colours(length(col_levels), qualpalr_colorspace)
        }
    }

    # Transactional sibling staging directory so failed exports leave no partial files
    stage_dir <- tempfile(".clustassess_stage_", tmpdir = project_folder)
    dir.create(stage_dir, recursive = TRUE)
    stage_metadata_file <- file.path(stage_dir, "metadata.rds")
    stage_stability_file <- file.path(stage_dir, "stability.h5")
    stage_expr_file <- file.path(stage_dir, "expression.h5")
    owned_stage_files <- c(stage_metadata_file, stage_expr_file, stage_stability_file)
    on.exit({
        cleanup_stage_dir(stage_dir, owned_stage_files)
    }, add = TRUE)

    print(glue::glue("[{Sys.time()}] Writing the metadata"))
    saveRDS(
        list(
            metadata = metadata,
            metadata_colors = metadata_colors,
            metadata_unique = metadata_unique
        ),
        stage_metadata_file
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

        feature_ordering$resolution <- sort_numeric_labels(resolution_values)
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
                if (!is.null(clustassess_object[[ftype]][[fsize]]$pca)) {
                    clustassess_object[[ftype]][[fsize]]$pca <- as_umap_embedding_matrix(clustassess_object[[ftype]][[fsize]]$pca)
                }
                if (!is.null(clustassess_object[[ftype]][[fsize]]$umap)) {
                    clustassess_object[[ftype]][[fsize]]$umap <- as_umap_embedding_matrix(clustassess_object[[ftype]][[fsize]]$umap)
                }
                if (!is.null(clustassess_object[[ftype]][[fsize]]$graph_umap)) {
                    clustassess_object[[ftype]][[fsize]]$graph_umap <- as_umap_embedding_matrix(clustassess_object[[ftype]][[fsize]]$graph_umap)
                }
                mbs_list <- list()
                ecc_list <- list()
                ecc_list_by_res <- list()
                ecc_order_list <- list()
                ecc_order_list_by_res <- list()
                structure_list <- list()

                # remove the list of unecessary partitions
                cl_methods <- names(clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_k)
                unique_n_colors <- union(unique_n_colors, seq_len(length(cl_methods)))
                by_res_summary_chunks <- list()
                by_k_summary_chunks <- list()
                by_res_idx <- 0L
                by_k_idx <- 0L

                for (cl_method in cl_methods) {
                    cl_method_index <- algorithm_names_mapping[[cl_method]]
                    # --- split by resolution ---
                    res_names <- names(clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_resolution[[cl_method]])
                    res_nums <- as.numeric(res_names)
                    res_keys <- sprintf("%.6f", res_nums)
                    if (anyDuplicated(res_keys)) {
                        res_keys <- sprintf("%.12f", res_nums)
                        if (anyDuplicated(res_keys)) {
                            stop(glue::glue("Duplicate resolution keys detected for {ftype}/{fsize}/{cl_method}; resolutions must be distinct."))
                        }
                    }
                    names(res_keys) <- res_names
                    for (res in res_names) {
                        # update the ecc lists for the boxplots
                        ecc <- clustassess_object[[ftype]][[fsize]]$clustering_stability$split_by_resolution[[cl_method]][[res]]$ecc
                        ecc_order <- order(ecc)
                        res_format <- res_keys[[res]]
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

    print(glue::glue("[{Sys.time()}] Writing the gene and rank matrices"))

    rhdf5::h5createFile(stage_expr_file)

    rhdf5::h5createDataset(stage_expr_file, "rank_matrix",
        level = compression_level,
        dims = c(n_kept, num_cols),
        storage.mode = "integer",
        chunk = c(min(chunk_size, n_kept), num_cols)
    )

    rhdf5::h5createDataset(stage_expr_file, "expression_matrix",
        level = compression_level,
        dims = c(n_kept, num_cols),
        maxdims = c(n_kept, num_cols),
        storage.mode = "double",
        chunk = c(1, num_cols)
    )

    rhdf5::h5write(rownames(expression_matrix)[sorted_keep_idx], stage_expr_file, "genes")
    rhdf5::h5write(expr_cells, stage_expr_file, "cells")
    rhdf5::h5write(gene_avg_expression, stage_expr_file, "average_expression")
    rhdf5::h5write(chunk_size, stage_expr_file, "chunk_size")

    nchunks <- as.integer(ceiling(n_kept / chunk_size))
    for (i in seq_len(nchunks)) {
        start_row <- chunk_size * (i - 1L) + 1L
        end_row <- min(chunk_size * i, n_kept)
        out_rows <- seq.int(start_row, end_row)
        src_rows <- sorted_keep_idx[out_rows]
        expr_chunk <- as.matrix(expression_matrix[src_rows, , drop = FALSE])
        storage.mode(expr_chunk) <- "double"
        rhdf5::h5write(
            expr_chunk,
            stage_expr_file,
            "expression_matrix",
            index = list(out_rows, NULL)
        )
        rank_chunk <- matrixStats::rowRanks(
            expr_chunk,
            ties.method = "min"
        )
        rhdf5::h5write(
            rank_chunk,
            stage_expr_file,
            "rank_matrix",
            index = list(out_rows, NULL)
        )
    }

    if (!is.null(clustassess_object)) {
        print(glue::glue("[{Sys.time()}] Writing the feature stability"))

        # the object for stability
        rhdf5::h5createFile(stage_stability_file)
        if (!is.null(ca_cells)) {
            rhdf5::h5write(ca_cells, stage_stability_file, "cells", level = compression_level)
        }
        if (is.list(clustassess_object$feature_stability$embedding_list)) {
            for (ft in names(clustassess_object$feature_stability$embedding_list)) {
                if (is.list(clustassess_object$feature_stability$embedding_list[[ft]])) {
                    for (sz in names(clustassess_object$feature_stability$embedding_list[[ft]])) {
                        if (!is.null(clustassess_object$feature_stability$embedding_list[[ft]][[sz]])) {
                            clustassess_object$feature_stability$embedding_list[[ft]][[sz]] <- as_umap_embedding_matrix(
                                clustassess_object$feature_stability$embedding_list[[ft]][[sz]]
                            )
                        }
                    }
                }
            }
        }
        if (is.list(clustassess_object$feature_stability$pca_list)) {
            for (ft in names(clustassess_object$feature_stability$pca_list)) {
                if (is.list(clustassess_object$feature_stability$pca_list[[ft]])) {
                    for (sz in names(clustassess_object$feature_stability$pca_list[[ft]])) {
                        if (!is.null(clustassess_object$feature_stability$pca_list[[ft]][[sz]])) {
                            clustassess_object$feature_stability$pca_list[[ft]][[sz]] <- as_umap_embedding_matrix(
                                clustassess_object$feature_stability$pca_list[[ft]][[sz]]
                            )
                        }
                    }
                }
            }
        }
        rhdf5::h5write(
            clustassess_object$feature_stability,
            stage_stability_file,
            "feature_stability",
            level = compression_level
        )
        rhdf5::h5write(clustassess_object$feature_ordering, stage_stability_file, "feature_ordering", level = compression_level)
        print(glue::glue("[{Sys.time()}] Writing the stability object"))

        for (feature_type in names(clustassess_object$feature_ordering[[1]])) {
            rhdf5::h5write(clustassess_object[[feature_type]], stage_stability_file, feature_type, level = compression_level)
        }
        rhdf5::h5write(unique_colors, stage_stability_file, "colors", level = compression_level)
    }

    all_moves <- c(
        list(
            list(
                src = stage_metadata_file,
                dst = metadata_file_name,
                exists_msg = sprintf("Destination '%s' already exists; aborting export finalization.", metadata_file_name),
                fail_msg = sprintf("Failed to finalize staged file '%s'.", metadata_file_name)
            ),
            list(
                src = stage_expr_file,
                dst = expr_file_name,
                exists_msg = sprintf("Destination '%s' already exists; aborting export finalization.", expr_file_name),
                fail_msg = sprintf("Failed to finalize staged file '%s'.", expr_file_name)
            )
        ),
        if (!is.null(clustassess_object)) {
            list(list(
                src = stage_stability_file,
                dst = stability_file_name,
                exists_msg = sprintf("Destination '%s' already exists; aborting export finalization.", stability_file_name),
                fail_msg = sprintf("Failed to finalize staged file '%s'.", stability_file_name)
            ))
        },
        extra_staged_files
    )

    moved_entries <- list()
    export_complete <- FALSE
    lock_handle <- export_dir_lock_cpp(project_folder)
    on.exit({
        if (!export_complete && length(moved_entries) > 0L) {
            unlink_owned_files(moved_entries, quarantine_dir = stage_dir)
        }
        release_pinned_files(moved_entries)
        export_dir_unlock_cpp(lock_handle)
        cleanup_stage_dir(stage_dir, owned_stage_files)
    }, add = TRUE, after = FALSE)

    for (mv in all_moves) {
        if (file.exists(mv$dst) || dir.exists(mv$dst)) {
            stop(mv$exists_msg, call. = FALSE)
        }
    }

    for (mv in all_moves) {
        base::suspendInterrupts({
            entry <- finalize_staged_file(
                src = mv$src,
                dst = mv$dst,
                exists_msg = mv$exists_msg,
                fail_msg = mv$fail_msg
            )
            moved_entries[[length(moved_entries) + 1L]] <- entry
        })
    }
    base::suspendInterrupts({
        export_complete <- TRUE
    })
    release_pinned_files(moved_entries)
    export_dir_unlock_cpp(lock_handle)
    for (mv in extra_staged_files) {
        if (is.list(mv) && !is.null(mv$src) && file.exists(mv$src) && !dir.exists(mv$src)) {
            unlink(mv$src, expand = FALSE)
        }
    }
    cleanup_stage_dir(stage_dir, owned_stage_files)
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
    if (is.null(assay_name)) {
        assay_name <- SeuratObject::DefaultAssay(object)
    }
    assay_obj <- object[[assay_name]]
    if (inherits(assay_obj, "Assay5")) {
        data_layers <- grep("^data($|\\.)", SeuratObject::Layers(object, assay = assay_name), value = TRUE)
        if (length(data_layers) == 0L) {
            stop(glue::glue(
                "Assay '{assay_name}' has no normalized 'data' layer. Run `Seurat::NormalizeData()` before `write_shiny_app()`."
            ))
        }
        if (length(data_layers) > 1L) {
            object <- SeuratObject::JoinLayers(object, assay = assay_name, layers = "data")
        }
    }
    expr_data <- SeuratObject::LayerData(object, assay = assay_name, layer = "data")
    if (is.null(dim(expr_data)) || nrow(expr_data) == 0L || ncol(expr_data) == 0L) {
        stop(glue::glue(
            "Assay '{assay_name}' has an empty 'data' layer. Run `Seurat::NormalizeData()` before `write_shiny_app()`."
        ))
    }

    if (is.null(metadata)) {
        mtd_df <- object@meta.data
    } else {
        if (!is.data.frame(metadata)) {
            stop("`metadata` must be a data.frame.")
        }
        if (xor("UMAP_1" %in% colnames(metadata), "UMAP_2" %in% colnames(metadata))) {
            stop("`UMAP_1` and `UMAP_2` must be provided together in `metadata`.")
        }
        mtd_df <- metadata
    }
    if ("umap" %in% names(object@reductions) &&
        !all(c("UMAP_1", "UMAP_2") %in% colnames(mtd_df))) {
        raw_umap <- object@reductions$umap@cell.embeddings
        if (is.null(dim(raw_umap)) || ncol(raw_umap) < 2L) {
            stop("Seurat `umap` reduction must have at least 2 dimensions.")
        }
        umap_emb <- raw_umap[, 1:2, drop = FALSE]
        if (any(!is.finite(umap_emb))) {
            stop("Seurat `umap` reduction contains non-finite coordinates.")
        }
        if (.row_names_info(mtd_df, 1L) > 0L) {
            if (!is.null(rownames(umap_emb))) {
                idx <- match(rownames(mtd_df), rownames(umap_emb))
                if (anyNA(idx)) {
                    stop("`metadata` rownames do not match Seurat `umap` cell names.")
                }
                umap_emb <- umap_emb[idx, , drop = FALSE]
            }
        } else {
            if (nrow(mtd_df) != ncol(expr_data)) {
                stop("The number of rows in metadata must equal the number of cells in the Seurat object.")
            }
            rownames(mtd_df) <- colnames(expr_data)
            if (!is.null(rownames(umap_emb))) {
                idx <- match(colnames(expr_data), rownames(umap_emb))
                if (anyNA(idx)) {
                    stop("Seurat `umap` cell names do not match expression matrix cells.")
                }
                umap_emb <- umap_emb[idx, , drop = FALSE]
            }
        }
        mtd_df <- cbind(mtd_df, umap_emb)
        colnames(mtd_df)[(ncol(mtd_df) - 1L):ncol(mtd_df)] <- c("UMAP_1", "UMAP_2")
    }
    write_shiny_app(
        object = expr_data,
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
    warning_message <- ""
    shiny_app_title <- paste("ClustAssess ShinyApp -", shiny_app_title)

    if (!is.null(clustassess_object) && isTRUE(prompt_feature_choice)) {
        # Compute detected features per cell in bounded row chunks to support
        # dense, dgCMatrix, dgRMatrix, and DelayedMatrix without full densification.
        n_rows_obj <- nrow(object)
        n_cols_obj <- ncol(object)
        nFeature <- numeric(n_cols_obj)
        block_size <- 500L
        n_blocks <- as.integer(ceiling(n_rows_obj / block_size))
        for (b in seq_len(n_blocks)) {
            r1 <- (b - 1L) * block_size + 1L
            r2 <- min(b * block_size, n_rows_obj)
            blk <- object[r1:r2, , drop = FALSE]
            if (inherits(blk, "sparseMatrix")) {
                nFeature <- nFeature + Matrix::colSums(blk > 0)
            } else {
                blk_mat <- as.matrix(blk)
                nFeature <- nFeature + colSums(blk_mat > 0, na.rm = TRUE)
            }
        }

        for (ftype in names(clustassess_object$feature_stability$by_steps)) {
            fsizes <- as.integer(names(clustassess_object$feature_stability$by_steps[[ftype]]))
            fsizes <- fsizes[which(fsizes > stats::median(nFeature))]
            if (length(fsizes) > 0) {
                warning_message <- paste0(warning_message, ftype, " - ", paste(fsizes, collapse = ", "), "; ")
            }
        }

        if (stringr::str_length(warning_message) > 0) {
            while (TRUE) {
                warning(glue::glue("WARNING: The following configurations -- {warning_message} have a size above the average number of nFeatures per cell - {stats::median(nFeature)}.\nIncreasing the number of features above the average will lead to introduction of noise in the data, thus we recommed re-running ClustAssess with lower values for the feature steps.\nPlease type `yes` or `no` if you want to continue creating the ClustAssess shiny app."), immediate. = TRUE)
                if (interactive()) {
                    user_input <- readline()
                } else {
                    user_input <- readLines("stdin", n = 1)
                }

                if (length(user_input) == 0L) {
                    stop("No response received at feature-size confirmation prompt (non-interactive EOF). Pass `prompt_feature_choice = FALSE` for automated app generation.")
                }

                if (identical(user_input, "no")) {
                    return()
                }

                if (identical(user_input, "yes")) {
                    break
                }
            }
        }
    }

    project_folder <- resolve_project_folder(project_folder, create = TRUE)
    app_file <- file.path(project_folder, "app.R")
    if (dir.exists(app_file) || file.exists(app_file)) {
        stop(glue::glue("Cannot write launcher: '{app_file}' already exists."))
    }
    candidate_exporter_files <- c(
        file.path(project_folder, "metadata.rds"),
        file.path(project_folder, "expression.h5"),
        if (!is.null(clustassess_object)) file.path(project_folder, "stability.h5")
    )
    existing_targets <- candidate_exporter_files[file.exists(candidate_exporter_files) | dir.exists(candidate_exporter_files)]
    if (length(existing_targets) > 0L) {
        stop(glue::glue("File {existing_targets[1]} already exists!"))
    }

    tmp_app <- tempfile(".app_stage_", tmpdir = project_folder, fileext = ".R")
    on.exit({
        if (file.exists(tmp_app)) unlink(tmp_app, expand = FALSE)
    }, add = TRUE)

    file_content <- paste0("
        required_app_pkgs <- c(\"shiny\", \"shinyjs\", \"shinyLP\", \"shinyWidgets\", \"rhdf5\", \"DT\", \"plotly\", \"vioplot\")
        missing_app_pkgs <- required_app_pkgs[!vapply(required_app_pkgs, requireNamespace, logical(1), quietly = TRUE)]
        if (length(missing_app_pkgs) > 0L) {
            bioc_pkgs <- intersect(missing_app_pkgs, c(\"rhdf5\", \"ComplexHeatmap\"))
            cran_pkgs <- setdiff(missing_app_pkgs, bioc_pkgs)
            hints <- character(0)
            if (length(cran_pkgs) > 0L) {
                hints <- c(hints, paste0(\"install.packages(c(\", paste0(\"'\", cran_pkgs, \"'\", collapse = \", \"), \"))\"))
            }
            if (length(bioc_pkgs) > 0L) {
                hints <- c(hints, paste0(\"BiocManager::install(c(\", paste0(\"'\", bioc_pkgs, \"'\", collapse = \", \"), \"))\"))
            }
            stop(
                \"ClustAssess Shiny app requires missing optional package(s): \",
                paste(missing_app_pkgs, collapse = \", \"),
                \". Install with: \", paste(hints, collapse = \"; \"),
                call. = FALSE
            )
        }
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
            ui_landing_page(\"landing_page\"),",
            ifelse(is.null(clustassess_object), "", "
            ui_dimensionality_reduction(\"dim_reduc\"),
            ui_graph_construction(\"graph_constr\"),
            ui_graph_clustering(\"graph_clust\"),"), "
            ui_comparisons(\"comparison\")",
            ifelse(is.null(clustassess_object), "", ",
            ui_sandbox(\"sandbox\")"), "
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
        loaded_tabs <- logical(6)
        observe({
            runjs(\"window.scrollTo(0, 0)\")
            tab_number <- as.integer(tabs_numbers[input$tabset_id])
            if (is.na(tab_number)) {
                return()
            }

            if (tab_number == 1 && !loaded_tabs[1]) {
                loaded_tabs[1] <<- TRUE
                server_landing_page(\"landing_page\", height_ratio, reactive(input$dimension), session, ", deparse1(organism_enrichment), ")
            }
            ",
            ifelse(is.null(clustassess_object), "",
            "if (tab_number == 2 && !loaded_tabs[2]) {
                loaded_tabs[2] <<- TRUE
                fchoice(server_dimensionality_reduction(\"dim_reduc\", session))
            }

            if (tab_number == 3 && !loaded_tabs[3]) {
                loaded_tabs[3] <<- TRUE
                server_graph_construction(\"graph_constr\", fchoice)
            }

            if (tab_number == 4 && !loaded_tabs[4]) {
                loaded_tabs[4] <<- TRUE
                cchoice(server_graph_clustering(\"graph_clust\", fchoice, session))
            }"),
            "
            if (tab_number == 5 && !loaded_tabs[5]) {
                loaded_tabs[5] <<- TRUE
                server_comparisons(\"comparison\", fchoice, cchoice)
            }

            ",
            ifelse(is.null(clustassess_object), "",
            "if (tab_number == 6 && !loaded_tabs[6]) {
                loaded_tabs[6] <<- TRUE
                server_sandbox(\"sandbox\")
            }"), "

        }) %>% bindEvent(input$tabset_id)
        }

        shinyApp(ui, server)
    ")


        writeLines(file_content, tmp_app)
        if (requireNamespace("styler", quietly = TRUE)) {
            styler::style_file(tmp_app)
        }
        write_objects_impl(
            clustassess_object = clustassess_object,
            expression_matrix = object,
            metadata = metadata,
            project_folder = project_folder,
            compression_level = compression_level,
            summary_function = summary_function,
            qualpalr_colorspace = qualpalr_colorspace,
            extra_staged_files = list(list(
                src = tmp_app,
                dst = app_file,
                exists_msg = glue::glue("Cannot write launcher: '{app_file}' already exists."),
                fail_msg = glue::glue("Failed to finalize launcher '{app_file}'.")
            ))
        )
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
    app_folder <- resolve_project_folder(app_folder, create = FALSE)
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
        existing_metadata$metadata_unique[[mtd_col]] <- NULL
        existing_metadata$metadata_colors[[mtd_col]] <- NULL
        if (is.factor(metadata[, mtd_col]) || is.character(metadata[, mtd_col])) {
            col_vals <- as.character(metadata[, mtd_col])
            col_vals[is.na(col_vals)] <- "N/A"
            col_factor <- factor(col_vals)
            col_levels <- levels(col_factor)
            col_colours <- generate_colours(length(col_levels), qualpalr_colorspace)
            if (is.null(col_colours)) {
                existing_metadata$metadata[[mtd_col]] <- NULL
                next
            }
            existing_metadata$metadata_unique[[mtd_col]] <- col_levels
            existing_metadata$metadata_colors[[mtd_col]] <- col_colours
            metadata[, mtd_col] <- col_factor
        } else if (is.logical(metadata[, mtd_col])) {
            col_vals <- as.character(metadata[, mtd_col])
            col_levels <- c("FALSE", "TRUE")
            if (anyNA(col_vals)) {
                col_vals[is.na(col_vals)] <- "N/A"
                col_levels <- c(col_levels, "N/A")
            }
            metadata[, mtd_col] <- factor(col_vals, levels = col_levels)
            existing_metadata$metadata_unique[[mtd_col]] <- col_levels
            existing_metadata$metadata_colors[[mtd_col]] <- generate_colours(length(col_levels), qualpalr_colorspace)
        }

        existing_metadata$metadata[[mtd_col]] <- metadata[, mtd_col]
    }

    save_rds_atomic(existing_metadata, metadata_file_name)
}
