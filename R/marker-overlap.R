# JSI calculation
# we define JSI of 2 empty sets as 0
marker_jaccard_index <- function(a,
                                 b) {
    if ((length(a) == 0) & (length(b) == 0)) {
        return(0)
    } else {
        union.size <- length(union(a, b))
        intersect.size <- length(intersect(a, b))
        return(intersect.size / union.size)
    }
}

#' Cell-Wise Marker Gene Overlap
#'
#' @description Calculates the per-cell overlap of previously calculated
#' marker genes.
#'
#' @param markers1 The first data frame of marker genes, must contain columns
#' called 'gene' and 'cluster'.
#' @param markers2 The second data frame of marker genes, must contain columns
#' called 'gene' and 'cluster'.
#' @param clustering1 The first vector of cluster assignments.
#' @param clustering2 The second vector of cluster assignments.
#' @param n The number of top n markers (ranked by rank_by) to use when
#' calculating the overlap.
#' @param overlap_type The type of overlap to calculated: must be one of 'jsi'
#' for Jaccard similarity index and 'intersect' for intersect size.
#' @param rank_by A character string giving the name of the column to rank
#' marker genes by. Note the sign here: to rank by lowest p-value, preface
#' the column name with a minus sign; to rank by highest value, where higher
#' value indicates more discriminative genes (for example power in the ROC
#' test), no sign is needed.
#' @param use_sign A logical: should the sign of markers match for overlap
#' calculations? So a gene must be a positive or a negative marker in both
#' clusters being compared. If TRUE, markers1 and markers2 must have a
#' 'avg_logFC' or 'avg_log2FC' column, from which the sign of the DE will be
#' extracted.
#'
#'
#' @return A vector of the marker gene overlap per cell.
#' @export
#'
#' @examples
#' suppressWarnings({
#'     set.seed(1234)
#'     library(Seurat)
#'     data("pbmc_small")
#'
#'     # cluster with Louvain algorithm
#'     pbmc_small <- FindClusters(pbmc_small, resolution = 0.8, verbose = FALSE)
#'
#'     # cluster with k-means
#'     pbmc.pca <- Embeddings(pbmc_small, "pca")
#'     pbmc_small@meta.data$kmeans_clusters <- kmeans(pbmc.pca, centers = 3)$cluster
#'
#'     # compare the markers
#'     Idents(pbmc_small) <- pbmc_small@meta.data$seurat_clusters
#'     louvain.markers <- FindAllMarkers(pbmc_small,
#'         logfc.threshold = 1,
#'         test.use = "t",
#'         verbose = FALSE
#'     )
#'
#'     Idents(pbmc_small) <- pbmc_small@meta.data$kmeans_clusters
#'     kmeans.markers <- FindAllMarkers(pbmc_small,
#'         logfc.threshold = 1,
#'         test.use = "t",
#'         verbose = FALSE
#'     )
#'
#'     pbmc_small@meta.data$jsi <- marker_overlap(
#'         louvain.markers, kmeans.markers,
#'         pbmc_small@meta.data$seurat_clusters, pbmc_small@meta.data$kmeans_clusters
#'     )
#'
#'     # which cells have the same markers, regardless of clustering?
#'     FeaturePlot(pbmc_small, "jsi")
#' })
marker_overlap <- function(markers1,
                           markers2,
                           clustering1,
                           clustering2,
                           n = 25,
                           overlap_type = "jsi",
                           rank_by = "-p_val",
                           use_sign = TRUE) {
    overlap_type <- match.arg(overlap_type, c("jsi", "intersect"))
    if (length(clustering1) != length(clustering2)) {
        stop("clustering1 and clustering2 must have the same length.")
    }
    names1 <- names(clustering1)
    names2 <- names(clustering2)
    if (!is.null(names1) && !is.null(names2)) {
        validate_cell_ids(names1, "names(clustering1)")
        validate_cell_ids(names2, "names(clustering2)")
        idx <- match(names1, names2)
        if (anyNA(idx)) {
            stop("Cell names of clustering1 and clustering2 do not match.")
        }
        clustering2 <- clustering2[idx]
    }
    overlap.vals <- rep(0, length(clustering1))
    names(overlap.vals) <- names1

    # extract top n markers
    markers1 <- markers1 %>%
        dplyr::group_by(.data$cluster) %>%
        dplyr::slice_max(n = n, order_by = eval(parse(text = rank_by)))
    markers2 <- markers2 %>%
        dplyr::group_by(.data$cluster) %>%
        dplyr::slice_max(n = n, order_by = eval(parse(text = rank_by)))

    # if use_sign is TRUE, we append the sign to the gene name, so it will be used
    # during overlap calculations
    if (use_sign) {
        append_sign <- function(x) ifelse(x > 0, "+", ifelse(x < 0, "-", "0"))
        if ("avg_logFC" %in% intersect(
            colnames(markers1),
            colnames(markers2)
        )) {
            markers1$gene <- paste0(markers1$gene, append_sign(markers1$avg_logFC))
            markers2$gene <- paste0(markers2$gene, append_sign(markers2$avg_logFC))
        } else if ("avg_log2FC" %in% intersect(
            colnames(markers1),
            colnames(markers2)
        )) {
            markers1$gene <- paste0(markers1$gene, append_sign(markers1$avg_log2FC))
            markers2$gene <- paste0(markers2$gene, append_sign(markers2$avg_log2FC))
        } else {
            stop("If use_sign is TRUE, the marker tables must contain a column with
           name avg_logFC or avg_log2FC.")
        }
    }

    # Pre-split genes by cluster once instead of filtering inside the K1 x K2 loop.
    # Use match() against split names so empty-string cluster IDs ("") are retrieved safely.
    genes_by_c1 <- split(markers1$gene, as.character(markers1$cluster))
    genes_by_c2 <- split(markers2$gene, as.character(markers2$cluster))
    c1_names <- names(genes_by_c1)
    c2_names <- names(genes_by_c2)

    # compare every cluster in clustering1 with every cluster in clustering2
    u1 <- unique(clustering1[!is.na(clustering1)])
    u2 <- unique(clustering2[!is.na(clustering2)])
    for (c1 in u1) {
        cells.in.c1 <- !is.na(clustering1) & (clustering1 == c1)
        idx1 <- match(as.character(c1), c1_names)
        discr1 <- if (is.na(idx1)) character(0) else genes_by_c1[[idx1]]
        for (c2 in u2) {
            cells.in.c2 <- !is.na(clustering2) & (clustering2 == c2)
            cells.in.both <- cells.in.c1 & cells.in.c2
            if (any(cells.in.both)) {
                idx2 <- match(as.character(c2), c2_names)
                discr2 <- if (is.na(idx2)) character(0) else genes_by_c2[[idx2]]
                if (overlap_type == "jsi") {
                    overlap.vals[cells.in.both] <- marker_jaccard_index(discr1, discr2)
                } else if (overlap_type == "intersect") {
                    overlap.vals[cells.in.both] <- length(intersect(discr1, discr2))
                }
            }
        }
    }

    return(overlap.vals)
}
