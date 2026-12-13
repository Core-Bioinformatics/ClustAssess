#' @importFrom foreach %dopar% %do%
#' @importFrom dplyr %>%
#' @importFrom methods new
NULL

validate_ecs_alpha <- function(alpha) {
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 1e-6 || alpha >= 1) {
        stop("alpha must be a single finite numeric value in [1e-6, 1) (strictly between 0 and 1, bounded away from 0 for numerical stability).")
    }
    invisible(alpha)
}

#' The Element-Centric Clustering Similarity
#'
#' @description Calculates the average element-centric similarity between two
#' clustering results
#'
#' @param clustering1 The first clustering result, which can be one of:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param clustering2 The second clustering result, which can be one of:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param alpha A numeric giving the personalized PageRank damping factor;
#' 1 - alpha is the restart probability for the PPR random walk.
#' @param ppr_implementation_cl1 Choose a implementation for personalized
#' page-rank calculation for the first clustering:
#' * "prpack": use PPR algorithms in igraph.
#' * "power_iteration": use power_iteration method.
#' @param row_normalize_cl1 Whether to normalize all rows in the first clustering
#' so they sum to one before calculating ECS. It is recommended to set this to
#' TRUE, which will lead to slightly different ECS values compared to clusim.
#' @param r_cl1 A numeric hierarchical scaling parameter for the first clustering.
#' @param rescale_path_type_cl1 A string; rescale the hierarchical height of
#' the first clustering by:
#' * "max" : the maximum path from the root.
#' * "min" : the minimum path form the root.
#' * "linkage" : use the linkage distances in the clustering.
#' @param dist_rescaled_cl1 A logical: if TRUE, the linkage distances of the first
#' clustering are linearly rescaled to be in-between 0 and 1.
#' @param ppr_implementation_cl2 Choose a implementation for personalized
#' page-rank calculation for the second clustering:
#' * "prpack": use PPR algorithms in igraph.
#' * "power_iteration": use power_iteration method.
#' @param row_normalize_cl2 Whether to normalize all rows in the second clustering
#' so they sum to one before calculating ECS. It is recommended to set this to
#' TRUE, which will lead to slightly different ECS values compared to clusim.
#' @param r_cl2 A numeric hierarchical scaling parameter for the second clustering.
#' @param rescale_path_type_cl2 A string; rescale the hierarchical height of
#' the second clustering by:
#' * "max" : the maximum path from the root.
#' * "min" : the minimum path form the root.
#' * "linkage" : use the linkage distances in the clustering.
#' @param dist_rescaled_cl2 A logical: if TRUE, the linkage distances of the second
#' clustering are linearly rescaled to be in-between 0 and 1.
#'
#' @return The average element-wise similarity between the two Clusterings.
#' @section Missing labels:
#' Flat membership vectors should not contain `NA` or `NaN`: remove or
#' explicitly assign missing elements before comparison. Where version 1.2.0
#' compared vectors with missing labels, they are compared as it compared them;
#' where it failed, they stop with an error (see the package NEWS for the
#' details and exceptions). Empty strings are valid labels.
#' @export
#'
#' @examples
#' km.res <- kmeans(mtcars, centers = 3)$cluster
#' hc.res <- hclust(dist(mtcars))
#' element_sim(km.res, hc.res)
element_sim <- function(clustering1,
                        clustering2,
                        alpha = 0.9,
                        r_cl1 = 1,
                        rescale_path_type_cl1 = "max",
                        ppr_implementation_cl1 = "prpack",
                        dist_rescaled_cl1 = FALSE,
                        row_normalize_cl1 = TRUE,
                        r_cl2 = 1,
                        rescale_path_type_cl2 = "max",
                        ppr_implementation_cl2 = "prpack",
                        dist_rescaled_cl2 = FALSE,
                        row_normalize_cl2 = TRUE) {
    validate_ecs_alpha(alpha)
    if (inherits(clustering1, c("numeric", "integer", "factor", "character")) &&
        inherits(clustering2, c("numeric", "integer", "factor", "character"))) {
        if (length(clustering1) != length(clustering2)) {
            stop("clustering1 and clustering2 do not have the same length.")
        }
        validate_clustering_element_names(list(clustering1, clustering2))

        # As in 1.2.0: the mean of the per-element scores when either vector
        # has character labels, and the native average otherwise.
        if (has_character_labels(list(clustering1, clustering2))) {
            return(mean(element_sim_elscore(clustering1, clustering2)))
        }
        pair <- flat_labels_as_compared(list(clustering1, clustering2))
        return(disjointECSaverage(
            encode_flat_disjoint_membership(pair[[1]]),
            encode_flat_disjoint_membership(pair[[2]])
        ))
    }

    element_scores <- element_sim_elscore(
        clustering1,
        clustering2,
        alpha,
        r_cl1,
        rescale_path_type_cl1,
        ppr_implementation_cl1,
        dist_rescaled_cl1,
        row_normalize_cl1,
        r_cl2,
        rescale_path_type_cl2,
        ppr_implementation_cl2,
        dist_rescaled_cl2,
        row_normalize_cl2
    )
    return(mean(element_scores))
}

#' The Element-Centric Clustering Similarity for each Element
#'
#' @description Calculates the element-wise element-centric similarity between
#' two clustering results.
#'
#' @param clustering1 The first clustering result, which can be one of:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param clustering2 The second clustering result, which can be one of:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param alpha A numeric giving the personalized PageRank damping factor;
#' 1 - alpha is the restart probability for the PPR random walk.
#' @param ppr_implementation_cl1 Choose a implementation for personalized
#' page-rank calculation for the first clustering:
#' * "prpack": use PPR algorithms in igraph.
#' * "power_iteration": use power_iteration method.
#' @param row_normalize_cl1 Whether to normalize all rows in the first clustering
#' so they sum to one before calculating ECS. It is recommended to set this to
#' TRUE, which will lead to slightly different ECS values compared to clusim.
#' @param r_cl1 A numeric hierarchical scaling parameter for the first clustering.
#' @param rescale_path_type_cl1 A string; rescale the hierarchical height of
#' the first clustering by:
#' * "max" : the maximum path from the root.
#' * "min" : the minimum path form the root.
#' * "linkage" : use the linkage distances in the clustering.
#' @param dist_rescaled_cl1 A logical: if TRUE, the linkage distances of the first
#' clustering are linearly rescaled to be in-between 0 and 1.
#' @param ppr_implementation_cl2 Choose a implementation for personalized
#' page-rank calculation for the second clustering:
#' * "prpack": use PPR algorithms in igraph.
#' * "power_iteration": use power_iteration method.
#' @param row_normalize_cl2 Whether to normalize all rows in the second clustering
#' so they sum to one before calculating ECS. It is recommended to set this to
#' TRUE, which will lead to slightly different ECS values compared to clusim.
#' @param r_cl2 A numeric hierarchical scaling parameter for the second clustering.
#' @param rescale_path_type_cl2 A string; rescale the hierarchical height of
#' the second clustering by:
#' * "max" : the maximum path from the root.
#' * "min" : the minimum path form the root.
#' * "linkage" : use the linkage distances in the clustering.
#' @param dist_rescaled_cl2 A logical: if TRUE, the linkage distances of the second
#' clustering are linearly rescaled to be in-between 0 and 1.
#'
#' @return Vector of element-centric similarity between the two clusterings for
#'  each element.
#' @inheritSection element_sim Missing labels
#' @export
#'
#' @references Gates, A. J., Wood, I. B., Hetrick, W. P., & Ahn, Y. Y. (2019).
#' Element-centric clustering comparison unifies overlaps and hierarchy.
#' Scientific reports, 9(1), 1-13. https://doi.org/10.1038/s41598-019-44892-y
#'
#' @examples
#' km.res <- kmeans(iris[, 1:4], centers = 8)$cluster
#' hc.res <- hclust(dist(iris[, 1:4]))
#' element_sim_elscore(km.res, hc.res)
element_sim_elscore <- function(clustering1,
                                clustering2,
                                alpha = 0.9,
                                r_cl1 = 1,
                                rescale_path_type_cl1 = "max",
                                ppr_implementation_cl1 = "prpack",
                                dist_rescaled_cl1 = FALSE,
                                row_normalize_cl1 = TRUE,
                                r_cl2 = 1,
                                rescale_path_type_cl2 = "max",
                                ppr_implementation_cl2 = "prpack",
                                dist_rescaled_cl2 = FALSE,
                                row_normalize_cl2 = TRUE) {
    validate_ecs_alpha(alpha)
    # if both clusterings are membership vectors, calculate the ecs without
    # creating a Clustering object
    if (inherits(clustering1, c("numeric", "integer", "factor", "character")) &&
        inherits(clustering2, c("numeric", "integer", "factor", "character"))) {
        if (length(clustering1) != length(clustering2)) {
            stop("clustering1 and clustering2 do not have the same length.")
        }
        validate_clustering_element_names(list(clustering1, clustering2))

        pair <- flat_labels_as_compared(list(clustering1, clustering2))
        if (has_character_labels(pair)) {
            # 1.2.0 compared character labels in R code, which rounds
            # otherwise than the native code; this is its arithmetic.
            node.scores <- corrected_l1_mb_at_once(pair[[1]], pair[[2]])
        } else {
            node.scores <- disjointECS(
                encode_flat_disjoint_membership(pair[[1]]),
                encode_flat_disjoint_membership(pair[[2]])
            )
        }

        names(node.scores) <- names(clustering1)
        return(node.scores)
    }

    validate_clustering_element_names(list(clustering1, clustering2))

    if (inherits(clustering1, "hclust")) {
        clustering1 <- create_clustering(
            clustering_result = clustering1,
            alpha = alpha,
            r = r_cl1,
            rescale_path_type = rescale_path_type_cl1,
            ppr_implementation = ppr_implementation_cl1,
            dist_rescaled = dist_rescaled_cl1
        )
    } else if (is.matrix(clustering1) | inherits(clustering1, "Matrix")) {
        clustering1 <- create_clustering(
            clustering_result = clustering1,
            alpha = alpha,
            ppr_implementation = ppr_implementation_cl1,
            row_normalize = row_normalize_cl1
        )
    } else {
        clustering1 <- create_clustering(clustering1,
            alpha = alpha
        )
    }

    if (inherits(clustering2, "hclust")) {
        clustering2 <- create_clustering(
            clustering_result = clustering2,
            alpha = alpha,
            r = r_cl2,
            rescale_path_type = rescale_path_type_cl2,
            ppr_implementation = ppr_implementation_cl2,
            dist_rescaled = dist_rescaled_cl2
        )
    } else if (is.matrix(clustering2) | inherits(clustering2, "Matrix")) {
        clustering2 <- create_clustering(
            clustering_result = clustering2,
            alpha = alpha,
            ppr_implementation = ppr_implementation_cl2,
            row_normalize = row_normalize_cl2
        )
    } else {
        clustering2 <- create_clustering(clustering2,
            alpha = alpha
        )
    }

    # Make sure clusterings are comparable
    if (clustering1@n_elements != clustering2@n_elements) {
        stop("clustering1 and clustering2 do not have the same length.")
    }

    # use the corrected L1 similarity
    node.scores <- corrected_L1(
        clustering1@affinity_matrix,
        clustering2@affinity_matrix,
        clustering1@alpha
    )

    names(node.scores) <- names(clustering1)
    return(node.scores)
}

# create the cluster -> element dictionary (list) for flat, disjoint clustering
create_clu2elm_dict <- function(clustering) {
    clu2elm_dict <- list()
    for (i in unique(clustering)) {
        clu2elm_dict[[i]] <- which(clustering == i)
    }

    return(clu2elm_dict)
}

# create the cluster -> element dictionary (list) for hierarchical clustering
create_clu2elm_dict_hierarchical <- function(clustering) {
    n.clusters <- nrow(clustering$merge)
    clu2elm_dict <- list()

    # add NA to initialize list
    clu2elm_dict[[2 * n.clusters + 1]] <- NA

    # add single member clusters for leaf nodes
    for (i in 1:(n.clusters + 1)) {
        clu2elm_dict[[i]] <- i
    }

    # traverse hc tree and add nodes to clu2elm_dict
    for (i in 1:n.clusters) {
        for (j in 1:2) {
            index <- clustering$merge[i, j]
            if (index < 0) { # for leaf nodes, just append them
                clu2elm_dict[[i + n.clusters + 1]] <- c(
                    clu2elm_dict[[i + n.clusters + 1]],
                    -index
                )
            } else { # for previous clusters, append all leaf nodes in cluster
                clu2elm_dict[[i + n.clusters + 1]] <- c(
                    clu2elm_dict[[i + n.clusters + 1]],
                    clu2elm_dict[[index + n.clusters + 1]]
                )
            }
        }
    }
    # remove the NA that was added in the beginning
    clu2elm_dict[[2 * n.clusters + 1]] <- clu2elm_dict[[2 * n.clusters + 1]][-1]

    return(clu2elm_dict)
}

# create element -> cluster dictionary (list) for flat, overlapping clustering
create_elm2clu_dict_overlapping <- function(clustering) {
    elm2clu_dict <- list()
    for (i in seq_len(nrow(clustering))) {
        elm2clu_dict[[i]] <- which(clustering[i, ] > 0)
    }
    return(elm2clu_dict)
}

# create element -> cluster dictionary (list) for hierarchical clustering: only
# maps elements to leaf node singleton clusters
create_elm2clu_dict_hierarchical <- function(clustering) {
    elm2clu_dict <- list()
    for (i in seq_along(clustering$order)) {
        elm2clu_dict[[i]] <- i
    }
    return(elm2clu_dict)
}

# corrected L1 distance
corrected_L1 <- function(x, y, alpha) {
    res <- 1 - 1 / (2 * alpha) * rowSums(abs(x - y))
    return(res)
}

corrected_l1_mb_ <- function(mb1, mb2, alpha = 0.9) {
    n <- length(mb1)

    if (!is.character(mb1)) {
        mb1 <- as.character(mb1)
    }

    if (!is.character(mb2)) {
        mb2 <- as.character(mb2)
    }

    clu2elm_dict_1 <- create_clu2elm_dict(mb1)
    clu2elm_dict_2 <- create_clu2elm_dict(mb2)

    # the possible number of different ecs values is n x m
    # where n is the number of clusters of the first partition
    # and n the number of clusters of the second partition
    nclust1 <- length(clu2elm_dict_1)
    nclust2 <- length(clu2elm_dict_2)
    ecs <- rep(0, n)

    for (i in 1:nclust1) {
        cluster1 <- clu2elm_dict_1[[i]]
        size_cluster1 <- length(cluster1)
        for (j in 1:nclust2) {
            cluster2 <- clu2elm_dict_2[[j]]
            size_cluster2 <- length(cluster2)
            cluster_intersection <- match(cluster1, cluster2, nomatch = 0) > 0
            intersection_points <- cluster1[cluster_intersection]
            cluster1 <- cluster1[!cluster_intersection]

            intersection_size <- length(intersection_points)

            ecs_val <- intersection_size * (1 / size_cluster1 - 1 / size_cluster2)

            if (ecs_val < 0) {
                ecs_val <- -ecs_val
            }

            ecs_val <- ecs_val +
                (size_cluster1 - intersection_size) * 1 / size_cluster1 +
                (size_cluster2 - intersection_size) * 1 / size_cluster2

            ecs_val <- 1 - 1 / 2 * ecs_val

            ecs[intersection_points] <- ecs_val
        }
    }

    return(ecs)
}

corrected_l1_mb <- function(mb1, mb2, alpha = 0.9) {
    n <- length(mb1)
    ecs <- rep(0, n)

    cont_table <- table(mb1, mb2)
    rownames(cont_table) <- as.character(rownames(cont_table))
    colnames(cont_table) <- as.character(colnames(cont_table))
    c1_sizes <- rowSums(cont_table)
    c2_sizes <- colSums(cont_table)
    unique_ecs_vals <- matrix(NA, nrow = length(c1_sizes), ncol = length(c2_sizes))
    rownames(unique_ecs_vals) <- rownames(cont_table)
    colnames(unique_ecs_vals) <- colnames(cont_table)

    # iterate through each point of the membership vector
    for (i in 1:n) {
        # check if the similarity between of this pair of clusters was already calculated
        mb1_elem <- as.character(mb1[i])
        mb2_elem <- as.character(mb2[i])
        if (is.na(unique_ecs_vals[mb1_elem, mb2_elem])) {
            Csize1 <- c1_sizes[mb1_elem]
            Csize2 <- c2_sizes[mb2_elem]

            intersect_size <- cont_table[mb1_elem, mb2_elem]
            temp_ecs <- (1 / Csize1 - 1 / Csize2) * intersect_size
            if (temp_ecs < 0) {
                temp_ecs <- -temp_ecs
            }
            # calculate the sum of the difference between the affinity matrices
            ecs[i] <- 1 - 0.5 * (temp_ecs + (Csize1 - intersect_size) / Csize1 + (Csize2 - intersect_size) / Csize2)

            # store the similarity between the pair of clusters
            unique_ecs_vals[mb1_elem, mb2_elem] <- ecs[i]
        } else {
            # if yes, just copy the value
            ecs[i] <- unique_ecs_vals[mb1_elem, mb2_elem]
        }
    }

    return(ecs)
}

# The per-element scores of corrected_l1_mb(), with its arithmetic on each
# element, for all elements at once. Two labels are the same cluster only when
# they are equal: corrected_l1_mb() compared labels as text, so it put distinct
# numbers that print alike in one cluster, and it failed on empty strings.
corrected_l1_mb_at_once <- function(mb1, mb2) {
    if (length(mb1) == 0) {
        return(numeric(0))
    }
    if (inherits(mb1, c("numeric", "integer", "factor", "character")) &&
        inherits(mb2, c("numeric", "integer", "factor", "character")) &&
        (is.factor(mb1) || !is.object(mb1)) && !is.array(mb1) &&
        (is.factor(mb2) || !is.object(mb2)) && !is.array(mb2) &&
        length(mb1) == length(mb2) && !anyNA(mb1) && !anyNA(mb2)) {
        native_scores <- corrected_l1_mb_cpp(mb1, mb2)
        if (!is.null(native_scores)) {
            return(native_scores)
        }
    }
    ids1 <- encode_flat_disjoint_membership(mb1)
    ids2 <- encode_flat_disjoint_membership(mb2)
    pair_ids <- (ids1 - 1) * as.numeric(max(ids2)) + ids2
    pair_ids <- match(pair_ids, unique(pair_ids))
    Csize1 <- as.numeric(tabulate(ids1))[ids1]
    Csize2 <- as.numeric(tabulate(ids2))[ids2]
    intersect_size <- tabulate(pair_ids)[pair_ids]
    temp_ecs <- abs((1 / Csize1 - 1 / Csize2) * intersect_size)
    1 - 0.5 * (temp_ecs + (Csize1 - intersect_size) / Csize1 + (Csize2 - intersect_size) / Csize2)
}

# PPR calculation for partition
ppr_partition <- function(clustering, alpha = 0.9) {
    ppr <- matrix(0, nrow = clustering@n_elements, ncol = clustering@n_elements)

    for (i in seq_along(clustering@clu2elm_dict)) {
        clusterlist <- clustering@clu2elm_dict[[i]]
        Csize <- length(clusterlist)
        ppr_res <- matrix(alpha / Csize, nrow = Csize, ncol = Csize)
        diag(ppr_res) <- 1.0 - alpha + alpha / Csize
        ppr[clusterlist, clusterlist] <- ppr_res
    }

    return(ppr)
}

# Create the cluster-induced element graph for overlapping clustering
make_cielg_overlapping <- function(bipartite_adj) {
    col_sums <- colSums(bipartite_adj)
    nonzero_cols <- col_sums > 0
    if (!any(nonzero_cols)) {
        stop("Every element of clustering_result must be in at least one cluster.")
    }
    bipartite_adj <- bipartite_adj[, nonzero_cols, drop = FALSE]
    col_sums <- col_sums[nonzero_cols]

    row_sums <- rowSums(bipartite_adj)
    if (any(row_sums <= 0)) {
        stop("Every element of clustering_result must be in at least one cluster.")
    }

    bipartite_sparse <- as_dgc_matrix(bipartite_adj)
    proj1 <- Matrix::Diagonal(x = 1 / row_sums) %*% bipartite_sparse
    proj2 <- bipartite_sparse %*% Matrix::Diagonal(x = 1 / col_sums)
    projected_adj <- proj1 %*% Matrix::t(proj2)

    cielg <- igraph::graph_from_adjacency_matrix(projected_adj,
        weighted = TRUE,
        mode = "directed"
    )
    return(cielg)
}

# create linkage distances vector
get_linkage_dist <- function(hierarchical_clustering, dist_rescaled) {
    n.elements <- length(hierarchical_clustering$order)

    if (dist_rescaled) {
        maxdist <- max(hierarchical_clustering$height)
        if (!is.finite(maxdist) || maxdist == 0) {
            return(rep(1, 2 * n.elements - 1))
        }
        # add 1s at beggining to account for leaf node singleton clusters
        linkage_dist <- c(
            rep(1, n.elements),
            1.0 - hierarchical_clustering$height / maxdist
        )
    } else {
        # add 0s at beginning to account for leaf node singleton clusters
        linkage_dist <- c(rep(0, n.elements), hierarchical_clustering$height)
    }
    return(linkage_dist)
}

# helper function to calculate path distances in graph
dist_path <- function(hierarchical_clustering,
                      rescale_path_type) {
    n.elements <- length(hierarchical_clustering$order)
    # dist to node from final cluster containing all elements
    path_to_node <- rep(0, 2 * n.elements - 1)
    for (i in rev(1:(n.elements - 1))) {
        for (j in 1:2) {
            index <- hierarchical_clustering$merge[i, j]
            if (index < 0) {
                index <- -index
            } else {
                index <- index + n.elements
            }
            if (rescale_path_type == "min") {
                if (path_to_node[index] == 0) {
                    path_to_node[index] <- path_to_node[i + n.elements] + 1
                } else {
                    path_to_node[index] <- min(
                        path_to_node[index],
                        path_to_node[i + n.elements] + 1
                    )
                }
            } else {
                path_to_node[index] <- max(
                    path_to_node[index],
                    path_to_node[i + n.elements] + 1
                )
            }
        }
    }

    # dist to node from leaves
    path_from_node <- rep(0, 2 * n.elements - 1)
    for (i in 1:(n.elements - 1)) {
        index <- hierarchical_clustering$merge[i, ]
        for (j in 1:2) {
            if (index[j] < 0) {
                index[j] <- -index[j]
            } else {
                index[j] <- index[j] + n.elements
            }
        }
        if (rescale_path_type == "min") {
            path_from_node[i + n.elements] <- min(
                path_from_node[index[1]],
                path_from_node[index[2]]
            ) + 1
        } else {
            path_from_node[i + n.elements] <- max(
                path_from_node[index[1]],
                path_from_node[index[2]]
            ) + 1
        }
    }

    return(list(to = path_to_node, from = path_from_node))
}

# rescale the hierarchical clustering path
rescale_path <- function(hierarchical_clustering,
                         rescale_path_type) {
    # get path distances
    path.dist <- dist_path(hierarchical_clustering, rescale_path_type)
    path_from_node <- path.dist$from
    path_to_node <- path.dist$to

    n.elements <- length(hierarchical_clustering$order)
    rescaled_level <- rep(0, n.elements)
    for (i in 1:(2 * n.elements - 1)) {
        total_path_length <- path_from_node[i] + path_to_node[i]
        if (total_path_length != 0) {
            rescaled_level[i] <- path_to_node[i] / total_path_length
        }
    }
    return(rescaled_level)
}

# Create the cluster-induced element graph for hierarchical clustering
make_cielg_hierarchical <- function(hierarchical_clustering,
                                    clu2elm_dict,
                                    r,
                                    rescale_path_type,
                                    dist_rescaled = FALSE) {
    n.elements <- length(hierarchical_clustering$order)

    # rescale paths
    if (rescale_path_type == "linkage") {
        cluster_height <- get_linkage_dist(
            hierarchical_clustering,
            dist_rescaled
        )
    } else if (rescale_path_type %in% c("min", "max")) {
        cluster_height <- rescale_path(
            hierarchical_clustering,
            rescale_path_type
        )
    } else {
        stop(paste0("rescale_path_type must be one of linkage, min or max."))
    }

    cluster_lens <- lengths(clu2elm_dict)
    elm_i <- unlist(clu2elm_dict, use.names = FALSE)
    clu_j <- rep(seq_along(clu2elm_dict), times = cluster_lens)
    scaled_heights <- r * cluster_height[seq_along(clu2elm_dict)]
    edge_scaled <- scaled_heights[clu_j]
    row_max <- vapply(
        split(edge_scaled, factor(elm_i, levels = seq_len(n.elements))),
        max,
        numeric(1),
        USE.NAMES = FALSE
    )
    proj1_raw <- Matrix::sparseMatrix(
        i = elm_i,
        j = clu_j,
        x = exp(edge_scaled - row_max[elm_i]),
        dims = c(n.elements, 2L * n.elements - 1L)
    )
    proj1 <- Matrix::Diagonal(x = 1 / Matrix::rowSums(proj1_raw)) %*%
        proj1_raw
    # Within each cluster column every element shares the same cluster weight,
    # so cluster weights cancel identically in column normalization: 1 / |c|.
    proj2 <- Matrix::sparseMatrix(
        i = elm_i,
        j = clu_j,
        x = rep(1 / cluster_lens, times = cluster_lens),
        dims = c(n.elements, 2L * n.elements - 1L)
    )
    projected_adj <- proj1 %*% Matrix::t(proj2)

    cielg <- igraph::graph_from_adjacency_matrix(projected_adj,
        weighted = TRUE,
        mode = "directed"
    )
    return(cielg)
}

# utility function to find vertices with the same cluster memberships.
find_groups_in_cluster <- function(clustervs, elementgroupList) {
    clustervertex <- unique(clustervs)

    groupings <- list()
    index <- 1
    for (i in seq_along(elementgroupList)) {
        current <- elementgroupList[[i]]
        if (length(intersect(current, clustervertex)) > 0) {
            groupings[[index]] <- current
            index <- index + 1
        }
    }

    return(groupings)
}

# numerical calculation of affinity matrix using PPR
numerical_ppr_scores <- function(cielg, clustering, ppr_implementation = "prpack") {
    if (!(ppr_implementation %in% c("prpack", "power_iteration"))) {
        stop("ppr_implementation argument must be one of prpack or power_iteration")
    }

    n_vertices <- igraph::vcount(cielg)
    ppr_scores <- matrix(0, nrow = n_vertices, ncol = n_vertices)

    # Only hierarchical clusterings guarantee identical transition probabilities
    # for vertices sharing the same ancestor cluster list; weighted overlapping
    # clusterings can share support with different weights and must be solved
    # per vertex. Always index by integer vertex positions (not element names).
    use_group_shortcut <- isTRUE(clustering@is_hierarchical)
    elementgroupList <- list()
    if (use_group_shortcut) {
        for (i in seq_along(clustering@elm2clu_dict)) {
            clusters <- paste(clustering@elm2clu_dict[[i]], collapse = ",")
            elementgroupList[[clusters]] <- c(elementgroupList[[clusters]], i)
        }
    }

    warned_nonconv <- FALSE
    # we have to calculate the ppr for each connected component
    comps <- igraph::components(cielg)
    for (i.comp in seq_len(comps$no)) {
        members <- which(comps$membership == i.comp)
        clustergraph <- igraph::induced_subgraph(cielg, members, impl = "auto")
        cc_ppr_scores <- matrix(0,
            nrow = igraph::vcount(clustergraph),
            ncol = igraph::vcount(clustergraph)
        )

        if (ppr_implementation == "power_iteration") {
            W_matrix <- get_sparse_transition_matrix(clustergraph)
        }

        elementgroups <- if (use_group_shortcut) {
            find_groups_in_cluster(members, elementgroupList)
        } else {
            as.list(members)
        }

        for (elementgroup in elementgroups) {
            # we only have to solve for the ppr distribution once per symmetric group
            vertex.index <- match(elementgroup[1], members)
            if (ppr_implementation == "prpack") {
                pers <- rep(0, length = length(members))
                pers[vertex.index] <- 1
                ppr_res <- igraph::page_rank(clustergraph,
                    directed = TRUE,
                    weights = NULL,
                    damping = clustering@alpha,
                    personalized = pers,
                    algo = "prpack"
                )
                cc_ppr_scores[vertex.index, ] <- ppr_res$vector
            } else if (ppr_implementation == "power_iteration") {
                ppr_vec <- calculate_ppr_with_power_iteration(
                    W_matrix,
                    vertex.index,
                    alpha = clustering@alpha,
                    repetition = 10000L,
                    th = 1e-8
                )
                if (!isTRUE(attr(ppr_vec, "converged"))) {
                    if (!warned_nonconv) {
                        warning(
                            sprintf(
                                "Power iteration PPR did not converge within 10000 iterations at alpha = %g; falling back to 'prpack'.",
                                clustering@alpha
                            ),
                            call. = FALSE
                        )
                        warned_nonconv <- TRUE
                    }
                    pers <- rep(0, length = length(members))
                    pers[vertex.index] <- 1
                    ppr_vec <- igraph::page_rank(clustergraph,
                        directed = TRUE,
                        weights = NULL,
                        damping = clustering@alpha,
                        personalized = pers,
                        algo = "prpack"
                    )$vector
                }
                cc_ppr_scores[vertex.index, ] <- as.numeric(ppr_vec)
            }

            # the other vertices in a symmetric hierarchical group are permutations of that solution
            elgroup.size <- length(elementgroup)
            if (elgroup.size >= 2) {
                for (i2 in 2:elgroup.size) {
                    v2 <- match(elementgroup[i2], members)
                    cc_ppr_scores[v2, ] <- cc_ppr_scores[vertex.index, ]
                    cc_ppr_scores[v2, vertex.index] <- cc_ppr_scores[vertex.index, v2]
                    cc_ppr_scores[v2, v2] <- cc_ppr_scores[vertex.index, vertex.index]
                }
            }
        }

        ppr_scores[members, members] <- cc_ppr_scores
    }
    return(ppr_scores)
}

extract_explicit_element_names <- function(x) {
    if (inherits(x, "hclust")) {
        return(x$labels)
    }
    if (is.matrix(x) || inherits(x, "Matrix")) {
        return(rownames(x))
    }
    names(x)
}

validate_clustering_element_names <- function(object_list) {
    ref_names <- NULL
    for (obj in object_list) {
        obj_names <- extract_explicit_element_names(obj)
        if (is.null(obj_names)) {
            next
        }
        if (anyNA(obj_names)) {
            stop("Not all elements of the clusterings are the same.")
        }
        if (is.null(ref_names)) {
            ref_names <- obj_names
        } else if (length(obj_names) != length(ref_names) || any(obj_names != ref_names)) {
            stop("Not all elements of the clusterings are the same.")
        }
    }
    invisible(TRUE)
}

# utility function to get a row-normalized sparse transition matrix
get_sparse_transition_matrix <- function(graph) {
    transition_matrix <- igraph::as_adjacency_matrix(graph, attr = "weight", sparse = TRUE)
    row_sums <- Matrix::rowSums(transition_matrix)
    row_sums[row_sums == 0] <- 1
    Matrix::Diagonal(x = 1 / row_sums) %*% transition_matrix
}

# power iteration calculation of PPR with contraction-factor L1 error bound:
# ||p_{t+1} - p*||_1 <= (alpha / (1 - alpha)) * ||p_{t+1} - p_t||_1
calculate_ppr_with_power_iteration <- function(W_matrix, index, alpha = 0.9,
                                               repetition = 10000L, th = 1e-8) {
    validate_ecs_alpha(alpha)
    total_length <- nrow(W_matrix)
    e_s <- numeric(total_length)
    e_s[index] <- 1
    p <- e_s
    converged <- FALSE
    error_scale <- alpha / (1 - alpha)
    for (i in seq_len(repetition)) {
        new_p <- ((1 - alpha) * e_s) + (alpha * as.numeric(p %*% W_matrix))
        if (error_scale * sum(abs(new_p - p)) < th) {
            p <- new_p
            converged <- TRUE
            break
        }
        p <- new_p
    }
    attr(p, "converged") <- converged
    return(p)
}

# TODO idea: create a similarity graph given a list of clusterings; the purpose: identifying the partitions that relate the most with the others; caveats: the same as in the ecs threshold: if A and B are similar, and B and C are similar, that doesn't mean that A and C are similar

#' Pairwise Comparison of Clusterings
#' @description Compare a set of clusterings by calculating their pairwise
#' average element-centric clustering similarities.
#'
#' @param clustering_list The list of clustering results, each of which is either:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param output_type A string specifying whether the output should be a
#' matrix or a data.frame.
#' @param alpha A numeric giving the personalized PageRank damping factor;
#' 1 - alpha is the restart probability for the PPR random walk.
#' @param ppr_implementation Choose a implementation for personalized
#' page-rank calculation:
#' * "prpack": use PPR algorithms in igraph.
#' * "power_iteration": use power_iteration method.
#' @param row_normalize Whether to normalize all rows in clustering_result
#' so they sum to one before calculating ECS. It is recommended to set this to
#' TRUE, which will lead to slightly different ECS values compared to clusim.
#' @param r A numeric hierarchical scaling parameter.
#' @param rescale_path_type A string; rescale the hierarchical height by:
#' * "max" : the maximum path from the root.
#' * "min" : the minimum path form the root.
#' * "linkage" : use the linkage distances in the clustering.
#' @param dist_rescaled A logical: if TRUE, the linkage distances are linearly
#' rescaled to be in-between 0 and 1.
#'
#' @return A matrix or data.frame containing the pairwise ECS values.
#' @section Missing labels:
#' Flat membership vectors should not contain `NA` or `NaN`: remove or
#' explicitly assign missing elements before comparison. Where version 1.2.0
#' compared vectors with missing labels, they are compared as it compared them;
#' where it failed, they stop with an error (see the package NEWS for the
#' details and exceptions). Empty strings are valid labels.
#' A list of one flat partition compares nothing: it gives a 1 x 1 matrix of 1,
#' whatever its labels.
#' @export
#'
#' @references Gates, A. J., Wood, I. B., Hetrick, W. P., & Ahn, Y. Y. (2019).
#' Element-centric clustering comparison unifies overlaps and hierarchy.
#' Scientific reports, 9(1), 1-13. https://doi.org/10.1038/s41598-019-44892-y
#'
#' @examples
#' # cluster across 20 random seeds
#' clustering.list <- lapply(1:20, function(x) kmeans(mtcars, centers = 3)$cluster)
#' element_sim_matrix(clustering.list, output_type = "matrix")
element_sim_matrix <- function(clustering_list,
                               output_type = "matrix",
                               alpha = 0.9,
                               r = 1,
                               rescale_path_type = "max",
                               ppr_implementation = "prpack",
                               dist_rescaled = FALSE,
                               row_normalize = TRUE) {
    if (!(output_type %in% c("data.frame", "matrix"))) {
        stop("output_type must be data.frame or matrix.")
    }

    # check if all objects are flat disjoint membership vectors
    validate_ecs_alpha(alpha)
    are_all_flat_disjoint <- sapply(clustering_list, function(x) {
        inherits(x, c("numeric", "integer", "factor", "character"))
    })

    are_all_viable_objects <- sapply(clustering_list, function(x) {
        is.matrix(x) || inherits(x, "hclust") || inherits(x, "Matrix")
    })

    if (any(!are_all_flat_disjoint & !are_all_viable_objects)) {
        stop("Please ensure each entry in clustering_list is from these following classes: numeric, factor, character, matrix, Matrix, hclust.")
    }

    # if the condition is met, perform element frustration using only the membership vector
    if (all(are_all_flat_disjoint == TRUE)) {
        return(element_sim_matrix_flat_disjoint(
            mb_list = clustering_list,
            alpha = alpha,
            output_type = output_type
        ))
    }

    validate_clustering_element_names(clustering_list)

    clustering_list <- create_clustering_list(
        object_list = clustering_list,
        alpha = alpha,
        r = r,
        rescale_path_type = rescale_path_type,
        ppr_implementation = ppr_implementation,
        dist_rescaled = dist_rescaled,
        row_normalize = row_normalize
    )

    n.clusterings <- length(clustering_list)
    sim_matrix <- matrix(NA_real_, nrow = n.clusterings, ncol = n.clusterings)
    if (n.clusterings >= 2L) {
        n_el <- clustering_list[[1]]@n_elements
        for (i in seq_len(n.clusterings)) {
            if (clustering_list[[i]]@n_elements != n_el) {
                stop("The clusterings do not have the same length.")
            }
        }
        for (i in seq_len(n.clusterings - 1L)) {
            i.aff <- clustering_list[[i]]@affinity_matrix
            for (j in seq.int(i + 1L, n.clusterings)) {
                j.aff <- clustering_list[[j]]@affinity_matrix
                sim_val <- mean(corrected_L1(i.aff, j.aff, alpha))
                sim_matrix[i, j] <- sim_val
                sim_matrix[j, i] <- sim_val
            }
        }
    }
    diag(sim_matrix) <- 1

    if (output_type == "matrix") {
        return(sim_matrix)
    }

    sim_matrix <- data.frame(
        i.clustering = rep(
            seq_len(n.clusterings),
            n.clusterings
        ),
        j.clustering = rep(seq_len(n.clusterings),
            each = n.clusterings
        ),
        element_sim = c(sim_matrix)
    )

    return(sim_matrix)

}

# calculate the similarity matrix when all the objects are flat disjoint memberships
element_sim_matrix_flat_disjoint <- function(mb_list,
                                             alpha = 0.9,
                                             output_type = "matrix",
                                             use_parallel = foreach::getDoParWorkers() > 1) {
    if (!(output_type %in% c("data.frame", "matrix"))) {
        stop("output_type must be data.frame or matrix.")
    }

    n_clusterings <- length(mb_list)

    if (n_clusterings == 1) {
        if (output_type == "data.frame") {
            return(data.frame(i.clustering = 1L, j.clustering = 1L, element_sim = 1))
        }
        return(matrix(1, nrow = 1, ncol = 1))
    }

    # As in 1.2.0, the ecs of a pair is the mean of its per-element scores,
    # which compare missing labels as 1.2.0 compared them.
    if (!isTRUE(use_parallel)) {
        native_kind <- classify_flat_disjoint_list_for_native(mb_list, weights = NULL)
        if (!is.null(native_kind)) {
            sim_matrix <- if (native_kind == "char") {
                sim_matrix_flat_char_cpp(mb_list)
            } else {
                sim_matrix_flat_cpp(mb_list)
            }
            if (!is.null(sim_matrix)) {
                if (output_type == "data.frame") {
                    sim_matrix <- data.frame(
                        i.clustering = rep(1:n_clusterings, n_clusterings),
                        j.clustering = rep(1:n_clusterings, each = n_clusterings),
                        element_sim = c(sim_matrix)
                    )
                }
                return(sim_matrix)
            }
        }
    }

    first_index <- unlist(sapply(1:(n_clusterings - 1), function(i) {
        rep(i, n_clusterings - i)
    }))
    second_index <- unlist(sapply(1:(n_clusterings - 1), function(i) {
        (i + 1):n_clusterings
    }))
    n_combinations <- n_clusterings * (n_clusterings - 1) / 2

    pair_ecs <- function(pair_index) {
        mean(element_sim_elscore(
            mb_list[[first_index[pair_index]]],
            mb_list[[second_index[pair_index]]],
            alpha = alpha
        ))
    }

    # Calculate the ecs between every pair of partitions. Use the registered
    # parallel backend when present; otherwise avoid foreach's sequential
    # overhead.
    use_parallel_workers <- isTRUE(use_parallel) &&
        foreach::getDoParWorkers() > 1L &&
        workers_have_native_clustassess()
    if (isTRUE(use_parallel) && foreach::getDoParWorkers() > 1L && !use_parallel_workers) {
        message("Registered parallel workers do not have the ClustAssess native library loaded; falling back to sequential execution for element_sim_matrix().")
    }
    if (use_parallel_workers) {
        i <- NA
        ecs_values <- foreach::foreach(
            i = seq_len(n_combinations),
            .packages = worker_packages_if_installed("ClustAssess"),
            .export = c("element_sim_elscore", "corrected_l1_mb_at_once", "corrected_l1_mb_cpp",
                        "encode_flat_disjoint_membership", "validate_flat_membership_labels",
                        "flat_labels_as_compared", "stop_for_missing_labels", "has_character_labels",
                        "validate_ecs_alpha", "validate_clustering_element_names", "extract_explicit_element_names"),
            .noexport = c("my_cluster"),
            .combine = "c"
        ) %dopar% {
            mean(element_sim_elscore(
                mb_list[[first_index[i]]],
                mb_list[[second_index[i]]],
                alpha = alpha
            ))
        }
    } else {
        ecs_values <- vapply(seq_len(n_combinations), pair_ecs, numeric(1))
    }

    sim_matrix <- matrix(NA, nrow = n_clusterings, ncol = n_clusterings)
    sim_matrix[lower.tri(sim_matrix, diag = FALSE)] <- ecs_values
    sim_matrix <- t(sim_matrix)
    sim_matrix[lower.tri(sim_matrix, diag = FALSE)] <- ecs_values
    diag(sim_matrix) <- 1

    if (output_type == "data.frame") {
        sim_matrix <- data.frame(
            i.clustering = rep(
                1:n_clusterings,
                n_clusterings
            ),
            j.clustering = rep(1:n_clusterings,
                each = n_clusterings
            ),
            element_sim = c(sim_matrix)
        )
    }

    return(sim_matrix)
}

# determine whether two flat disjoint membership vectors are identical
are_identical_memberships <- function(mb1, mb2) {
    if (length(mb1) != length(mb2)) {
        return(FALSE)
    }

    # Canonical first-seen ids compare the partition pattern rather than the
    # numeric label range. This handles relabelled memberships with unused
    # numeric values without allocating a range-sized contingency table.
    ids1 <- match(mb1, unique(mb1))
    ids2 <- match(mb2, unique(mb2))
    identical(ids1, ids2)
}

canonical_membership_key <- function(mb) {
    # Match the exact comparator's label equivalence. Converting numbers to
    # text can collapse distinct labels through rounding.
    ids <- match(mb, unique(mb))
    n_clusters <- if (length(ids) == 0) {
        0L
    } else {
        max(ids)
    }
    paste(length(ids), n_clusters, rlang::hash(ids), sep = ":")
}

has_missing_labels <- function(partition_list) {
    any(vapply(partition_list, function(partition) {
        inherits(partition$mb, c("numeric", "integer", "factor", "character")) && anyNA(partition$mb)
    }, logical(1)))
}

# Whether two flat membership vectors give the same partition by the check
# that 1.2.0 merged identical partitions with. It compared character and
# factor labels through table(), which leaves out the elements with a missing
# label in either vector and keeps the unused levels of a factor. It compared
# other labels in native code, as they are compared (flat_labels_as_compared()
# stops where that code failed), in a table over the range of their integer
# values: unused values in a range made two labellings of one partition
# different, and labels that differ only after the decimal point were the
# same. Numeric vectors of different lengths are not the same partition here.
# Labels that are not integers for 1.2.0, and objects other than vectors, are
# compared as in 1.3.0.
are_identical_memberships_1_2_0 <- function(mb1, mb2) {
    if (inherits(mb1, c("character", "factor")) || inherits(mb2, c("character", "factor"))) {
        contingency_table <- table(mb1, mb2) != 0
        if (nrow(contingency_table) != ncol(contingency_table)) {
            return(FALSE)
        }
        # only singleton clusters
        if (nrow(contingency_table) == length(mb1)) {
            return(TRUE)
        }
        return(all(colSums(contingency_table) == 1) && all(rowSums(contingency_table) == 1))
    }
    pair <- flat_labels_as_compared(list(mb1, mb2))
    if (length(mb1) != length(mb2)) {
        return(FALSE)
    }
    if (!inherits(mb1, c("numeric", "integer")) || !inherits(mb2, c("numeric", "integer")) ||
        length(mb1) == 0) {
        return(are_identical_memberships(mb1, mb2))
    }
    labels1 <- suppressWarnings(as.integer(pair[[1]]))
    labels2 <- suppressWarnings(as.integer(pair[[2]]))
    if (anyNA(labels1) || anyNA(labels2)) {
        return(are_identical_memberships(mb1, mb2))
    }
    # the rows and columns of the table: the ranges of the labels
    n_rows <- as.numeric(max(labels1)) - min(labels1) + 1
    n_columns <- as.numeric(max(labels2)) - min(labels2) + 1
    if (n_rows != n_columns) {
        return(FALSE)
    }
    # only singleton clusters
    if (n_rows == length(mb1)) {
        return(TRUE)
    }
    # one nonzero cell in each row and column: every value of both ranges is
    # used, each with one value of the other
    length(unique(labels1)) == n_rows && length(unique(labels2)) == n_columns &&
        nrow(unique(cbind(labels1, labels2))) == n_rows
}

# 1.2.0 merged identical partitions also when some had missing labels: each
# partition joined the first partition kept before it that the check above
# found the same, and every two partitions kept were then compared, which
# failed for some missing labels. This merge does the same and stops with a
# clear error where 1.2.0 failed. Then the partitions kept without missing
# labels that give the same partition are merged, as 1.3.0 merges them
# (unused factor levels and label values do not matter there).
merge_partitions_with_missing_labels <- function(partition_list) {
    kept_partitions <- list(partition_list[[1]])
    for (partition in partition_list[-1]) {
        same_index <- NA_integer_
        for (j in seq_along(kept_partitions)) {
            if (are_identical_memberships_1_2_0(kept_partitions[[j]]$mb, partition$mb)) {
                same_index <- j
                break
            }
        }

        if (is.na(same_index)) {
            kept_partitions[[length(kept_partitions) + 1]] <- partition
        } else {
            kept_partitions[[same_index]]$freq <- kept_partitions[[same_index]]$freq + partition$freq
        }
    }

    # stop where 1.2.0 failed to compare two flat partitions it kept
    kept_mbs <- lapply(kept_partitions, function(partition) partition$mb)
    is_flat <- vapply(kept_mbs, inherits, logical(1), what = c("numeric", "integer", "factor", "character"))
    if (sum(is_flat) > 1) {
        flat_labels_as_compared(kept_mbs[is_flat])
    }

    merged_partitions <- list()
    for (partition in kept_partitions) {
        same_index <- NA_integer_
        if (!anyNA(partition$mb)) {
            for (j in seq_along(merged_partitions)) {
                merged_mb <- merged_partitions[[j]]$mb
                if (!anyNA(merged_mb) && are_identical_memberships(merged_mb, partition$mb)) {
                    same_index <- j
                    break
                }
            }
        }

        if (is.na(same_index)) {
            merged_partitions[[length(merged_partitions) + 1]] <- partition
        } else {
            merged_partitions[[same_index]]$freq <- merged_partitions[[same_index]]$freq + partition$freq
        }
    }
    merged_partitions
}

# merge partitions that are identical (meaning the ecs threshold is 1)
# the order parameter is indicating whether to sort the merged objects
# based on their frequency
merge_identical_partitions <- function(clustering_list) {
    # merge the same memberships into the same object
    n_partitions <- length(clustering_list)

    if (n_partitions == 1) {
        return(clustering_list)
    }

    merged_partitions <- list()
    key_to_indices <- new.env(parent = emptyenv())

    for (i in seq_len(n_partitions)) {
        key <- canonical_membership_key(clustering_list[[i]]$mb)
        candidate_indices <- key_to_indices[[key]]
        assigned_partition <- NA_integer_

        if (!is.null(candidate_indices)) {
            for (j in candidate_indices) {
                if (are_identical_memberships(merged_partitions[[j]]$mb, clustering_list[[i]]$mb)) {
                    assigned_partition <- j
                    break
                }
            }
        }

        if (!is.na(assigned_partition)) {
            merged_partitions[[assigned_partition]]$freq <-
                merged_partitions[[assigned_partition]]$freq + clustering_list[[i]]$freq
        } else {
            merged_partitions[[length(merged_partitions) + 1]] <- clustering_list[[i]]
            key_to_indices[[key]] <- c(candidate_indices, length(merged_partitions))
        }
    }

    merged_partitions
}

# merge the partitions when the ecs threshold is not 1
merge_partitions_ecs <- function(partition_list, ecs_thresh = 0.99) {
    partition_groups <- list()
    nparts <- length(partition_list)

    if (nparts == 1) {
        return(partition_list)
    }

    # calculate the pairwise ecs between the partitions; as in 1.2.0, each is
    # the mean of the per-element scores
    sim_matrix <- element_sim_matrix_flat_disjoint(
        lapply(partition_list, function(x) {
            x$mb
        }),
        use_parallel = FALSE
    )

    for (i in 1:nparts) {
        sim_matrix[i, i] <- NA
        partition_groups[[as.character(i)]] <- i
    }

    while (length(partition_groups) > 1) {
        # if the similarity between any pair of partitions is below the threshold
        # we do not perform any merging
        if (max(sim_matrix, na.rm = TRUE) < ecs_thresh) {
            break
        }

        # find the pair of partitions that are the most similar wrt ECS
        index <- which.max(sim_matrix)[1]
        first_cluster <- index %% nparts

        second_cluster <- index %/% nparts + 1
        if (first_cluster == 0) {
            first_cluster <- nparts
            second_cluster <- second_cluster - 1
        }

        # update the partition group of the first partition, where we add the second one
        partition_groups[[as.character(first_cluster)]] <- c(
            partition_groups[[as.character(first_cluster)]],
            partition_groups[[as.character(second_cluster)]]
        )
        # remove the partition group of the second partition that will be merged
        partition_groups[[as.character(second_cluster)]] <- NULL

        # update both triangles symmetrically under complete linkage so
        # which.max(sim_matrix) never selects an obsolete similarity value
        for (i in as.numeric(names(partition_groups))) {
            if (i == first_cluster) {
                next
            }
            new_sim <- min(
                sim_matrix[first_cluster, i],
                sim_matrix[i, first_cluster],
                sim_matrix[second_cluster, i],
                sim_matrix[i, second_cluster],
                na.rm = TRUE
            )
            sim_matrix[first_cluster, i] <- new_sim
            sim_matrix[i, first_cluster] <- new_sim
        }

        sim_matrix[second_cluster, ] <- NA
        sim_matrix[, second_cluster] <- NA
    }

    merged_index <- 1
    merged_partitions <- list()

    # update the frequencies of the partition groups
    for (kept_partition in names(partition_groups)) {
        merged_partitions[[merged_index]] <- partition_list[[as.numeric(kept_partition)]]
        merged_partitions[[merged_index]]$freq <- sum(sapply(partition_groups[[kept_partition]], function(x) {
            partition_list[[as.numeric(x)]]$freq
        }))

        merged_index <- merged_index + 1
    }

    merged_partitions
}

#' Merge Partitions
#' @description Merge flat disjoint clusterings whose pairwise ECS score is
#' above a given threshold. The merging is done using a complete linkage approach.
#' @section Missing labels:
#' Flat membership vectors should not contain `NA` or `NaN`: remove or
#' explicitly assign missing elements before comparison. Where version 1.2.0
#' compared vectors with missing labels, they are compared as it compared them;
#' where it failed, they stop with an error (see the package NEWS for the
#' details and exceptions). Empty strings are valid labels.
#' A list of one partition compares nothing: it is returned as it is,
#' missing labels included.
#'
#' @param partition_list A list of flat disjoint membership vectors.
#' @param ecs_thresh A numeric: the ecs threshold.
#' @param order_logic Variable indicating the method of ordering the partitions.
#' It can take these three values:
#' - "freq": order the partitions based on their frequencies. The partition with
#' the highest frequency will be the first on the list (default).
#' - "avg_agreement": order the partitions based on their average agreement index.
#' The average agreement index of a partition is the mean ECS between that
#' partition and the partitions of the other repetitions, each partition
#' counted as often as it was found (its frequency after merging). When
#' merging leaves one partition, found by more than one repetition, its
#' agreement is 1; a single repetition has none. An agreement given with
#' that partition's input is kept.
#' The partition with the highest agreement will be  the first on the list.
#' Both "freq" and "avg_agreement" record this index as `avg_agreement`.
#' - "none": do not perform any ordering (not recommended). If selected, the
#' average agreement scores will not be calculated.
#' @param return_ecs_matrix A logical: if TRUE, the function will add the
#' ECS matrix to the return list, unless merging leaves one partition.
#' Defaults to FALSE.
#' @param check_ties A logical value that indicates whether to check for ties
#' in the highest frequency partitions or not. If TRUE, the function will put
#' at the first position the partition that has the highest similarity
#' with the other partitions. Defaults to `TRUE`.
#' @return a list of the merged partitions, together with their associated
#' ECC score. If `return_ecs_matrix` is set to TRUE and merging leaves more
#' than one partition, the function will also return the ECS matrix.
#' @export
#' @examples
#' initial_list <- list(c(1, 1, 2), c(2, 2, 2), c("B", "B", "A"))
#' merge_partitions(initial_list, 1)
merge_partitions <- function(partition_list,
                             ecs_thresh = 1,
                             order_logic = c("freq", "avg_agreement", "none"),
                             return_ecs_matrix = FALSE,
                             check_ties = TRUE) {
    # check the parameters
    if (!is.numeric(ecs_thresh) || length(ecs_thresh) > 1) {
        stop("ecs_thresh parameter should be numeric")
    }

    order_logic <- order_logic[1]
    if (!(order_logic %in% c("freq", "avg_agreement", "none"))) {
        stop("order parameter should be either `freq`, `avg_agreement` or `none`")
    }

    # check the type of object that is provided in the list
    if (!inherits(partition_list[[1]], "list")) { # the elements should be membership vectors
        partition_list <- lapply(partition_list, function(x) {
            list(
                mb = x,
                freq = 1
            )
        })
    } else {
        # the list contains the partition field, created by `get_resolution_importance` method
        if ("partitions" %in% names(partition_list)) {
            return(merge_partitions(
                partition_list$partitions,
                ecs_thresh,
                order_logic,
                return_ecs_matrix,
                check_ties
            ))
        }
        # the case with list of lists of partitions
        if (!all(c("mb", "freq") %in% names(partition_list[[1]]))) {
            return(lapply(partition_list, function(sublist) {
                merge_partitions(
                    sublist,
                    ecs_thresh,
                    order_logic,
                    return_ecs_matrix,
                    check_ties
                )
            }))
        }
    }

    # Missing labels are compared as 1.2.0 compared them; where it failed,
    # the comparison stops with a clear error. A single partition is returned
    # as it is, missing labels included.
    orig_freqs <- vapply(partition_list, function(x) {
        if (is.list(x) && "freq" %in% names(x)) as.numeric(x$freq) else 1
    }, numeric(1))
    if (any(!is.finite(orig_freqs)) || any(orig_freqs < 0) || any(orig_freqs != floor(orig_freqs))) {
        stop("Partition frequencies in partition_list must be finite non-negative whole numbers.")
    }
    if (!is.finite(sum(orig_freqs)) || sum(orig_freqs) < 1) {
        stop("Partition frequencies in partition_list must have a finite positive total.")
    }
    if (length(partition_list) > 1L) {
        validate_clustering_element_names(lapply(partition_list, `[[`, "mb"))
    }
    # Drop zero-frequency partitions before merging so unobserved partitions
    # can never become representatives or alter approximate-merge groupings.
    if (any(orig_freqs == 0)) {
        partition_list <- partition_list[orig_freqs > 0]
    }
    if (ecs_thresh == 1 && length(partition_list) > 1 && has_missing_labels(partition_list)) {
        part_list <- merge_partitions_with_missing_labels(partition_list)
    } else if (ecs_thresh == 1) {
        # if the threshold is 1, apply the identical merging
        part_list <- merge_identical_partitions(partition_list)
    } else {
        # otherwise merge the partitions using the `merge_partitions_ecs` function
        part_list <- merge_partitions_ecs(partition_list, ecs_thresh)
    }

    part_freqs <- vapply(part_list, function(x) as.numeric(x$freq), numeric(1))
    if (any(!is.finite(part_freqs)) || any(part_freqs < 0) || any(part_freqs != floor(part_freqs)) ||
        !is.finite(sum(part_freqs)) || sum(part_freqs) < 1) {
        stop("Partition frequencies in partition_list must be finite non-negative whole numbers with a positive total.")
    }

    if (length(part_list) == 1) {
        # Every repetition found this partition, so it agrees fully with the
        # other repetitions. A single repetition has no other to agree with.
        # An agreement given with the input is kept, as in 1.2.0.
        if (order_logic != "none" && is.null(part_list[[1]]$avg_agreement) && part_list[[1]]$freq > 1) {
            part_list[[1]]$avg_agreement <- 1
        }
        return(list(partitions = part_list, ecc = rep(1, length(part_list[[1]]$mb))))
    }

    weights <- vapply(part_list, function(x) {
        x$freq
    }, numeric(1))
    # Ordered results record each partition's average agreement with the other
    # partitions, whether or not the ordering needs it.
    needs_average_agreement <- order_logic %in% c("freq", "avg_agreement")
    needs_ecs_matrix <- return_ecs_matrix || needs_average_agreement

    consistency <- weighted_element_consistency(
        clustering_list = lapply(part_list, function(x) {
            x$mb
        }),
        weights = weights,
        calculate_sim_matrix = needs_ecs_matrix
    )

    ecc <- if (needs_ecs_matrix) {
        consistency$ecc
    } else {
        consistency
    }

    if (order_logic == "none") {
        if (return_ecs_matrix) {
            return(list(partitions = part_list, ecc = ecc, ecs_matrix = consistency$ecs_matrix))
        }
        return(list(partitions = part_list, ecc = ecc))
    }

    if (needs_average_agreement) {
        # Average agreement is partition-level; use frequencies after merging.
        n_unique_parts <- nrow(consistency$ecs_matrix)
        n_total_parts <- sum(weights)
        average_agreement <- vapply(seq_len(n_unique_parts), function(i) {
            total_sim <- (part_list[[i]]$freq - 1) / (n_total_parts - 1)
            for (j in seq_len(ncol(consistency$ecs_matrix))) {
                if (i != j) {
                    total_sim <- total_sim +
                        consistency$ecs_matrix[i, j] * part_list[[j]]$freq / (n_total_parts - 1)
                }
            }
            total_sim
        }, numeric(1))

        for (i in seq_len(nrow(consistency$ecs_matrix))) {
            part_list[[i]]$avg_agreement <- average_agreement[i]
        }
    }

    ordered_indices <- order(vapply(part_list, function(x) {
        x[[order_logic]]
    }, numeric(1)), decreasing = TRUE)

    check_ties <- check_ties && length(part_list) > 1

    if (check_ties) {
        second_key <- setdiff(c("freq", "avg_agreement"), order_logic)
        reference_value <- part_list[[ordered_indices[[1]]]][[order_logic]]
        tied_positions <- ordered_indices[vapply(ordered_indices, function(i) {
            part_list[[i]][[order_logic]] == reference_value
        }, logical(1))]

        if (length(tied_positions) > 1) {
            tied_positions <- tied_positions[order(vapply(tied_positions, function(i) {
                part_list[[i]][[second_key]]
            }, numeric(1)), decreasing = TRUE)]
            ordered_indices[seq_along(tied_positions)] <- tied_positions
        }
    }

    part_list <- part_list[ordered_indices]

    if (!return_ecs_matrix) {
        return(list(partitions = part_list, ecc = ecc))
    }

    consistency$ecs_matrix <- consistency$ecs_matrix[ordered_indices, ordered_indices, drop = FALSE]

    return(list(partitions = part_list, ecc = ecc, ecs_matrix = consistency$ecs_matrix))
}

#' Element-Wise Consistency Between a Set of Clusterings
#' @description Inspect the consistency of a set of clusterings by calculating
#' their element-wise clustering consistency (also known as element-wise frustration).
#' @inheritSection element_sim Missing labels
#'
#' @param clustering_list The list of clustering results, each of which is either:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param alpha A numeric giving the personalized PageRank damping factor;
#' 1 - alpha is the restart probability for the PPR random walk.
#' @param ppr_implementation Choose a implementation for personalized
#' page-rank calculation:
#' * "prpack": use PPR algorithms in igraph.
#' * "power_iteration": use power_iteration method.
#' @param row_normalize Whether to normalize all rows in clustering_result
#' so they sum to one before calculating ECS. It is recommended to set this to
#' TRUE, which will lead to slightly different ECS values compared to clusim.
#' @param r A numeric hierarchical scaling parameter.
#' @param rescale_path_type A string; rescale the hierarchical height by:
#' * "max" : the maximum path from the root.
#' * "min" : the minimum path form the root.
#' * "linkage" : use the linkage distances in the clustering.
#' @param dist_rescaled A logical: if TRUE, the linkage distances are linearly
#' rescaled to be in-between 0 and 1.
#'
#' @return A vector containing the element-wise consistency. If
#' `calculate_sim_matrix` is set to `TRUE`, the element similarity matrix
#' will be returned as well.
#' @export
#'
#' @references Gates, A. J., Wood, I. B., Hetrick, W. P., & Ahn, Y. Y. (2019).
#' Element-centric clustering comparison unifies overlaps and hierarchy.
#' Scientific reports, 9(1), 1-13. https://doi.org/10.1038/s41598-019-44892-y
#' @examples
#' # cluster across 20 random seeds
#' clustering.list <- lapply(1:20, function(x) kmeans(mtcars, centers = 3)$cluster)
#' element_consistency(clustering.list)
element_consistency <- function(clustering_list,
                                alpha = 0.9,
                                r = 1,
                                rescale_path_type = "max",
                                ppr_implementation = "prpack",
                                dist_rescaled = FALSE,
                                row_normalize = TRUE) {
    # Membership vectors are checked for missing labels when merge_partitions()
    # compares them below, as in 1.2.0.

    validate_ecs_alpha(alpha)
    # check if all objects are flat disjoint membership vectors
    are_all_flat_disjoint <- sapply(clustering_list, function(x) {
        inherits(x, c("numeric", "integer", "factor", "character"))
    })

    are_all_viable_objects <- sapply(clustering_list, function(x) {
        is.matrix(x) | inherits(x, "Matrix") | inherits(x, "hclust")
    })

    if (any(!are_all_flat_disjoint & !are_all_viable_objects)) {
        stop("Please ensure each entry in clustering_list is from these following classes: numeric, factor, character, matrix, Matrix, hclust.")
    }

    # if the condition is met, perform element consistency using only the membership vector
    if (all(are_all_flat_disjoint == TRUE)) {
        # merge the identical partitions into the same object
        if (length(clustering_list) == 1) {
            stop("At least two clusterings are required to calculate the consistency.")
        }

        final_clustering_list <- merge_partitions(
            partition_list = clustering_list,
            ecs_thresh = 1,
            order_logic = "none",
            return_ecs_matrix = FALSE
        )

        return(final_clustering_list$ecc)
    }

    validate_clustering_element_names(clustering_list)

    clustering_list <- create_clustering_list(
        object_list = clustering_list,
        alpha = alpha,
        r = r,
        rescale_path_type = rescale_path_type,
        ppr_implementation = ppr_implementation,
        dist_rescaled = dist_rescaled,
        row_normalize = row_normalize
    )

    # calculate the consistency between the Clustering objects
    n.clusterings <- length(clustering_list)
    if (n.clusterings <= 1) {
        stop("At least two clusterings are required to calculate the consistency.")
    }

    consistency <- rep(0, length(clustering_list[[1]]))

    for (i in 1:(n.clusterings - 1)) {
        i.aff <- clustering_list[[i]]@affinity_matrix
        for (j in (i + 1):n.clusterings) {
            j.aff <- clustering_list[[j]]@affinity_matrix

            consistency <- consistency + corrected_L1(i.aff, j.aff, alpha)
        }
    }
    consistency <- consistency / (n.clusterings * (n.clusterings - 1) / 2)
    return(consistency)
}

#' Weighted Element-Centric Consistency
#' @description Calculate the weighted element-centric consistency of a set of
#' clusterings. The weights are used to give more importance to some clusterings
#' over others.
#' @inheritSection element_sim Missing labels
#'
#' @param clustering_list The list of clustering results, each of which is either:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param weights A numeric vector of finite non-negative whole-number
#' replication counts for each clustering in `clustering_list` (summing to at
#' least 2). If `NULL`, all weights equal 1. Defaults to `NULL`.
#' @param calculate_sim_matrix A logical value that indicates whether to
#' calculate the similarity matrix or not along with the consistency score.
#' Defaults to `FALSE`.
#'
#' @return A vector containing the weighted element-wise consistency. If
#' `calculate_sim_matrix` is set to `TRUE`, the element similarity matrix
#' will be returned as well.
#'
#' @note Let \eqn{W = \sum_{i} w_i}. The weighted ECC averages over unordered
#' pairs of replicated partitions:
#' \eqn{\displaystyle \frac{\sum_{i} w_i (w_i - 1) / 2 + \sum_{i < j} w_i w_j \, \mathrm{ECS}(i, j)}{W (W - 1) / 2}}.
#'
#' @export
#' @examples
#' # cluster across 20 random seeds
#' clustering_list <- lapply(1:20, function(x) kmeans(mtcars, centers = 3)$cluster)
#' weights <- sample(1:10, 20, replace = TRUE)
#' weighted_element_consistency(clustering_list, weights = weights)
weighted_element_consistency <- function(clustering_list,
                                         weights = NULL,
                                         calculate_sim_matrix = FALSE) {
    # Missing labels are compared as 1.2.0 compared them, pair by pair (see
    # element_sim_elscore()); where it failed, a clear error.
    n_clusterings <- length(clustering_list)

    if (n_clusterings <= 1) {
        stop("At least two clusterings are required to calculate the consistency.")
    }

    if (is.null(weights)) {
        weights <- rep(1, n_clusterings)
    } else {
        if (!is.numeric(weights) || length(weights) != n_clusterings ||
            any(!is.finite(weights)) || any(weights < 0)) {
            stop("weights must be a finite non-negative numeric vector of the same length as clustering_list.")
        }
        if (any(weights != floor(weights))) {
            stop("weights must be finite non-negative whole-number replication counts.")
        }
        total_w <- sum(weights)
        norm_check <- total_w * (total_w - 1) / 2
        if (!is.finite(total_w) || !is.finite(norm_check)) {
            stop("weights sum is too large for finite pair normalization.")
        }
        if (norm_check <= 0) {
            stop("weights must sum to a value greater than 1.")
        }
    }

    # Fast native path preserving exact 1.2.0 IEEE-754 arithmetic, summation
    # order, element names, and .Random.seed behavior for clean flat partitions.
    is_plain_flag <- is.logical(calculate_sim_matrix) &&
        length(calculate_sim_matrix) == 1L &&
        !is.na(calculate_sim_matrix)
    native_kind <- if (is_plain_flag) {
        classify_flat_disjoint_list_for_native(clustering_list, weights)
    } else {
        NULL
    }
    if (!is.null(native_kind)) {
        native_result <- if (native_kind == "char") {
            weighted_ecc_flat_char_cpp(clustering_list, as.numeric(weights), calculate_sim_matrix)
        } else {
            weighted_ecc_flat_cpp(clustering_list, as.numeric(weights), calculate_sim_matrix)
        }
        if (!is.null(native_result)) {
            first_names <- names(clustering_list[[1]])
            if (!is.null(first_names)) {
                if (isTRUE(calculate_sim_matrix)) {
                    names(native_result$ecc) <- first_names
                } else {
                    names(native_result) <- first_names
                }
            }
            return(native_result)
        }
    }

    if (calculate_sim_matrix) {
        ecs_sim_matrix <- matrix(0, nrow = n_clusterings, ncol = n_clusterings)
    }

    # As in 1.2.0, compare the pairs one at a time and add their scores in this
    # order. The stability workflows compare these values with each other, so
    # another order, which can change their last bits, could change a choice.
    consistency <- 0
    total_weights <- sum(weights)
    norm_factor <- total_weights * (total_weights - 1) / 2
    for (i in seq_len(n_clusterings - 1)) {
        # add the ecc of 1 for identical partitions
        consistency <- consistency + weights[i] / norm_factor * (weights[i] - 1) / 2

        for (j in seq(from = i + 1, to = n_clusterings)) {
            current_ecs <- element_sim_elscore(clustering_list[[i]], clustering_list[[j]])
            if (calculate_sim_matrix) {
                ecs_sim_matrix[i, j] <- mean(current_ecs)
                ecs_sim_matrix[j, i] <- ecs_sim_matrix[i, j]
            }

            consistency <- consistency + current_ecs * weights[i] / norm_factor * weights[j]
        }

        if (calculate_sim_matrix) {
            ecs_sim_matrix[i, i] <- 1
        }
    }
    consistency <- consistency + weights[n_clusterings] / norm_factor * (weights[n_clusterings] - 1) / 2

    if (!calculate_sim_matrix) {
        return(consistency)
    }

    ecs_sim_matrix[n_clusterings, n_clusterings] <- 1

    return(list(ecc = consistency, ecs_matrix = ecs_sim_matrix))
}

# Determine whether a list of flat disjoint partitions can use the exact native
# batch path without altering 1.2.0 arithmetic, names, missing-label handling,
# or .Random.seed behavior. Returns "num", "char", or NULL (fallback to R).
classify_flat_disjoint_list_for_native <- function(clustering_list, weights = NULL) {
    n_clusterings <- length(clustering_list)
    if (n_clusterings < 2L) {
        return(NULL)
    }
    first <- clustering_list[[1]]
    if (!inherits(first, c("numeric", "integer", "factor", "character")) ||
        (!is.factor(first) && is.object(first)) || is.array(first)) {
        return(NULL)
    }
    n <- length(first)
    if (n == 0L) {
        return(NULL)
    }
    if (!is.null(weights)) {
        if (!is.numeric(weights) || is.object(weights) || length(weights) != n_clusterings || anyNA(weights)) {
            return(NULL)
        }
        if (n == 1L && !is.null(names(weights))) {
            return(NULL)
        }
        total_weights <- suppressWarnings(sum(weights))
        if (is.na(total_weights) || !is.finite(total_weights)) {
            return(NULL)
        }
        norm_factor <- total_weights * (total_weights - 1) / 2
        if (is.na(norm_factor) || !is.finite(norm_factor) || norm_factor == 0) {
            return(NULL)
        }
    }
    first_is_char <- is.character(first)
    first_names <- names(first)
    if (!is.null(first_names) && anyNA(first_names)) {
        return(NULL)
    }
    for (i in seq_len(n_clusterings)) {
        x <- clustering_list[[i]]
        if (!inherits(x, c("numeric", "integer", "factor", "character")) ||
            (!is.factor(x) && is.object(x)) || is.array(x)) {
            return(NULL)
        }
        if (is.character(x) != first_is_char) {
            return(NULL)
        }
        if (length(x) != n || !identical(names(x), first_names) || anyNA(x)) {
            return(NULL)
        }
    }
    if (first_is_char) "char" else "num"
}

# 1.2.0 compared a pair of membership vectors in R code when either had
# character labels, and in native code otherwise. The native functions create
# R's random number state (.Random.seed) when there is none; the R code left
# it alone.
has_character_labels <- function(memberships) {
    any(vapply(memberships, is.character, logical(1)))
}

validate_flat_membership_labels <- function(mb) {
    if (inherits(mb, c("numeric", "integer", "factor", "character")) && anyNA(mb)) {
        stop_for_missing_labels()
    }
}

stop_for_missing_labels <- function() {
    stop("Flat cluster labels must not contain missing values (NA or NaN).", call. = FALSE)
}

# Flat membership vectors with missing labels (NA or NaN), compared with each
# other as 1.2.0 compared them. Where none had character labels, 1.2.0 used
# native code: a vector whose labels were all missing was one cluster, and a
# vector with only some missing labels stopped R. Where one had character
# labels, it used R code, which failed on any missing label. Here these
# failures stop with a clear error, and a vector whose labels are all missing
# is returned as one cluster.
flat_labels_as_compared <- function(memberships) {
    has_missing <- vapply(memberships, anyNA, logical(1))
    if (!any(has_missing)) {
        return(memberships)
    }
    all_missing <- vapply(memberships, function(mb) all(is.na(mb)), logical(1))
    if (has_character_labels(memberships) || any(has_missing & !all_missing)) {
        stop_for_missing_labels()
    }
    memberships[has_missing] <- lapply(memberships[has_missing], function(mb) {
        stats::setNames(rep(1L, length(mb)), names(mb))
    })
    memberships
}

encode_flat_disjoint_membership <- function(mb) {
    validate_flat_membership_labels(mb)
    # Native kernels index contingency tables with integer labels. Coercion
    # truncates fractional values, while indexing by the original range can
    # allocate huge tables for sparse ids, so encode arbitrary labels first.
    # This is the same label equivalence used by exact partition comparison.
    if (is.factor(mb)) {
        mb <- as.integer(mb)
    }
    if (is.numeric(mb) && !is.object(mb) && length(mb) > 0L) {
        label_range <- range(mb)
        # Reuse ordinary positive cluster ids, including doubles containing
        # whole numbers. The square-root bound limits a pair of such inputs
        # to at most one contingency-table entry per element.
        if (all(is.finite(label_range)) && label_range[1] >= 1 &&
            label_range[2] <= sqrt(length(mb)) &&
            (is.integer(mb) || all(mb == trunc(mb)))) {
            return(as.integer(mb))
        }
    }
    if (is.character(mb)) {
        return(match(mb, unique(mb)))
    }
    # Numbers keep their order, and factors the order of their levels, as in
    # 1.2.0: the average ECS adds its terms in the order of the clusters.
    match(mb, sort(unique(mb)))
}

#' Element-Wise Average Agreement Between a Set of Clusterings
#' @description Inspect how consistently of a set of clusterings agree with
#' a reference clustering by calculating their element-wise average agreement.
#' @inheritSection element_sim Missing labels
#'
#' @param reference_clustering The reference clustering, that each clustering in
#' clustering_list is compared to. It can be either:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param clustering_list The list of clustering results, each of which is either:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param alpha A numeric giving the personalized PageRank damping factor;
#' 1 - alpha is the restart probability for the PPR random walk.
#' @param ppr_implementation Choose a implementation for personalized
#' page-rank calculation:
#' * "prpack": use PPR algorithms in igraph.
#' * "power_iteration": use power_iteration method.
#' @param row_normalize Whether to normalize all rows in clustering_result
#' so they sum to one before calculating ECS. It is recommended to set this to
#' TRUE, which will lead to slightly different ECS values compared to clusim.
#' @param r A numeric hierarchical scaling parameter.
#' @param rescale_path_type A string; rescale the hierarchical height by:
#' * "max" : the maximum path from the root.
#' * "min" : the minimum path form the root.
#' * "linkage" : use the linkage distances in the clustering.
#' @param dist_rescaled A logical: if TRUE, the linkage distances are linearly
#' rescaled to be in-between 0 and 1.
#'
#' @return A vector containing the element-wise average agreement.
#' @export
#'
#' @references Gates, A. J., Wood, I. B., Hetrick, W. P., & Ahn, Y. Y. (2019).
#' Element-centric clustering comparison unifies overlaps and hierarchy.
#' Scientific reports, 9(1), 1-13. https://doi.org/10.1038/s41598-019-44892-y
#'
#' @examples
#' # perform k-means clustering across 20 random seeds
#' reference.clustering <- iris$Species
#' clustering.list <- lapply(1:20, function(x) kmeans(iris[, 1:4], centers = 3)$cluster)
#' element_agreement(reference.clustering, clustering.list)
element_agreement <- function(reference_clustering,
                              clustering_list,
                              alpha = 0.9,
                              r = 1,
                              rescale_path_type = "max",
                              ppr_implementation = "prpack",
                              dist_rescaled = FALSE,
                              row_normalize = TRUE) {
    validate_ecs_alpha(alpha)
    # check if all objects are flat disjoint membership vectors
    are_all_flat_disjoint <- sapply(clustering_list, function(x) {
        inherits(x, c("numeric", "integer", "factor", "character"))
    })

    are_all_viable_objects <- sapply(clustering_list, function(x) {
        is.matrix(x) | inherits(x, "Matrix") | inherits(x, "hclust")
    })

    # if the condition is met, perform element frustration using only the membership vector
    if (all(are_all_flat_disjoint == TRUE) &&
        inherits(reference_clustering, c("numeric", "integer", "factor", "character"))) {
        return(element_agreement_flat_disjoint(
            reference_clustering = reference_clustering,
            clustering_list = clustering_list,
            alpha = alpha
        ))
    }

    if (any(!are_all_flat_disjoint & !are_all_viable_objects) ||
        !(inherits(reference_clustering, c("numeric", "integer", "factor", "character", "matrix", "Matrix", "hclust")))) {
        stop("Please ensure reference_clustering and each entry in clustering_list is from these following classes: numeric, factor, character, matrix, Matrix, hclust.")
    }

    validate_clustering_element_names(c(list(reference_clustering), clustering_list))

    clustering_list <- create_clustering_list(
        object_list = clustering_list,
        alpha = alpha,
        r = r,
        rescale_path_type = rescale_path_type,
        ppr_implementation = ppr_implementation,
        dist_rescaled = dist_rescaled,
        row_normalize = row_normalize
    )

    # create Clustering object for the reference clustering
    if (inherits(reference_clustering, "hclust")) {
        reference_clustering <- create_clustering(
            clustering_result = reference_clustering,
            alpha = alpha,
            r = r,
            rescale_path_type = rescale_path_type,
            ppr_implementation = ppr_implementation,
            dist_rescaled = dist_rescaled
        )
    } else if (is.matrix(reference_clustering) | inherits(reference_clustering, "Matrix")) {
        reference_clustering <- create_clustering(
            clustering_result = reference_clustering,
            alpha = alpha,
            ppr_implementation = ppr_implementation,
            row_normalize = row_normalize
        )
    } else {
        reference_clustering <- create_clustering(
            clustering_result = reference_clustering,
            alpha = alpha
        )
    }

    # calculate the average element agreement between the clustering list and the reference
    n.clusterings <- length(clustering_list)
    avg_agreement <- rep(0, length(clustering_list[[1]]))
    ref_aff <- reference_clustering@affinity_matrix
    for (i in 1:n.clusterings) {
        i.aff <- clustering_list[[i]]@affinity_matrix
        avg_agreement <- avg_agreement + corrected_L1(ref_aff, i.aff, alpha)
    }
    avg_agreement <- avg_agreement / n.clusterings
    return(avg_agreement)
}

# calculate the element agreement when the clustering list and the reference
# are flat disjoint membership vectors
element_agreement_flat_disjoint <- function(reference_clustering,
                                            clustering_list,
                                            alpha = 0.9) {
    n_points <- length(reference_clustering)
    for (mb_vector in clustering_list) {
        if (length(mb_vector) != n_points) {
            stop("The partitions do not have the same length")
        }
    }
    validate_clustering_element_names(c(list(reference_clustering), clustering_list))

    validate_flat_membership_labels(reference_clustering)

    obj <- NA

    # calculate the average of the ecs between one member of the clustering list
    # and the reference clustering; as 1.2.0, with the arithmetic of
    # corrected_l1_mb() for every type of label
    avg_agreement <- foreach::foreach(
        obj = clustering_list,
        .export = c("corrected_l1_mb_at_once", "corrected_l1_mb_cpp", "encode_flat_disjoint_membership",
                    "validate_flat_membership_labels"),
        .combine = "+"
    ) %do% {
        corrected_l1_mb_at_once(reference_clustering, obj)
    }

    return(avg_agreement / length(clustering_list))
}

# create a list of Clustering objects
create_clustering_list <- function(object_list,
                                   alpha = 0.9,
                                   r = 1,
                                   rescale_path_type = "max",
                                   ppr_implementation = "prpack",
                                   dist_rescaled = FALSE,
                                   row_normalize = TRUE) {
    build_one <- function(obj) {
        if (inherits(obj, "hclust")) {
            return(create_clustering(
                clustering_result = obj,
                alpha = alpha,
                r = r,
                rescale_path_type = rescale_path_type,
                ppr_implementation = ppr_implementation,
                dist_rescaled = dist_rescaled
            ))
        }

        if (is.matrix(obj) || inherits(obj, "Matrix")) {
            return(create_clustering(
                clustering_result = obj,
                alpha = alpha,
                ppr_implementation = ppr_implementation,
                row_normalize = row_normalize
            ))
        }

        create_clustering(
            clustering_result = obj,
            alpha = alpha
        )
    }

    n_workers <- foreach::getDoParWorkers()
    use_parallel <- !is.na(n_workers) && n_workers > 1L && workers_have_native_clustassess()
    if (!is.na(n_workers) && n_workers > 1L && !use_parallel) {
        message("Registered parallel workers do not have the ClustAssess native library loaded; falling back to sequential execution for create_clustering_list().")
    }
    if (!use_parallel) {
        return(lapply(object_list, build_one))
    }

    obj <- NA
    clustering_list <- foreach::foreach(
        obj = object_list,
        .packages = worker_packages_if_installed("ClustAssess"),
        .export = "create_clustering"
    ) %dopar% {
        build_one(obj)
    }

    return(clustering_list)
}

#' @importClassesFrom Matrix Matrix
setOldClass("Matrix::Matrix")
#' The Clustering Class
#' @description A class containing relevant data for comparing clusterings,
#' including the affinity matrix for the Clustering.
#'
#' @slot names A character vector of element names; will be 1:n_elements if no
#' names were available when creating the Clustering object.
#' @slot n_elements A numeric giving the number of elements.
#' @slot is_hierarchical A logical indicating whether the clustering is
#' hierarchical or flat.
#' @slot is_disjoint A logical indicating whether the clustering is disjoint or
#' overlapping.
#' @slot alpha A numeric giving the personalized PageRank damping factor;
#' 1 - alpha is the restart probability for the PPR random walk.
#' @slot r A numeric hierarchical scaling parameter.
#' @slot elm2clu_dict A list giving the clusters each element is a member of.
#' @slot clu2elm_dict A list giving the element members of each cluster.
#' @slot affinity_matrix A Matrix containing the personalized pagerank
#' equilibrium distribution.
#'
#' @keywords internal
Clustering <- setClass(
    "Clustering",
    representation(
        names = "character",
        n_elements = "numeric",
        is_hierarchical = "logical",
        is_disjoint = "logical",
        alpha = "numeric",
        r = "numeric",
        elm2clu_dict = "list",
        clu2elm_dict = "list",
        affinity_matrix = "matrix"
    )
)

#' Create Clustering Object
#' @description Creates a Clustering object from the output of a clustering
#' method.
#' @inheritSection element_sim Missing labels
#'
#' @param clustering_result The clustering result, either:
#' * A numeric/character/factor vector of cluster labels for each element.
#' * A samples x clusters matrix/Matrix::Matrix of nonzero membership values.
#' * An hclust object.
#' @param alpha A numeric giving the personalized PageRank damping factor;
#' 1 - alpha is the restart probability for the PPR random walk.
#' @param ppr_implementation Choose a implementation for personalized
#' page-rank calculation:
#' * "prpack": use PPR algorithms in igraph.
#' * "power_iteration": use power_iteration method.
#' @param row_normalize Whether to normalize all rows in clustering_result
#' so they sum to one before calculating ECS. It is recommended to set this to
#' TRUE, which will lead to slightly different ECS values compared to clusim.
#' @param r A numeric hierarchical scaling parameter.
#' @param rescale_path_type A string; rescale the hierarchical height by:
#' * "max" : the maximum path from the root.
#' * "min" : the minimum path form the root.
#' * "linkage" : use the linkage distances in the clustering.
#' @param dist_rescaled A logical: if TRUE, the linkage distances are linearly
#' rescaled to be in-between 0 and 1.
#' @param ... This argument is not used.
#'
#' @return A Clustering object.
#'
#' @keywords internal
setGeneric(
    "create_clustering",
    function(clustering_result, ...) {
        # A missing label gives its element no cluster, as in 1.2.0: the
        # comparisons with a hierarchical or an overlapping clustering use it.
        standardGeneric("create_clustering")
    }
)

#' @describeIn create_clustering Create Clustering Object from Numeric Vector
setMethod(
    "create_clustering",
    signature(clustering_result = "numeric"),
    function(clustering_result,
             alpha = 0.9) {
        # preserve full double equality instead of text rounding while keeping NAs
        element.names <- names(clustering_result)
        non_na <- !is.na(clustering_result)
        encoded <- rep(NA_character_, length(clustering_result))
        if (any(non_na)) {
            vals <- clustering_result[non_na]
            encoded[non_na] <- as.character(match(vals, unique(vals)))
        }
        clustering_result <- encoded
        names(clustering_result) <- element.names

        # create Clustering object in separate function
        return(create_flat_disjoint_clustering(
            clustering_result,
            alpha
        ))
    }
)

#' @describeIn create_clustering Create Clustering Object from Integer Vector
setMethod(
    "create_clustering",
    signature(clustering_result = "integer"),
    function(clustering_result,
             alpha = 0.9) {
        # convert to character
        element.names <- names(clustering_result)
        clustering_result <- as.character(clustering_result)
        names(clustering_result) <- element.names

        # create Clustering object in separate function
        return(create_flat_disjoint_clustering(
            clustering_result,
            alpha
        ))
    }
)

#' @describeIn create_clustering Create Clustering Object from Character Vector
setMethod(
    "create_clustering",
    signature(clustering_result = "character"),
    function(clustering_result,
             alpha = 0.9) {
        # create Clustering object in separate function
        return(create_flat_disjoint_clustering(
            clustering_result,
            alpha
        ))
    }
)

#' @describeIn create_clustering Create Clustering Object from Factor Vector
setMethod(
    "create_clustering",
    signature(clustering_result = "factor"),
    function(clustering_result,
             alpha = 0.9) {
        # convert to character
        element.names <- names(clustering_result)
        clustering_result <- as.character(clustering_result)
        names(clustering_result) <- element.names

        # create Clustering object in separate function
        return(create_flat_disjoint_clustering(
            clustering_result,
            alpha
        ))
    }
)

create_flat_disjoint_clustering <- function(clustering_result,
                                            alpha) {
    validate_ecs_alpha(alpha)
    # disjoint partitions
    n_elements <- length(clustering_result)

    # names of elements
    if (is.null(names(clustering_result))) {
        element.names <- as.character(1:n_elements)
    } else {
        element.names <- names(clustering_result)
    }

    # create dictionaries, or lists
    clu2elm_dict <- create_clu2elm_dict(clustering_result)
    elm2clu_dict <- list()

    # create object
    clustering <- methods::new("Clustering",
        n_elements = n_elements,
        is_hierarchical = FALSE,
        is_disjoint = TRUE,
        names = element.names,
        alpha = alpha,
        r = 0,
        elm2clu_dict = elm2clu_dict,
        clu2elm_dict = clu2elm_dict,
        affinity_matrix = matrix()
    )

    # calculate affinity matrix
    clustering@affinity_matrix <- ppr_partition(
        clustering,
        alpha
    )
    return(clustering)
}

#' @describeIn create_clustering Create Clustering Object from base matrix
setMethod(
    "create_clustering",
    signature(clustering_result = "matrix"),
    function(clustering_result,
             alpha = 0.9,
             ppr_implementation = "prpack",
             row_normalize = TRUE) {
        return(create_flat_overlapping_clustering(
            clustering_result,
            alpha,
            ppr_implementation,
            row_normalize
        ))
    }
)

#' @describeIn create_clustering Create Clustering Object from Matrix::Matrix
setMethod(
    "create_clustering",
    signature(clustering_result = "Matrix"),
    function(clustering_result,
             alpha = 0.9,
             ppr_implementation = "prpack",
             row_normalize = TRUE) {
        # convert clustering_result to base matrix
        clustering_result <- as.matrix(clustering_result)
        return(create_flat_overlapping_clustering(
            clustering_result,
            alpha,
            ppr_implementation,
            row_normalize
        ))
    }
)

create_flat_overlapping_clustering <- function(clustering_result,
                                               alpha,
                                               ppr_implementation,
                                               row_normalize) {
    validate_ecs_alpha(alpha)
    # soft clustering
    n_elements <- nrow(clustering_result)

    # check that entries are non-negative
    if (any(clustering_result < 0)) {
        stop("clustering_result should only contain non-negative entries.")
    }
    # check that each element belongs to at least one cluster
    if (any(rowSums(clustering_result) == 0)) {
        stop("Every element of clustering_result must be in at least one cluster.")
    }

    if (row_normalize) {
        # normalize clustering_result so each row sums to one
        clustering_result <- clustering_result / rowSums(clustering_result)
    }

    # names of elements
    if (is.null(rownames(clustering_result))) {
        element.names <- as.character(1:n_elements)
    } else {
        element.names <- rownames(clustering_result)
    }

    # create dictionaries, or lists
    clu2elm_dict <- list()
    elm2clu_dict <- create_elm2clu_dict_overlapping(clustering_result)

    # create object
    clustering <- methods::new("Clustering",
        n_elements = n_elements,
        is_hierarchical = FALSE,
        is_disjoint = FALSE,
        names = element.names,
        alpha = alpha,
        r = 0,
        elm2clu_dict = elm2clu_dict,
        clu2elm_dict = clu2elm_dict,
        affinity_matrix = matrix()
    )

    # create affinity matrix
    cielg <- make_cielg_overlapping(clustering_result)
    clustering@affinity_matrix <- numerical_ppr_scores(cielg,
        clustering,
        ppr_implementation =
            ppr_implementation
    )
    return(clustering)
}

setOldClass("hclust")
#' @describeIn create_clustering Create Clustering Object from hclust
setMethod(
    "create_clustering",
    signature(clustering_result = "hclust"),
    function(clustering_result,
             alpha = 0.9,
             r = 1,
             rescale_path_type = "max",
             ppr_implementation = "prpack",
             dist_rescaled = FALSE) {
        validate_ecs_alpha(alpha)
        # hierarchical partitions
        n_elements <- length(clustering_result$order)

        # names of elements
        if (is.null(clustering_result$labels)) {
            element.names <- as.character(1:n_elements)
        } else {
            element.names <- clustering_result$labels
        }

        # create dictionaries, or lists
        clu2elm_dict <- create_clu2elm_dict_hierarchical(clustering_result)
        elm2clu_dict <- create_elm2clu_dict_hierarchical(clustering_result)

        # create object
        clustering <- methods::new("Clustering",
            n_elements = n_elements,
            is_hierarchical = TRUE,
            is_disjoint = TRUE,
            names = element.names,
            alpha = alpha,
            r = r,
            elm2clu_dict = elm2clu_dict,
            clu2elm_dict = clu2elm_dict,
            affinity_matrix = matrix()
        )

        # create affinity matrix
        cielg <- make_cielg_hierarchical(
            clustering_result,
            clu2elm_dict,
            r,
            rescale_path_type,
            dist_rescaled
        )
        clustering@affinity_matrix <- numerical_ppr_scores(cielg,
            clustering,
            ppr_implementation =
                ppr_implementation
        )
        return(clustering)
    }
)

setGeneric("length")
#' Length of an Object
#' @description Get the number of elements in the Clustering.
#'
#' @param x The Clustering object.
#'
#' @return The number of elements.
#'
#' @keywords internal
setMethod(
    "length",
    signature(x = "Clustering"),
    function(x) {
        return(x@n_elements)
    }
)

setMethod(
    "show",
    signature(object = "Clustering"),
    function(object) {
        hierarchical <- if (object@is_hierarchical) "hierarchical" else "flat"
        overlapping <- if (object@is_disjoint) "disjoint" else "overlapping"
        cat(paste0(
            "A ", hierarchical, ", ", overlapping, " clustering of ",
            object@n_elements, " elements.\n"
        ))
    }
)

setGeneric("print")
#' Print an Object
#' @description Prints out information about the Clustering, including
#' number of elements.
#'
#' @param x The Clustering object.
#'
#' @return The printed character string.
#'
#' @keywords internal
setMethod(
    "print",
    signature(x = "Clustering"),
    function(x) {
        hierarchical <- if (x@is_hierarchical) "hierarchical" else "flat"
        overlapping <- if (x@is_disjoint) "disjoint" else "overlapping"
        print(paste0(
            "A ", hierarchical, ", ", overlapping, " clustering of ",
            x@n_elements, " elements."
        ))
    }
)
