#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix update_connectivity_cpp(NumericMatrix connectivity,
                                      IntegerVector sampling_indices,
                                      IntegerVector cluster_assignments) {
  const int n_total = connectivity.nrow();
  if (connectivity.ncol() != n_total) {
    stop("connectivity must be a square matrix.");
  }
  const int n_samples = sampling_indices.size();
  if (cluster_assignments.size() != n_samples) {
    stop("sampling_indices and cluster_assignments must have the same length.");
  }
  for (int i = 0; i < n_samples; i++) {
    const int idx = sampling_indices[i];
    if (idx == NA_INTEGER || idx < 1 || idx > n_total) {
      stop("sampling_indices must be valid 1-based indices within [1, nrow(connectivity)].");
    }
    if (cluster_assignments[i] == NA_INTEGER) {
      stop("cluster_assignments must not contain missing (NA) values.");
    }
  }

  for (int i_cell = 0; i_cell < (n_samples - 1); i_cell++) {
    const int cell_1 = sampling_indices[i_cell] - 1;

    for (int j_cell = (i_cell + 1); j_cell < n_samples; j_cell++) {
      const int cell_2 = sampling_indices[j_cell] - 1;

      if (cluster_assignments[i_cell] == cluster_assignments[j_cell]) {
        connectivity(cell_1, cell_2)++;
        connectivity(cell_2, cell_1)++;
      }
    }
    checkUserInterrupt();
  }
  return connectivity;
}
