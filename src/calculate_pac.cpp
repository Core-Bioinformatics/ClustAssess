#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
double calculate_pac_cpp(IntegerMatrix indicator,
                                NumericMatrix connectivity,
                                double lower_lim,
                                double upper_lim){

  const int n_samples = indicator.nrow();
  if (indicator.ncol() != n_samples ||
      connectivity.nrow() != n_samples ||
      connectivity.ncol() != n_samples) {
    stop("indicator and connectivity must be square matrices of the same dimensions.");
  }
  if (n_samples <= 1) {
    return 0.0;
  }

  double fraction_inside_interval = 0.0;

  for (int i_cell = 0; i_cell < (n_samples - 1); i_cell++) {
    for (int j_cell = (i_cell + 1); j_cell < n_samples; j_cell++) {

      // make sure we don't divide by zero
      const int ind = indicator(i_cell, j_cell);
      if (ind != 0) {
        const double cell_fraction = connectivity(i_cell, j_cell) /
          static_cast<double>(ind);

        if (cell_fraction > lower_lim && cell_fraction < upper_lim) {
          fraction_inside_interval++;
        }
      }
    }
    checkUserInterrupt();
  }
  const double total_pairs = static_cast<double>(n_samples) *
    static_cast<double>(n_samples - 1) / 2.0;
  return fraction_inside_interval / total_pairs;
}
