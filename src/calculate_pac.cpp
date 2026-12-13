#include <Rcpp.h>
#include <algorithm>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>
using namespace Rcpp;

namespace {

SEXP consensus_pac_tag() {
  static SEXP tag = Rf_install("ClustAssess_ConsensusPacState");
  return tag;
}

struct ConsensusPacState {
  int n_total;
  int n_k;
  double lower_lim;
  double upper_lim;
  std::size_t n_pairs;
  std::vector<std::size_t> row_offset;
  std::vector<int> indicator;
  std::vector<int> conn; // interleaved: conn[pair_idx * n_k + k_idx]
  std::vector<std::size_t> n_ambiguous;

  ConsensusPacState(int n_total_, int n_k_, double lower_lim_, double upper_lim_, std::size_t n_pairs_)
      : n_total(n_total_),
        n_k(n_k_),
        lower_lim(lower_lim_),
        upper_lim(upper_lim_),
        n_pairs(n_pairs_),
        row_offset(static_cast<std::size_t>(n_total_), 0),
        indicator(n_pairs_, 0),
        conn(n_pairs_ * static_cast<std::size_t>(n_k_), 0),
        n_ambiguous(static_cast<std::size_t>(n_k_), 0) {
    const std::size_t n = static_cast<std::size_t>(n_total_);
    for (int a = 0; a < n_total_; ++a) {
      const std::size_t aa = static_cast<std::size_t>(a);
      row_offset[aa] = aa * (2 * n - 1 - aa) / 2;
    }
  }
};

} // namespace

// [[Rcpp::export]]
SEXP consensus_pac_init_cpp(int n_total,
                            int n_k,
                            double lower_lim,
                            double upper_lim) {
  if (n_total < 0) {
    stop("n_total must be non-negative.");
  }
  if (n_k < 1) {
    stop("n_k must be at least 1.");
  }
  if (!R_finite(lower_lim) || !R_finite(upper_lim) ||
      lower_lim < 0.0 || upper_lim > 1.0 || lower_lim >= upper_lim) {
    stop("lower_lim and upper_lim must be finite values with 0 <= lower_lim < upper_lim <= 1.");
  }

  std::size_t n_pairs = 0;
  if (n_total > 1) {
    const std::size_t n = static_cast<std::size_t>(n_total);
    const std::size_t max_sz = std::numeric_limits<std::size_t>::max();
    if (n > 0 && (n - 1) > max_sz / n) {
      stop("n_total is too large to allocate packed pair tables.");
    }
    n_pairs = (n % 2 == 0) ? (n / 2) * (n - 1) : n * ((n - 1) / 2);
    const std::size_t nk_sz = static_cast<std::size_t>(n_k);
    if (n_pairs > max_sz / nk_sz || (n_pairs * nk_sz) > max_sz / sizeof(int)) {
      stop("Requested PAC state exceeds addressable memory limits.");
    }
  }

  XPtr<ConsensusPacState> ptr(
      new ConsensusPacState(n_total, n_k, lower_lim, upper_lim, n_pairs),
      true,
      consensus_pac_tag());
  return ptr;
}

// [[Rcpp::export]]
NumericVector consensus_pac_step_cpp(SEXP state_ptr,
                                     IntegerVector sampling_indices,
                                     IntegerMatrix cuts_matrix) {
  if (TYPEOF(state_ptr) != EXTPTRSXP ||
      R_ExternalPtrTag(state_ptr) != consensus_pac_tag() ||
      R_ExternalPtrAddr(state_ptr) == NULL) {
    stop("Invalid or null ConsensusPacState external pointer.");
  }
  XPtr<ConsensusPacState> state(state_ptr);
  const int n_total = state->n_total;
  const int n_k = state->n_k;
  const int n_samples = sampling_indices.size();

  if (cuts_matrix.nrow() != n_samples || cuts_matrix.ncol() != n_k) {
    stop("cuts_matrix must have dimensions length(sampling_indices) x n_k.");
  }

  std::vector<std::pair<int, int> > order_pairs;
  order_pairs.reserve(static_cast<std::size_t>(n_samples));
  for (int i = 0; i < n_samples; ++i) {
    const int idx = sampling_indices[i];
    if (idx == NA_INTEGER || idx < 1 || idx > n_total) {
      stop("sampling_indices must be valid 1-based indices within [1, n_total].");
    }
    order_pairs.push_back(std::make_pair(idx - 1, i));
  }
  std::sort(order_pairs.begin(), order_pairs.end(),
            [](const std::pair<int, int>& a, const std::pair<int, int>& b) {
              return a.first < b.first;
            });
  for (int i = 1; i < n_samples; ++i) {
    if (order_pairs[static_cast<std::size_t>(i)].first ==
        order_pairs[static_cast<std::size_t>(i - 1)].first) {
      stop("sampling_indices must not contain duplicates.");
    }
  }

  std::vector<int> sorted_cells(static_cast<std::size_t>(n_samples));
  std::vector<int> cuts_rowmajor(static_cast<std::size_t>(n_samples) * static_cast<std::size_t>(n_k));
  for (int u = 0; u < n_samples; ++u) {
    sorted_cells[static_cast<std::size_t>(u)] = order_pairs[static_cast<std::size_t>(u)].first;
    const int orig_row = order_pairs[static_cast<std::size_t>(u)].second;
    int* dst = cuts_rowmajor.data() + static_cast<std::size_t>(u) * static_cast<std::size_t>(n_k);
    for (int ki = 0; ki < n_k; ++ki) {
      const int cut_val = cuts_matrix(orig_row, ki);
      if (cut_val == NA_INTEGER) {
        stop("cuts_matrix must not contain missing (NA) cluster assignments.");
      }
      dst[ki] = cut_val;
    }
  }

  NumericVector out(n_k, 0.0);
  if (n_total <= 1 || state->n_pairs == 0) {
    return out;
  }

  const double lower_lim = state->lower_lim;
  const double upper_lim = state->upper_lim;
  const std::size_t nk_sz = static_cast<std::size_t>(n_k);
  const std::size_t* row_offset = state->row_offset.data();
  int* indicator = state->indicator.data();
  int* conn = state->conn.data();
  std::size_t* n_amb = state->n_ambiguous.data();
  const int max_int = std::numeric_limits<int>::max();

  for (int u = 0; u < n_samples - 1; ++u) {
    const int a = sorted_cells[static_cast<std::size_t>(u)];
    const std::size_t base_a = row_offset[static_cast<std::size_t>(a)];
    const int* row_u = cuts_rowmajor.data() + static_cast<std::size_t>(u) * nk_sz;

    for (int v = u + 1; v < n_samples; ++v) {
      const int b = sorted_cells[static_cast<std::size_t>(v)];
      const std::size_t p = base_a + static_cast<std::size_t>(b - a - 1);
      const int* row_v = cuts_rowmajor.data() + static_cast<std::size_t>(v) * nk_sz;

      const int old_ind = indicator[p];
      if (old_ind >= max_int) {
        stop("PAC repetition counter overflowed 32-bit integer range.");
      }
      const int new_ind = old_ind + 1;
      indicator[p] = new_ind;

      const double old_ind_d = static_cast<double>(old_ind);
      const double new_ind_d = static_cast<double>(new_ind);
      int* conn_p = conn + p * nk_sz;

      if (old_ind == 0) {
        for (int ki = 0; ki < n_k; ++ki) {
          const int new_c = (row_u[ki] == row_v[ki]) ? 1 : 0;
          conn_p[ki] = new_c;
          const double new_frac = static_cast<double>(new_c) / new_ind_d;
          if (new_frac > lower_lim && new_frac < upper_lim) {
            n_amb[ki]++;
          }
        }
      } else {
        for (int ki = 0; ki < n_k; ++ki) {
          const int old_c = conn_p[ki];
          const int new_c = old_c + ((row_u[ki] == row_v[ki]) ? 1 : 0);
          conn_p[ki] = new_c;

          const double old_frac = static_cast<double>(old_c) / old_ind_d;
          const bool was_amb = (old_frac > lower_lim && old_frac < upper_lim);
          const double new_frac = static_cast<double>(new_c) / new_ind_d;
          const bool is_amb = (new_frac > lower_lim && new_frac < upper_lim);

          if (is_amb && !was_amb) {
            n_amb[ki]++;
          } else if (!is_amb && was_amb) {
            n_amb[ki]--;
          }
        }
      }
    }
    checkUserInterrupt();
  }

  const double total_pairs = static_cast<double>(state->n_pairs);
  for (int ki = 0; ki < n_k; ++ki) {
    out[ki] = static_cast<double>(n_amb[ki]) / total_pairs;
  }
  return out;
}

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
  if (!R_finite(lower_lim) || !R_finite(upper_lim) ||
      lower_lim < 0.0 || upper_lim > 1.0 || lower_lim >= upper_lim) {
    stop("lower_lim and upper_lim must be finite values with 0 <= lower_lim < upper_lim <= 1.");
  }
  if (n_samples <= 1) {
    return 0.0;
  }

  double fraction_inside_interval = 0.0;

  for (int i_cell = 0; i_cell < (n_samples - 1); i_cell++) {
    for (int j_cell = (i_cell + 1); j_cell < n_samples; j_cell++) {

      // make sure we don't divide by zero or accept NA/negative counts
      const int ind = indicator(i_cell, j_cell);
      if (ind == NA_INTEGER || ind < 0) {
        stop("indicator entries must be non-negative non-missing integers.");
      }
      if (ind > 0) {
        const double conn_val = connectivity(i_cell, j_cell);
        if (!R_finite(conn_val)) {
          stop("connectivity entries must be finite.");
        }
        const double cell_fraction = conn_val /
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
