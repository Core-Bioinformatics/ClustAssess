#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export]]
NumericVector wilcox_test(IntegerMatrix rank_values, int n1, int max_rank) {
    const int m = rank_values.nrow();
    const int n_col = rank_values.ncol();
    if (n1 < 0 || n1 > n_col) {
        stop("n1 must be between 0 and ncol(rank_values).");
    }
    if (max_rank < 0) {
        stop("max_rank must be non-negative.");
    }
    if (m == 0) {
        return NumericVector(0);
    }

    // Validate rank bounds even for degenerate group sizes so invalid/NA ranks
    // never silently return p = 1.
    if (n_col <= 1 || n1 == 0 || n1 == n_col) {
        for (int j = 0; j < m; j++) {
            if ((j & 63) == 0) {
                checkUserInterrupt();
            }
            for (int i = 0; i < n_col; i++) {
                const int value = rank_values(j, i);
                if (value == NA_INTEGER || value < 0 || value > max_rank) {
                    stop("rank_values entries must be integers in [0, max_rank].");
                }
            }
        }
        return NumericVector(m, 1.0);
    }

    const long double n_ld = static_cast<long double>(n_col);
    const long double n1_ld = static_cast<long double>(n1);
    const long double n2_ld = n_ld - n1_ld;
    const long double mu_ld = (n1_ld * n2_ld) / 2.0L;
    const long double base_sigma2_ld = (n1_ld * n2_ld * (n_ld + 1.0L)) / 12.0L;
    const long double U_ld = n1_ld * n2_ld + n1_ld * (n1_ld + 1.0L) / 2.0L - mu_ld;
    const long double factor_n_ld = n_ld * (n_ld + 1.0L) * (n_ld - 1.0L);

    NumericVector zuppertail(m), zlowertail(m);
    std::vector<unsigned char> is_zero_var(static_cast<size_t>(m), 0);

    // Use O(max_rank) direct-indexed counting tables when the rank universe is
    // compact; switch to O(n_col) pair sorting when max_rank is disproportionately
    // larger than n_col to avoid excessive memory allocation.
    const bool use_direct_table = (static_cast<long long>(max_rank) <= 65536LL) ||
                                  (static_cast<long long>(max_rank) <= 2LL * static_cast<long long>(n_col));

    std::vector<int> unique_rankings;
    std::vector<int> freq;
    std::vector<int> freq1;
    std::vector<std::pair<int, unsigned char> > row_pairs;

    if (use_direct_table) {
        unique_rankings.resize(static_cast<size_t>(n_col));
        freq.assign(static_cast<size_t>(max_rank) + 1, 0);
        freq1.assign(static_cast<size_t>(max_rank) + 1, 0);
    } else {
        row_pairs.resize(static_cast<size_t>(n_col));
    }

    for (int j = 0; j < m; j++) {
        if ((j & 63) == 0 || n_col >= 10000) {
            checkUserInterrupt();
        }

        long double sum_r1_ld = 0.0L;
        long double adjustment_ld = 0.0L;
        int n_unique = 0;

        if (use_direct_table) {
            for (int i = 0; i < n_col; i++) {
                const int value = rank_values(j, i);
                if (value == NA_INTEGER || value < 0 || value > max_rank) {
                    stop("rank_values entries must be integers in [0, max_rank].");
                }
                if (freq[value] == 0) {
                    unique_rankings[n_unique++] = value;
                }
                freq[value]++;
                if (i < n1) {
                    freq1[value]++;
                }
            }

            std::sort(unique_rankings.begin(), unique_rankings.begin() + n_unique);

            long double start = 1.0L;
            for (int k = 0; k < n_unique; k++) {
                const int rk = unique_rankings[k];
                const long double f = static_cast<long double>(freq[rk]);
                const long double f1 = static_cast<long double>(freq1[rk]);
                const long double midrank = (f == 1.0L) ? start : (start + 0.5L * (f - 1.0L));
                if (f1 > 0.0L) {
                    sum_r1_ld += f1 * midrank;
                }
                if (f > 1.0L) {
                    adjustment_ld += f * (f - 1.0L) * (f + 1.0L);
                }
                start += f;
                // Clear only touched slots: O(n_unique) instead of O(max_rank).
                freq[rk] = 0;
                freq1[rk] = 0;
            }
        } else {
            for (int i = 0; i < n_col; i++) {
                const int value = rank_values(j, i);
                if (value == NA_INTEGER || value < 0 || value > max_rank) {
                    stop("rank_values entries must be integers in [0, max_rank].");
                }
                row_pairs[i].first = value;
                row_pairs[i].second = (i < n1) ? 1 : 0;
            }

            std::sort(row_pairs.begin(), row_pairs.end(),
                      [](const std::pair<int, unsigned char>& a,
                         const std::pair<int, unsigned char>& b) {
                          return a.first < b.first;
                      });

            long double start = 1.0L;
            int idx = 0;
            while (idx < n_col) {
                const int rk = row_pairs[idx].first;
                int cnt = 0;
                int cnt1 = 0;
                while (idx < n_col && row_pairs[idx].first == rk) {
                    cnt++;
                    cnt1 += row_pairs[idx].second;
                    idx++;
                }
                n_unique++;
                const long double f = static_cast<long double>(cnt);
                const long double f1 = static_cast<long double>(cnt1);
                const long double midrank = (f == 1.0L) ? start : (start + 0.5L * (f - 1.0L));
                if (f1 > 0.0L) {
                    sum_r1_ld += f1 * midrank;
                }
                if (f > 1.0L) {
                    adjustment_ld += f * (f - 1.0L) * (f + 1.0L);
                }
                start += f;
            }
        }

        long double sigma2_ld = base_sigma2_ld;
        if (n_unique != n_col) {
            const long double rem_ld = factor_n_ld - adjustment_ld;
            sigma2_ld = (rem_ld > 0.0L) ? (base_sigma2_ld * (rem_ld / factor_n_ld)) : 0.0L;
        }

        if (sigma2_ld <= 0.0L) {
            is_zero_var[j] = 1;
            zlowertail(j) = 0.0;
            zuppertail(j) = 0.0;
        } else {
            const long double sd_ld = std::sqrt(sigma2_ld);
            zlowertail(j) = static_cast<double>((U_ld - sum_r1_ld + 0.5L) / sd_ld);
            zuppertail(j) = static_cast<double>((U_ld - sum_r1_ld - 0.5L) / sd_ld);
        }
    }

    NumericVector pvalue_less = pt(zuppertail, R_PosInf, false);
    NumericVector pvalue_greater = pt(zlowertail, R_PosInf, true);

    for (int i = 0; i < m; i++) {
        if (is_zero_var[i]) {
            pvalue_less[i] = 1.0;
            continue;
        }
        double p = pvalue_less(i);
        const double pg = pvalue_greater(i);
        if (pg < p) {
            p = pg;
        }
        p *= 2.0;
        if (p > 1.0) {
            p = 1.0;
        }
        pvalue_less[i] = p;
    }

    return pvalue_less;
}
