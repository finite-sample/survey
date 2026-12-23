#include <Rcpp.h>

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix replicate_sums(Rcpp::NumericMatrix x,
                                   Rcpp::NumericMatrix weights,
                                   Rcpp::IntegerVector index,
                                   Rcpp::NumericVector pw, bool average) {
    const int n = x.nrow();
    if (index.size() != n || (pw.size() != 1 && pw.size() != n))
        Rcpp::stop("Incompatible replicate weight dimensions");
    for (int k : index)
        if (k < 1 || k > weights.nrow())
            Rcpp::stop("Invalid replicate weight index");

    Rcpp::NumericMatrix result(weights.ncol(), x.ncol());
    const int stride = pw.size() == 1 ? 0 : 1;
    for (int r = 0; r < weights.ncol(); ++r) {
        Rcpp::checkUserInterrupt();
        const double* w = weights.begin() + R_xlen_t(r) * weights.nrow();
        long double denominator = 0;
        if (average) {
            for (int i = 0; i < n; ++i) {
                const volatile double term = w[index[i]-1] * pw[i*stride];
                denominator += term;
            }
        }
        for (int j = 0; j < x.ncol(); ++j) {
            long double total = 0;
            for (int i = 0; i < n; ++i) {
                // Match colSums(wi*x*pw): round the product before adding,
                // and keep observation order even for repeated patterns.
                const volatile double term = w[index[i]-1] * x(i,j) * pw[i*stride];
                total += term;
            }
            result(r,j) = average ? double(total) / double(denominator) : double(total);
        }
    }
    return result;
}
