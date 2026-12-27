// Pearson correlations of genes with a few vectors (cor_log_egc in R/utils_gene_mc.R).
//
// The products are plain loops and not BLAS: a threaded BLAS (MKL, OpenBLAS) may start all its threads for every small
// block when it is called from here, which takes minutes when the cores are busy.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

// Apps share the cores of a server, and more threads than this gain little.
static const int MAX_THREADS = 4;

// counts: a matrix of doubles (genes x metacells); rows, cols: 1-based indices of its rows and columns; scale: a double
// per column of cols; x: a matrix of doubles with a row per column of cols, each column centered; x_norm: the norm of
// each column of x. Returns the correlations of log1p(counts[rows, cols] * scale) (a row per gene) with the columns of
// x, NaN for a constant gene or a zero x_norm.
extern "C" SEXP cor_log1p(SEXP counts_, SEXP rows_, SEXP cols_, SEXP scale_, SEXP x_, SEXP x_norm_) {
    const std::size_t nrow = Rf_nrows(counts_);
    const double* const counts = REAL(counts_);
    const int* const rows = INTEGER(rows_);
    const int* const cols = INTEGER(cols_);
    const double* const scale = REAL(scale_);
    const double* const x = REAL(x_);
    const double* const x_norm = REAL(x_norm_);
    const int n_rows = Rf_length(rows_), n = Rf_length(cols_), n_x = Rf_ncols(x_);
    const int block = 256, n_cols = 16;
    const int n_blocks = n_rows / block + (n_rows % block > 0);

    SEXP res = PROTECT(Rf_allocMatrix(REALSXP, n_rows, n_x));
    double* const out = REAL(res);
    std::fill(out, out + (std::size_t)n_rows * n_x, 0.0);

    int n_threads = 1;
#ifdef _OPENMP
    n_threads = std::max(1, std::min({MAX_THREADS, omp_get_max_threads(), n_blocks}));
#endif
    // per thread, allocated here because an exception can't leave a parallel region: the values of a block in n_cols
    // metacells, its values in the first metacell, and the sums and sums of squares of its genes
    const std::size_t buf_size = (std::size_t)block * (n_cols + 3);
    double* const buf_all = (double*)R_alloc(buf_size * n_threads, sizeof(double));

#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
#endif
    for (int b = 0; b < n_blocks; b++) {
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        double* const v = buf_all + t * buf_size;
        double* const first = v + n_cols * block;
        double* const sum = first + block;
        double* const sum2 = sum + block;
        const int r0 = b * block, nb = std::min(block, n_rows - r0);
        std::fill(sum, sum + 2 * block, 0.0);

        for (int c0 = 0; c0 < n; c0 += n_cols) {
            const int nc = std::min(n_cols, n - c0);
            for (int c = 0; c < nc; c++) {
                const double* const src = counts + (std::size_t)(cols[c0 + c] - 1) * nrow;
                const double s = scale[c0 + c];
                double* const vc = v + c * block;
                for (int i = 0; i < nb; i++) {
                    const double count = src[rows[r0 + i] - 1];
                    vc[i] = count == 0 ? 0 : std::log1p(count * s);
                }
                // relative to the first metacell, so that a constant gene is exactly 0
                if (c0 + c == 0) {
                    std::copy(vc, vc + nb, first);
                }
                for (int i = 0; i < nb; i++) {
                    vc[i] -= first[i];
                    sum[i] += vc[i];
                    sum2[i] += vc[i] * vc[i];
                }
            }
            // four metacells at a time, the missing ones as zeros
            for (int c = nc; c % 4 != 0; c++) {
                std::fill(v + c * block, v + c * block + nb, 0.0);
            }
            for (int j = 0; j < n_x; j++) {
                const double* const xj = x + (std::size_t)j * n + c0;
                double* const o = out + (std::size_t)j * n_rows + r0;
                for (int c = 0; c < nc; c += 4) {
                    const double *const v0 = v + c * block, *const v1 = v0 + block, *const v2 = v1 + block, *const v3 = v2 + block;
                    const double x0 = xj[c], x1 = c + 1 < nc ? xj[c + 1] : 0, x2 = c + 2 < nc ? xj[c + 2] : 0, x3 = c + 3 < nc ? xj[c + 3] : 0;
#ifdef _OPENMP
#pragma omp simd
#endif
                    for (int i = 0; i < nb; i++) {
                        o[i] += v0[i] * x0 + v1[i] * x1 + v2[i] * x2 + v3[i] * x3;
                    }
                }
            }
        }
        for (int j = 0; j < n_x; j++) {
            double* const o = out + (std::size_t)j * n_rows + r0;
            for (int i = 0; i < nb; i++) {
                o[i] /= std::sqrt(sum2[i] - sum[i] * sum[i] / n) * x_norm[j];
            }
        }
    }

    UNPROTECT(1);
    return res;
}
