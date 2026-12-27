// The folds of calc_marker_genes (R/utils_markers.R) and the top genes_per_metacell genes of each metacell by fold,
// in one pass over the egc by blocks of genes, the blocks in parallel when OpenMP is available. Each value goes
// through the same operations as in R, in the same order: log2(egc + eps), the largest log of the gene against
// minimal_max_log_fraction, the median of the logs of the gene, and (log - median) + fold_change_reg.
// Also the two passes over the counts of get_marker_candidates_egc: the largest count of each gene, and the egc of
// the genes it keeps.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstddef>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

// the fold of row a ranks before the fold of row b in their metacell: a larger fold (absolute fold with use_abs),
// ties by row, as order(-abs(fp), row) (or order(-fp, row)) puts them
inline bool ranks_before(double fp_a, int row_a, double fp_b, int row_b, bool use_abs) {
    double a = use_abs ? std::fabs(fp_a) : fp_a;
    double b = use_abs ? std::fabs(fp_b) : fp_b;
    return a > b || (a == b && row_a < row_b);
}

// adds (fp, row) to the list of the k (k >= 1) best folds of a metacell (n of them so far), ordered by rank
inline void add_fold(double* fps, int* rows, int& n, int k, double fp, int row, bool use_abs) {
    if (n == k) {
        if (!ranks_before(fp, row, fps[k - 1], rows[k - 1], use_abs)) {
            return;
        }
    } else {
        n++;
    }
    int p = n - 1;
    while (p > 0 && ranks_before(fp, row, fps[p - 1], rows[p - 1], use_abs)) {
        fps[p] = fps[p - 1];
        rows[p] = rows[p - 1];
        p--;
    }
    fps[p] = fp;
    rows[p] = row;
}

}  // namespace

// egc: a matrix of doubles (genes x metacells, at least one metacell); k: genes_per_metacell (at least 1);
// prefilter: genes whose largest egc + eps is below it are skipped. Returns NULL when the egc has a missing,
// infinite or negative value. Otherwise a list:
//   row, col, fp: the top k folds of each metacell, at least minimal_relative_log_fraction, ordered by column and
//     rank (row: the gene's index among the genes used, those whose largest log is at least
//     minimal_max_log_fraction);
//   head: the folds of the first k genes used (a matrix, one row per gene);
//   rows: the indices of the genes used in the egc.
extern "C" SEXP top_marker_folds(SEXP egc_, SEXP k_, SEXP eps_, SEXP prefilter_, SEXP min_max_log_fraction_,
                                 SEXP min_relative_log_fraction_, SEXP fold_change_reg_, SEXP use_abs_) {
    SEXP dim = Rf_getAttrib(egc_, R_DimSymbol);
    const std::size_t nrow = INTEGER(dim)[0], n = INTEGER(dim)[1];
    const double* x = REAL(egc_);
    const int k = Rf_asInteger(k_);
    const double eps = Rf_asReal(eps_), prefilter = Rf_asReal(prefilter_);
    const double min_max_lf = Rf_asReal(min_max_log_fraction_), min_rel_lf = Rf_asReal(min_relative_log_fraction_);
    const double reg = Rf_asReal(fold_change_reg_);
    const int use_abs_lgl = Rf_asLogical(use_abs_);
    if (use_abs_lgl == NA_LOGICAL) {
        Rf_error("use_abs must be TRUE or FALSE");
    }
    const bool use_abs = use_abs_lgl != 0;

    // blocks of genes of about 2^20 values (8 MB), copied gene by gene: the medians need the whole gene
    const std::size_t block = std::max<std::size_t>(1, std::min<std::size_t>(nrow, (std::size_t(1) << 20) / n));
    const std::size_t n_blocks = (nrow + block - 1) / block;
    int n_threads = 1;
#ifdef _OPENMP
    n_threads = std::max(1, std::min<int>(omp_get_max_threads(), n_blocks));
#endif

    // per thread: a block, a copy of a gene for its median, and the best k folds of each metacell among its genes
    SEXP buf_ = PROTECT(Rf_allocVector(REALSXP, n_threads * block * n));
    SEXP tmp_ = PROTECT(Rf_allocVector(REALSXP, n_threads * n));
    SEXP list_fp_ = PROTECT(Rf_allocVector(REALSXP, n_threads * n * k));
    SEXP list_row_ = PROTECT(Rf_allocVector(INTSXP, n_threads * n * k));
    SEXP list_n_ = PROTECT(Rf_allocVector(INTSXP, n_threads * n));
    // per gene: its median, and whether it is used (after the pass: its index among the genes used, 1-based)
    SEXP median_ = PROTECT(Rf_allocVector(REALSXP, nrow));
    SEXP used_ = PROTECT(Rf_allocVector(INTSXP, nrow));
    double* const buf_all = REAL(buf_);
    double* const tmp_all = REAL(tmp_);
    double* const list_fp = REAL(list_fp_);
    int* const list_row = INTEGER(list_row_);
    int* const list_n = INTEGER(list_n_);
    double* const median = REAL(median_);
    int* const used = INTEGER(used_);
    std::fill(list_n, list_n + n_threads * n, 0);
    std::fill(used, used + nrow, 0);

    int bad = 0;
#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads) reduction(| : bad)
#endif
    {
        int t = 0;
#ifdef _OPENMP
        t = omp_get_thread_num();
#endif
        double* const buf = buf_all + t * block * n;
        double* const tmp = tmp_all + t * n;
        double* const fps = list_fp + t * n * k;
        int* const rows = list_row + t * n * k;
        int* const counts = list_n + t * n;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
        for (long b = 0; b < (long)n_blocks; b++) {
            if (bad) {
                continue;
            }
            const std::size_t r0 = b * block, nb = std::min(block, nrow - r0);
            for (std::size_t j = 0; j < n; j++) {
                const double* src = x + j * nrow + r0;
                for (std::size_t r = 0; r < nb; r++) {
                    buf[r * n + j] = src[r];
                }
            }
            for (std::size_t r = 0; r < nb; r++) {
                double* const v = buf + r * n;
                double max_egc = v[0];
                for (std::size_t j = 0; j < n; j++) {
                    if (!(v[j] >= 0) || v[j] > DBL_MAX) {
                        bad = 1;
                    }
                    max_egc = std::max(max_egc, v[j]);
                }
                if (bad) {
                    break;
                }
                if (!(max_egc + eps >= prefilter)) {
                    continue;
                }
                double max_log = -INFINITY;
                for (std::size_t j = 0; j < n; j++) {
                    v[j] = std::log2(v[j] + eps);
                    max_log = std::max(max_log, v[j]);
                }
                if (!(max_log >= min_max_lf)) {
                    continue;
                }
                // the median: the middle value, or the mean of the two middle values (as matrixStats::rowMedians)
                std::copy(v, v + n, tmp);
                const std::size_t half = n / 2;
                std::nth_element(tmp, tmp + half, tmp + n);
                double med = tmp[half];
                if (n % 2 == 0) {
                    med = (*std::max_element(tmp, tmp + half) + med) / 2;
                }
                const int row = r0 + r;
                median[row] = med;
                used[row] = 1;
                for (std::size_t j = 0; j < n; j++) {
                    const double fp = (v[j] - med) + reg;
                    if (fp >= min_rel_lf) {
                        add_fold(fps + j * k, rows + j * k, counts[j], k, fp, row, use_abs);
                    }
                }
            }
        }
    }

    if (bad) {
        UNPROTECT(7);
        return R_NilValue;
    }

    // the threads' lists merged per metacell: the best k by (fold, row), whichever thread had them
    SEXP top_fp_ = PROTECT(Rf_allocVector(REALSXP, n * k));
    SEXP top_row_ = PROTECT(Rf_allocVector(INTSXP, n * k));
    SEXP top_n_ = PROTECT(Rf_allocVector(INTSXP, n));
    double* const top_fp = REAL(top_fp_);
    int* const top_row = INTEGER(top_row_);
    int* const top_n = INTEGER(top_n_);
#ifdef _OPENMP
#pragma omp parallel for num_threads(n_threads) schedule(static)
#endif
    for (long j = 0; j < (long)n; j++) {
        int m = 0;
        for (int t = 0; t < n_threads; t++) {
            const std::size_t at = (t * n + j) * k;
            for (int i = 0; i < list_n[t * n + j]; i++) {
                add_fold(top_fp + j * k, top_row + j * k, m, k, list_fp[at + i], list_row[at + i], use_abs);
            }
        }
        top_n[j] = m;
    }

    int n_used = 0;
    for (std::size_t i = 0; i < nrow; i++) {
        if (used[i]) {
            used[i] = ++n_used;
        }
    }
    std::size_t n_top = 0;
    for (std::size_t j = 0; j < n; j++) {
        n_top += top_n[j];
    }

    const char* names[] = {"row", "col", "fp", "head", "rows", ""};
    SEXP res = PROTECT(Rf_mkNamed(VECSXP, names));
    SEXP row_out = SET_VECTOR_ELT(res, 0, Rf_allocVector(INTSXP, n_top));
    SEXP col_out = SET_VECTOR_ELT(res, 1, Rf_allocVector(INTSXP, n_top));
    SEXP fp_out = SET_VECTOR_ELT(res, 2, Rf_allocVector(REALSXP, n_top));
    std::size_t at = 0;
    for (std::size_t j = 0; j < n; j++) {
        for (int i = 0; i < top_n[j]; i++, at++) {
            INTEGER(row_out)[at] = used[top_row[j * k + i]];
            INTEGER(col_out)[at] = j + 1;
            REAL(fp_out)[at] = top_fp[j * k + i];
        }
    }

    SEXP rows_out = SET_VECTOR_ELT(res, 4, Rf_allocVector(INTSXP, n_used));
    for (std::size_t i = 0, u = 0; i < nrow; i++) {
        if (used[i]) {
            INTEGER(rows_out)[u++] = i + 1;
        }
    }

    const int n_head = std::min(k, n_used);
    SEXP head = SET_VECTOR_ELT(res, 3, Rf_allocMatrix(REALSXP, n_head, n));
    for (int h = 0; h < n_head; h++) {
        const std::size_t i = INTEGER(rows_out)[h] - 1;
        for (std::size_t j = 0; j < n; j++) {
            REAL(head)[h + j * n_head] = (std::log2(x[i + j * nrow] + eps) - median[i]) + reg;
        }
    }

    UNPROTECT(11);
    return res;
}

// x: a matrix of doubles; cols: 1-based column indices. The largest value of each row of x among the columns cols, or
// NA when the row has a missing value there: matrixStats::rowMaxs(x, cols = cols), the rows by blocks in parallel when
// OpenMP is available.
extern "C" SEXP row_maxs_at(SEXP x_, SEXP cols_) {
    const std::size_t nrow = Rf_nrows(x_);
    const double* const x = REAL(x_);
    const int* const cols = INTEGER(cols_);
    const R_xlen_t n = XLENGTH(cols_);
    SEXP res = PROTECT(Rf_allocVector(REALSXP, nrow));
    double* const m = REAL(res);

    // blocks of 512 rows: each column is read 4 KB at a time
    const std::size_t block = 512;
    const long n_blocks = (nrow + block - 1) / block;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
    for (long b = 0; b < n_blocks; b++) {
        const std::size_t r0 = b * block, nb = std::min(block, nrow - r0);
        double* const mb = m + r0;
        std::fill(mb, mb + nb, -INFINITY);
        for (R_xlen_t c = 0; c < n; c++) {
            const double* const v = x + (std::size_t)(cols[c] - 1) * nrow + r0;
            for (std::size_t r = 0; r < nb; r++) {
                // a missing value stays the row's value
                mb[r] = (v[r] > mb[r] || std::isnan(v[r])) ? v[r] : mb[r];
            }
        }
        for (std::size_t r = 0; r < nb; r++) {
            if (std::isnan(mb[r])) {
                mb[r] = NA_REAL;
            }
        }
    }

    UNPROTECT(1);
    return res;
}

// x: a matrix of doubles; rows, cols: 1-based row and column indices; sums: a double per column. x[rows, cols] with
// each column divided by its sum, without dimnames: the same divisions as R's x[rows, cols] / rep(sums, each =
// length(rows)), the columns in parallel when OpenMP is available.
extern "C" SEXP egc_at(SEXP x_, SEXP rows_, SEXP cols_, SEXP sums_) {
    const std::size_t nrow = Rf_nrows(x_);
    const double* const x = REAL(x_);
    const int* const rows = INTEGER(rows_);
    const int* const cols = INTEGER(cols_);
    const double* const sums = REAL(sums_);
    const int nr = Rf_length(rows_), nc = Rf_length(cols_);
    SEXP res = PROTECT(Rf_allocMatrix(REALSXP, nr, nc));
    double* const out = REAL(res);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < nc; j++) {
        const double* const src = x + (std::size_t)(cols[j] - 1) * nrow;
        double* const dst = out + (std::size_t)j * nr;
        const double s = sums[j];
        for (int i = 0; i < nr; i++) {
            dst[i] = src[rows[i] - 1] / s;
        }
    }

    UNPROTECT(1);
    return res;
}

extern "C" SEXP reorder_uwmean(SEXP merge_, SEXP wts_, SEXP max_depth_, SEXP long_double_);  // reorder.cpp
extern "C" SEXP cor_log1p(SEXP counts_, SEXP rows_, SEXP cols_, SEXP scale_, SEXP x_, SEXP x_norm_);         // cors.cpp

extern "C" {
static const R_CallMethodDef call_methods[] = {
    {"top_marker_folds", (DL_FUNC)&top_marker_folds, 8},
    {"row_maxs_at", (DL_FUNC)&row_maxs_at, 2},
    {"egc_at", (DL_FUNC)&egc_at, 4},
    {"reorder_uwmean", (DL_FUNC)&reorder_uwmean, 4},
    {"cor_log1p", (DL_FUNC)&cor_log1p, 6},
    {NULL, NULL, 0}};

void R_init_MCView(DllInfo* dll) {
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
}
