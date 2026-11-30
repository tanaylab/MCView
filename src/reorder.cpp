// The leaves of a hierarchical clustering ordered by weights, as vegan::reorder.hclust(hc, wts, agglo.FUN = "uwmean")
// orders them (checked against its output on random and tied inputs): a leaf weighs its value in wts, a merged
// cluster the unweighted mean of the weights of its two children, and at each merge the child of the smaller weight
// goes first (the first child of the merge when they are equal). The leaves are then read from the last merge down,
// first child before second, without recursion.
// The mean of two weights is taken as R's mean() takes it, so that the comparisons see the same values: the sum and a
// correction pass, s + ((a - s) + (b - s)) / 2 for s = (a + b) / 2, in long double when R uses it for mean().
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace {

template <typename T>
double mean2(double a, double b) {
    T s = 0;
    s += a;
    s += b;
    s /= 2;
    T t = 0;
    t += a - s;
    t += b - s;
    s += t / 2;
    return (double)s;
}

}  // namespace

// merge: the integer merge matrix of an hclust object; wts: a weight per leaf; max_depth: the deepest tree to order;
// long_double: whether R's mean() sums in a long double (capabilities("long.double")).
// Returns the order (doubles, as vegan returns it), or NULL for what it does not take: a malformed merge matrix, a
// weight that is not finite or above 1e300 in absolute value (so that no sum overflows), or a tree deeper than
// max_depth.
extern "C" SEXP reorder_uwmean(SEXP merge_, SEXP wts_, SEXP max_depth_, SEXP long_double_) {
    if (!Rf_isInteger(merge_) || !Rf_isReal(wts_) || !Rf_isMatrix(merge_) || Rf_ncols(merge_) != 2) {
        return R_NilValue;
    }
    const int n_merges = Rf_nrows(merge_);
    const R_xlen_t n = XLENGTH(wts_);
    if (n_merges < 1 || n != (R_xlen_t)n_merges + 1) {
        return R_NilValue;
    }
    const int* merge = INTEGER(merge_);
    const double* wts = REAL(wts_);
    const int max_depth = Rf_asInteger(max_depth_);
    const bool long_double = Rf_asLogical(long_double_) == TRUE;
    for (R_xlen_t i = 0; i < n; i++) {
        if (!std::isfinite(wts[i]) || std::fabs(wts[i]) > 1e300) {
            return R_NilValue;
        }
    }

    // per merge: its children in order (as in merge, 1-based, leaves negative), its weight and its depth
    std::vector<int> first(n_merges), second(n_merges), depth(n_merges);
    std::vector<double> weight(n_merges);
    std::vector<char> used(n + n_merges, 0);  // each leaf and each merge is a child once
    for (int i = 0; i < n_merges; i++) {
        int child[2] = {merge[i], merge[i + n_merges]};
        double w[2];
        int d = 0;
        for (int k = 0; k < 2; k++) {
            const int c = child[k];
            if (c < 0 && c >= -n) {
                if (used[-c - 1]++) return R_NilValue;
                w[k] = wts[-c - 1];
            } else if (c > 0 && c <= i) {
                if (used[n + c - 1]++) return R_NilValue;
                w[k] = weight[c - 1];
                d = std::max(d, depth[c - 1]);
            } else {
                return R_NilValue;
            }
        }
        depth[i] = d + 1;
        if (depth[i] > max_depth) {
            return R_NilValue;
        }
        const bool swap = w[1] < w[0];
        first[i] = child[swap];
        second[i] = child[!swap];
        weight[i] = long_double ? mean2<long double>(w[0], w[1]) : mean2<double>(w[0], w[1]);
    }

    SEXP res = PROTECT(Rf_allocVector(REALSXP, n));
    double* ord = REAL(res);
    R_xlen_t k = 0;
    std::vector<int> stack(1, n_merges);
    while (!stack.empty()) {
        const int c = stack.back();
        stack.pop_back();
        if (c < 0) {
            ord[k++] = -c;
        } else {
            stack.push_back(second[c - 1]);
            stack.push_back(first[c - 1]);
        }
    }
    UNPROTECT(1);
    return res;
}
