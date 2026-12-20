#include <R.h>
#include <Rinternals.h>
#include <R_ext/Visibility.h>
#include <R_ext/Rdynload.h>
#include <math.h>
#include <stddef.h>
#include <string.h>
#include "fp_guard.h"

/* RcppPlanc's EPSILON_1EMINUS16 constant has this value in both source versions. */
static const double lower = 0.00000000000000001;

static double dot(const double *x, const double *y, int n)
{
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        sum += x[i] * y[i];
    }
    return sum;
}

static void gram(const double *x, double *g, int n, int k)
{
    for (int target = 0; target < k; ++target) {
        const double *v = x + (size_t) target * n;
        for (int j = 0; j <= target; ++j) {
            double value = dot(x + (size_t) j * n, v, n);
            g[(size_t) target * k + j] = value;
            g[(size_t) j * k + target] = value;
        }
    }
}

static void subtract_product(const double *x, const double *g, double *product,
                             int rows, int k)
{
    memset(product, 0, (size_t) rows * sizeof(double));
    for (int j = 0; j < k; ++j) {
        const double *column = x + (size_t) j * rows;
        double coef = g[j];
        for (int i = 0; i < rows; ++i) {
            product[i] += column[i] * coef;
        }
    }
}

static void normalize_by_W(double *w, double *h, int m, int n, int k)
{
    for (int j = 0; j < k; ++j) {
        double *wc = w + (size_t) j * m;
        double *hc = h + (size_t) j * n;
        double scale = sqrt(dot(wc, wc, m));
        if (scale > 0.0) {
            for (int i = 0; i < m; ++i) wc[i] /= scale;
            for (int i = 0; i < n; ++i) hc[i] *= scale;
        }
    }
}

static void xt_times_w(const double *x, const int *row, const int *col,
                       const double *w, double *xtw, int m, int n, int k)
{
    for (int l = 0; l < k; ++l) {
        const double *wc = w + (size_t) l * m;
        double *dst = xtw + (size_t) l * n;
        for (int j = 0; j < n; ++j) {
            double total = 0.0;
            for (int p = col[j]; p < col[j + 1]; ++p) {
                total += x[p] * wc[row[p]];
            }
            dst[j] = total;
        }
    }
}

static void x_times_h(const double *x, const int *row, const int *col,
                      const double *h, double *xh, int m, int n, int k)
{
    memset(xh, 0, (size_t) m * k * sizeof(double));
    for (int l = 0; l < k; ++l) {
        const double *hc = h + (size_t) l * n;
        double *dst = xh + (size_t) l * m;
        for (int j = 0; j < n; ++j) {
            double coef = hc[j];
            for (int p = col[j]; p < col[j + 1]; ++p) {
                dst[row[p]] += x[p] * coef;
            }
        }
    }
}

static double residual_sq(const double *x, const int *row, const int *col,
                          const double *w, const double *h, double *product,
                          int m, int n, int k)
{
    double errorsq = 0.0;
    for (int j = 0; j < n; ++j) {
        memset(product, 0, (size_t) m * sizeof(double));
        for (int l = 0; l < k; ++l) {
            const double *wc = w + (size_t) l * m;
            double hval = h[(size_t) l * n + j];
            for (int i = 0; i < m; ++i) {
                product[i] += wc[i] * hval;
            }
        }
        int p = col[j];
        for (int i = 0; i < m; ++i) {
            double original = 0.0;
            if (p < col[j + 1] && row[p] == i) original = x[p++];
            double difference = original - product[i];
            errorsq += difference * difference;
        }
    }
    return errorsq;
}

SEXP attribute_visible ps_hals_ordered(SEXP values, SEXP rows, SEXP cols,
                                       SEXP winit, SEXP hinit, SEXP rounds)
{
    if (fegetround() != FE_TONEAREST) error("round-to-nearest is required");
    if (!isReal(values) || !isInteger(rows) || !isInteger(cols) ||
        !isReal(winit) || !isReal(hinit) || !isMatrix(winit) || !isMatrix(hinit)) {
        error("expected numeric CSC values and factors, and integer CSC indices");
    }
    SEXP wdim = getAttrib(winit, R_DimSymbol);
    SEXP hdim = getAttrib(hinit, R_DimSymbol);
    int m = INTEGER(wdim)[0];
    int n = INTEGER(hdim)[0];
    int k = INTEGER(wdim)[1];
    int niters = asInteger(rounds);
    if (m < 1 || n < 1 || k < 1 || INTEGER(hdim)[1] != k ||
        XLENGTH(cols) != (R_xlen_t) n + 1 || XLENGTH(values) != XLENGTH(rows) ||
        niters < 1) {
        error("invalid CSC matrix, factor dimensions, or iteration count");
    }
    const double *x = REAL(values);
    const int *row = INTEGER(rows);
    const int *col = INTEGER(cols);
    if (col[0] != 0 || col[n] != XLENGTH(rows)) error("invalid CSC column offsets");
    for (int j = 0; j < n; ++j) {
        if (col[j] < 0 || col[j + 1] < col[j] || col[j + 1] > col[n]) {
            error("invalid CSC column offsets");
        }
        int last = -1;
        for (int p = col[j]; p < col[j + 1]; ++p) {
            if (row[p] <= last || row[p] >= m) error("invalid CSC row order");
            last = row[p];
        }
    }

    SEXP ws = PROTECT(duplicate(winit));
    SEXP hs = PROTECT(duplicate(hinit));
    double *w = REAL(ws);
    double *h = REAL(hs);
    double *xtw = (double *) R_alloc((size_t) n * k, sizeof(double));
    double *xh = (double *) R_alloc((size_t) m * k, sizeof(double));
    double *g = (double *) R_alloc((size_t) k * k, sizeof(double));
    double *product = (double *) R_alloc((size_t) (m > n ? m : n), sizeof(double));
    double *candidate = (double *) R_alloc((size_t) (m > n ? m : n), sizeof(double));

    normalize_by_W(w, h, m, n, k);
    for (int step = 0; step < niters; ++step) {
        R_CheckUserInterrupt();
        xt_times_w(x, row, col, w, xtw, m, n, k);
        gram(w, g, m, k);
        for (int l = 0; l < k; ++l) {
            double *hc = h + (size_t) l * n;
            const double *target = xtw + (size_t) l * n;
            subtract_product(h, g + (size_t) l * k, product, n, k);
            for (int j = 0; j < n; ++j) {
                double v = hc[j] + (target[j] - product[j]);
                candidate[j] = v < lower ? lower : v;
            }
            if (sqrt(dot(candidate, candidate, n)) != 0.0) {
                memcpy(hc, candidate, (size_t) n * sizeof(double));
            }
        }

        x_times_h(x, row, col, h, xh, m, n, k);
        gram(h, g, n, k);
        for (int l = 0; l < k; ++l) {
            double *wc = w + (size_t) l * m;
            const double *target = xh + (size_t) l * m;
            const double *gc = g + (size_t) l * k;
            subtract_product(w, gc, product, m, k);
            for (int i = 0; i < m; ++i) {
                double v = (wc[i] * gc[l]) + (target[i] - product[i]);
                candidate[i] = v < lower ? lower : v;
            }
            double length = sqrt(dot(candidate, candidate, m));
            if (length != 0.0) {
                for (int i = 0; i < m; ++i) wc[i] = candidate[i] / length;
            }
        }
        normalize_by_W(w, h, m, n, k);
    }

    SEXP out = PROTECT(allocVector(VECSXP, 3));
    SEXP names = PROTECT(allocVector(STRSXP, 3));
    SET_VECTOR_ELT(out, 0, ws);
    SET_VECTOR_ELT(out, 1, hs);
    SET_VECTOR_ELT(out, 2, ScalarReal(residual_sq(x, row, col, w, h, product, m, n, k)));
    SET_STRING_ELT(names, 0, mkChar("W"));
    SET_STRING_ELT(names, 1, mkChar("H"));
    SET_STRING_ELT(names, 2, mkChar("objErr"));
    setAttrib(out, R_NamesSymbol, names);
    UNPROTECT(4);
    return out;
}

SEXP ps_cr_log2(SEXP x);
void ps_check_log2(void);

void solvecd(int *n_rows, int *n_columns, int *n_samples,
             int *offsets, int *rows, double *weights, double *residual,
             double *coefficients, int *reverse, int *iterations, double *tolerance);

static const R_CMethodDef c_methods[] = {
    {"solvecd", (DL_FUNC) &solvecd, 11, NULL},
    {NULL, NULL, 0, NULL}
};

static const R_CallMethodDef call_methods[] = {
    {"ps_cr_log2", (DL_FUNC) &ps_cr_log2, 1},
    {"ps_hals_ordered", (DL_FUNC) &ps_hals_ordered, 6},
    {NULL, NULL, 0}
};

void attribute_visible R_init_PathwaySpectra(DllInfo *dll)
{
    /* A fused update gives -2^-54 here. The ordered dot product gives zero. */
    volatile double one = 1.0;
    double x[] = {-1.0, one + 0x1p-27};
    double y[] = { 1.0, one - 0x1p-27};
    if (fegetround() != FE_TONEAREST) error("round-to-nearest is required");
    if (dot(x, y, 2) != 0.0)
        error("HALS rounding check failed. Rebuild without floating-point contraction.");
    ps_check_log2();

    R_registerRoutines(dll, c_methods, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
