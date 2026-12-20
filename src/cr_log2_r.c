/* The original CORE-MATH source and its license are in vendor/log2.c. */
#include "fp_guard.h"

static double ps_core_math_log2(double x);
#define cr_log2 ps_core_math_log2
#include "vendor/log2.c"
#undef cr_log2

#include <R.h>
#include <Rinternals.h>

/* These inputs expose a one-ulp error if split products are contracted. */
void ps_check_log2(void)
{
    volatile double x = 0x1.9068e631d1d55p+0;
    volatile double y = 0x1.9091e8671fb08p+0;
    if (ps_core_math_log2(x) != 0x1.4a6921a4cc769p-1 ||
        ps_core_math_log2(y) != 0x1.4ab4c471ac03cp-1)
        Rf_error("log2 rounding check failed. Rebuild without floating-point contraction.");
}

SEXP ps_cr_log2(SEXP x)
{
    if (fegetround() != FE_TONEAREST) Rf_error("round-to-nearest is required");
    if (TYPEOF(x) != REALSXP) {
        Rf_error("The log2 input must already be a binary64 vector.");
    }

    R_xlen_t n = XLENGTH(x);
    SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
    const double *input = REAL(x);
    double *result = REAL(out);
    for (R_xlen_t i = 0; i < n; ++i) {
        const double value = input[i];
        /* Preserve the distinction between R's NA and other NaN values. */
        result[i] = ISNAN(value) ? value : ps_core_math_log2(value);
    }
    SHALLOW_DUPLICATE_ATTRIB(out, x);
    UNPROTECT(1);
    return out;
}
