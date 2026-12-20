#ifndef PS_FP_GUARD_H
#define PS_FP_GUARD_H

#include <float.h>
#include <fenv.h>

#if FLT_RADIX != 2 || DBL_MANT_DIG != 53 || DBL_MAX_EXP != 1024 || FLT_EVAL_METHOD != 0
#error "PathwaySpectra requires native IEEE binary64 intermediates"
#endif
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "PathwaySpectra requires strict floating-point arithmetic. Disable fast math."
#endif

/* Both the split products in log2 and the HALS updates need separate rounding. */
#if defined(__clang__)
#pragma STDC FENV_ACCESS ON
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("no-fast-math", "fp-contract=off")
#else
#error "Use GCC or Clang with separate rounding of products and sums"
#endif

#endif
