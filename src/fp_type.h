// fp_type.h

#ifndef FP_TYPE_H
#define FP_TYPE_H

#include <math.h>
#include <stdio.h>

// Usage:
// Pass -DUSE_DOUBLE to the compiler to use double precision.
// Otherwise, single precision (float) will be used.

#define RVV_SETVLI(LMUL_STR)                                                     \
    asm volatile("vsetvli %0, %1, " vtype ", " LMUL_STR " " tail_mask           \
                 : "=r"(avlen)                                                   \
                 : "r"(req_vlen))

#ifdef USE_DOUBLE
typedef double fp_t;
#define FP_TYPE "double"
#define FP_EPSILON 1e-12
#define FP_FMT "%.12lf"
#define FP_SCANF_FMT "%lf"
#define fp_sqrt sqrt
#define fp_abs fabs
#define fp_pow pow
#define fp_exp exp
#define fp_log log
#define fp_sin sin
#define fp_cos cos
#define fp_tan tan
#define index_t uint64_t
#define INDEX_FMT "%zu"
#define shift 3 
#define vtype "e64"
#ifdef USE_RVV0_7
#define vload "vle.v"
#define vstore "vse.v"
#define vlind "vlxe.v"
#define tail_mask " "
#else
#define vload "vle64.v"
#define vstore "vse64.v"
#define vlind "vluxei64.v"
#define tail_mask ", ta, ma"
#endif
#else
typedef float fp_t;
#define FP_TYPE "float"
#define FP_EPSILON 1e-6f
#define FP_FMT "%.6f"
#define FP_SCANF_FMT "%f"
#define fp_sqrt sqrtf
#define fp_abs fabsf
#define fp_pow powf
#define fp_exp expf
#define fp_log logf
#define fp_sin sinf
#define fp_cos cosf
#define fp_tan tanf
#define index_t uint32_t
#define INDEX_FMT "%u"
#define vtype "e32"
#define shift 2 
#ifdef USE_RVV0_7
#define vload "vle.v"
#define vstore "vse.v"
#define vlind "vlxe.v"
#define tail_mask " "
#else
#define vload "vle32.v"
#define vstore "vse32.v"
#define vlind "vluxei32.v"
#define tail_mask ", ta, ma"

#endif

#endif

#endif // FP_TYPE_H
