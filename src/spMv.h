#ifdef __cplusplus

extern "C"
{

#endif
#include "mtx_sparse.h"
#ifndef SPMV
#define SPMV
    double *spMv(matrix, double *, double *);
    double *spMv_coo(struct mtx_COO, double *, double *);
    size_t get_flops_spMv(struct mtx_stats);

#endif

#ifdef __cplusplus
}

#endif