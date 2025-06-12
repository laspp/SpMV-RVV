#ifdef __cplusplus

extern "C"
{

#endif
#include "mtx_sparse.h"
#ifndef SPMV
#define SPMV
    double *spMv(matrix, double *, double *);
    double *spMv_coo(struct mtx_COO, double *, double *);

#endif

#ifdef __cplusplus
}

#endif