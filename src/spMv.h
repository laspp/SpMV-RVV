#ifdef __cplusplus

extern "C"
{

#endif
#include "mtx_sparse.h"
#ifndef SPMV
#define SPMV
    double *spMv(matrix, double *, double *);

#endif

#ifdef __cplusplus
}

#endif