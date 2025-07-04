#ifdef __cplusplus

extern "C"
{

#endif
#include "fp_type.h"
#include "mtx_sparse.h"
#ifndef SPMV
#define SPMV
    fp_t *spMv(matrix, fp_t *, fp_t *);
    //fp_t *spMv_coo(struct mtx_COO, fp_t *, fp_t *);
    size_t get_flops_spMv(struct mtx_stats);

#endif

#ifdef __cplusplus
}

#endif