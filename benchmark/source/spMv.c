#include "spMv.h"

inline double *spMv_coo(struct mtx_COO spM, double *v_in, double *v_out)
{
    for (size_t i = 0; i < spM.num_nonzeros; i++)
        v_out[spM.row[i]] += spM.data[i] * v_in[spM.col[i]];
    return v_out;
}

inline double *spMv_csr(struct mtx_CSR spM, double *v_in, double *v_out)
{
    for (size_t i = 0; i < spM.num_rows; i++)
        for (size_t j = spM.rowptr[i]; j < spM.rowptr[i + 1]; j++)
            v_out[i] += spM.data[j] * v_in[spM.col[j]];

    return v_out;
}

inline double *spMv_ell(struct mtx_ELL spM, double *v_in, double *v_out)
{
    for (size_t i = 0; i < spM.num_rows; i++)
        for (size_t j = 0; j < spM.num_elementsinrow; j++)
            v_out[i] += spM.data[j * spM.num_rows + i] * v_in[spM.col[j * spM.num_rows + i]];
    return v_out;
}


inline double *spMv_vcsr(struct mtx_CSR spM, double *v_in, double *v_out)
{
    
    for (size_t i = 0; i < spM.num_rows; i++)
        for (size_t j = spM.rowptr[i]; j < spM.rowptr[i + 1]; j++)
            v_out[i] += spM.data[j] * v_in[spM.col[j]];

    return v_out;
}

inline double *spMv_vell(struct mtx_ELL spM, double *v_in, double *v_out)
{   
    
    for (size_t i = 0; i < spM.num_rows; i++)
        for (size_t j = 0; j < spM.num_elementsinrow; j++)
            v_out[i] += spM.data[j * spM.num_rows + i] * v_in[spM.col[j * spM.num_rows + i]];
    return v_out;
}


double *spMv(matrix spM, double *v_in, double *v_out)
{
    switch (spM.format)
    {
    case COO:
        return spMv_coo(*(spM.M.mCOO), v_in, v_out);
    case CSR:
        return spMv_csr(*(spM.M.mCSR), v_in, v_out);
    case ELL:
        return spMv_ell(*(spM.M.mELL), v_in, v_out);
    case vCSR:
        return spMv_vcsr(*(spM.M.mCSR), v_in, v_out);
    case vELL:
        return spMv_vell(*(spM.M.mELL), v_in, v_out);
    default:
        return v_in;
    }
}

