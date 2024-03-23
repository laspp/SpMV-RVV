#ifndef KERNEL_RVV_H
#define KERNEL_RVV_H

#include "../inc/spmv_lib.h"

// kernel which uttilizes RVV assembly instructions
VEC_int* mat_vet_prod_cyc_rvv(CYCF_MAT_int* cmat, VEC_int* vector);



#endif