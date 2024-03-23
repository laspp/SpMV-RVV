#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../inc/spmv_lib.h"
#include "../inc/kernel_rvv.h"

VEC_int* mat_vet_prod_cyc_rvv(CYCF_MAT_int* cmat, VEC_int* vector){
     // Performs sparse matrix vector multiplication using RVV instructions in proposed cyclic format

    VEC_int* res = (VEC_int*)malloc(sizeof(VEC_int));
    res->size = cmat->matrix->col;
    res->vector = (int*)malloc(sizeof(int) * cmat->matrix->col);
    // initialize the result vector
    // P.S.: if you don't initialize the result vector, you will get funny vallues
    for (int i = 0; i < res->size; i++) {
        res->vector[i] = 0;
    }

    unsigned long int block_size_n;
    unsigned long int N = cmat->matrix->col;

    // Set the vector configuration
    asm volatile("vsetvli %0, %1, e32, m1, ta, ma" : "=r"(block_size_n) : "r"(N));
    
    // load the vector
    asm volatile("vle32.v v1, (%0)" : : "r"(vector->vector));
    //printf("Size: %d \n", cmat->matrix->col); 
    int row_ind = 0;
    int shift = 0;
    int old_i = 0;
    // printf("Bitvector: %d \n", cmat->bitvector);
    // do the matrix vector product 
    // To do replace this with assembly function
    for (int i = 0; i < cmat->matrix->col; i++) {
        if (cmat->bitvector & (1 << i)) {
            // load row in vector v2, which represents one row in matrix
            asm volatile("vle32.v v2, (%0)" : : "r"(&cmat->matrix->matrix[row_ind][0]));
            shift  = i - old_i;
            while(shift > 0){
                // get the first element
                asm volatile("vmv.x.s t2, v1");
                asm volatile("vslide1down.vx v1, v1, t2");
                shift--;
                }
            asm volatile("vmacc.vv v3, v1, v2");
            row_ind++;
            old_i = i;
            }
            
        
        
    }
    
    asm volatile("vse32.v v3, (%0)" : : "r"(res->vector));    

    return res;


}


