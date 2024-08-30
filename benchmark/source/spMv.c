#include "spMv.h"
#include "debug.h"
#include <stdint.h>

double *spMv_coo(struct mtx_COO spM, double *v_in, double *v_out)
{
    //for (size_t i = 0; i < spM.num_nonzeros; i++)
    //    v_out[spM.row[i]] += spM.data[i] * v_in[spM.col[i]];
    //return v_out;

    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        for (size_t i = 0; i < spM.blocks[block_i].num_nonzeros; i++)
        {
            size_t element_index=spM.blocks[block_i].block_offset+i;
            v_out[spM.row[element_index]+row_offset] += spM.data[element_index] * v_in[spM.col[element_index]+col_offset];
        }
    }
    return v_out;
}

double *spMv_csr(struct mtx_CSR spM, double *v_in, double *v_out)
{
    //for (size_t i = 0; i < spM.num_rows; i++)
    //    for (size_t j = spM.rowptr[i]; j < spM.rowptr[i + 1]; j++)
    //        v_out[i] += spM.data[j] * v_in[spM.col[j]];
    size_t ri=0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t block_row=0;
        while(spM.rowptr[ri]  < spM.blocks[block_i].num_nonzeros){
            size_t r=block_row+row_offset;
            for (size_t i = spM.rowptr[ri]; i < spM.rowptr[ri+1]; i++)
            {
                size_t element_index=spM.blocks[block_i].block_offset+i;
                v_out[r] += spM.data[element_index] * v_in[spM.col[element_index]+col_offset];
            }
            ri++;
            block_row++;
        }
        ri++;
    }
    return v_out;
}

double *spMv_ecsr(struct mtx_ECSR spM, double *v_in, double *v_out)
{
    //for (size_t i = 0; i < spM.num_rows; i++)
    //    for (size_t j = spM.rowptr[i]; j < spM.rowptr[i + 1]; j++)
    //        v_out[i] += spM.data[j] * v_in[spM.col[j]];
    size_t ri=0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t block_row=0;
        while(spM.rowptr[ri+1]>=spM.rowptr[ri]){
            size_t r=block_row+row_offset;
            size_t col_i=0;
            for (size_t i = spM.rowptr[ri]; i < spM.rowptr[ri+1]; i++)
            {
                size_t element_index=spM.blocks[block_i].block_offset+i;
                v_out[r] += spM.data[element_index] * v_in[col_offset+spM.col[ri]+col_i];
                col_i++;
            }
            ri++;
            block_row++;
        }
        ri++;
    }
    return v_out;
}

double *spMv_ell(struct mtx_ELL spM, double *v_in, double *v_out)
{
    //for (size_t i = 0; i < spM.num_rows; i++)
    //    for (size_t j = 0; j < spM.num_elementsinrow; j++)
    //        v_out[i] += spM.data[j * spM.num_rows + i] * v_in[spM.col[j * spM.num_rows + i]];
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        for(size_t r=0; r<spM.row_block_size; r++){
            for (size_t i = 0; i < spM.blocks[block_i].num_elementsinrow; i++)
            {
                size_t element_index=r*spM.blocks[block_i].num_elementsinrow+spM.blocks[block_i].block_offset+i;
                v_out[row_offset+r] += spM.data[element_index] * v_in[spM.col[element_index]+col_offset];
            }
        }
    }


    return v_out;
}


double *spMv_vcsr(struct mtx_CSR spM, double *v_in, double *v_out)
{   

    // allocate vector for intermediate results
    double* v_inter = (double *)malloc(spM.num_nonzeros * sizeof(double));
    
    #ifdef rvv
    int req_vlen, avlen; 
    size_t i;

   

    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    asm volatile("vsetvli %0, %1, e64, m1" : "=r"(avlen) : "r"(req_vlen));

    size_t ri=0;

    // Mask array for the vector length
    int* mask_array = (int *)malloc(spM.row_block_size * sizeof(int));
    for (i = 0; i < spM.row_block_size; i++)
    {
        mask_array[i] = 0;
    }
    // differ data among the blocks, look at the notes 
    size_t data_block_offset = 0;

    // iterate over the blocks
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        
        // load the values
        asm volatile("vle.v v1, (%0)" : : "r"(&v_in[0]+col_offset));
        
        for(i = 0; i < spM.blocks[block_i].num_nonzeros ; i=i+avlen)
        {    
            asm volatile("vle.v v0, (%0)" : : "r"(&mask_array[0]));
            // // load the values of the matrix
            asm volatile("vle.v v2, (%0)" : : "r"(&spM.data[i + data_block_offset]));
            // move v2 to v4    
            //asm volatile("vmv.v.v v4, v2");
            // load the col index
            asm volatile("vle.v v3, (%0)" : : "r"(&spM.col[i + data_block_offset]));  
            // gather the values of the vector v_in according the col index
            asm volatile("vrgather.vv v4, v1, v3");
            // multiply the values with the data
            asm volatile("vfmul.vv v4, v2, v4");
            // store the result
            asm volatile("vse.v v4, (%0)" : : "r"(&v_inter[i + data_block_offset]));
        }

        // print the col values
        #if DEBUG1
        for (i = 0; i < spM.blocks[block_i].num_nonzeros; i++)
        {
            printf("spM.col[%zu] = %ld\n", i, spM.col[i+data_block_offset]);
        }
        #endif

        data_block_offset += spM.blocks[block_i].num_nonzeros;
    }

    // int req_vlen2, avlen2;
    // double sum=0;
    // for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    // {
    //     size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
    //     size_t block_row=0;
    //     while(spM.rowptr[ri]  < spM.blocks[block_i].num_nonzeros){
    //         size_t r=block_row+row_offset;
            
    //         req_vlen2 = -(spM.rowptr[ri] - spM.rowptr[ri+1]);
    //         if (req_vlen2 != 0)
    //         {   
    //             asm volatile("vsetvli %0, %1, e64, m1" : "=r"(avlen2) : "r"(req_vlen2));
    //             // load the values of the vector v_interminediate in v2
    //             size_t element_index=spM.blocks[block_i].block_offset+spM.rowptr[ri];
    //             asm volatile("vle.v v1, (%0)" : : "r"(&v_inter[element_index]));
    //             asm volatile("vfsub.vv v5, v5, v5"); // set v5 to 0, for reduction
    //             asm volatile("vfredsum.vs v1, v1, v5");
    //             // store the result
    //             asm volatile("vfmv.f.s %0, v1" : "=f"(v_inter[element_index]));
    //             v_out[r] += v_inter[element_index];
    //         }
    //         ri++;
    //         block_row++;
    //     }
    //     ri++;
    // }

    
    // reduction loop 
    

    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t block_row=0;
        while(spM.rowptr[ri]  < spM.blocks[block_i].num_nonzeros){
            size_t r=block_row+row_offset;
            for (size_t i = spM.rowptr[ri]; i < spM.rowptr[ri+1]; i++)
            {
                size_t element_index=spM.blocks[block_i].block_offset+i;
                v_out[r] += v_inter[element_index];
            }
            ri++;
            block_row++;
        }
        ri++;
    }

    free(mask_array);
    
    #if DEBUG1
    // store the result 
    // iterate over the rows
    // print the input vector 
    
    // print the sparse matrix 
    for (i = 0; i < spM.num_nonzeros; i++)
    {
        printf("v_inter[%zu] = %f\n", i, v_inter[i]);
    }
    
    printf("**************\n");
    for (i = 0; i <= spM.num_nonzeros+1; i++)
    {
        printf("spM.row_ptr[%zu] = %ld\n", i, spM.rowptr[i]);
    }

    


    #endif

    #endif

    free(v_inter);

    return v_out;
}

double *spMv_vell(struct mtx_ELL spM, double *v_in, double *v_out)
{   
   
    //     for (size_t j = 0; j < spM.num_elementsinrow; j++)
    //         v_out[i] += spM.data[j * spM.num_rows + i] * v_in[spM.col[j * spM.num_rows + i]];
    // return v_out;
    double* v_inter = (double *)malloc(spM.num_blocks * spM.col_block_size * sizeof(double));
    uint64_t* mask_array = (uint64_t *)malloc(spM.row_block_size * sizeof(uint64_t));

    #ifdef rvv
    int req_vlen, avlen;
    size_t i, r, ri = 0;
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    asm volatile("vsetvli %0, %1, e64, m1" : "=r"(avlen) : "r"(req_vlen));
    // printf("Vector len: %d \n", avlen );
    // Mask array for the vector length

    size_t data_block_offset = 0;
    // iterate over the blocks
    for(i = 0; i < spM.row_block_size; i++)
    {
        mask_array[i] = i;
    }
    asm volatile("vle.v v7, (%0)" : : "r"(&mask_array[0]));
    asm volatile("vfsub.vv v5, v5, v5"); // set v5 to 0, for reduction

    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        // create mask for the vector length 
        asm volatile("vle.v v1, (%0)" : : "r"(&v_in[0]+col_offset));
        // create zero vector for reduction 
        
        for(r = 0; r < spM.row_block_size ; r++)
        {    
            size_t offset = r*spM.blocks[block_i].num_elementsinrow;
            //generate the mask for the values that are not in the current block
            //Load the scalar into vector register v1
            asm volatile("vmslt.vx v0, v7, %0" : : "r"(spM.blocks[block_i].num_elementsinrow));
            // load the values of the matrix
            asm volatile("vle.v v2, (%0)" : : "r"(&spM.data[offset+data_block_offset]));
            // load the col index
            asm volatile("vle.v v3, (%0)" : : "r"(&spM.col[offset + data_block_offset]));  
            // gather the values of the vector v_in according the col index
            asm volatile("vrgather.vv v4, v1, v3");
            
            //asm volatile("vadd.vv v4, v1, v3");
            // multiply the values with the data
            asm volatile("vfmul.vv v4, v2, v4");
            // masked reduction
            asm volatile("vfredsum.vs v4, v4, v5, v0.t");
            // store the result
            asm volatile("vfmv.f.s %0, v4" : "=f"(v_inter[ri]));
            ri++;
        }
        data_block_offset += spM.row_block_size*spM.blocks[block_i].num_elementsinrow;
    }

    #if DEBUG1
    for(i = 0; i < spM.num_nonzeros; i++)
    {
        printf("v_inter[%zu] = %f\n", i, v_inter[i]);
    }
    #endif
    // reduction loop
    req_vlen = spM.col_block_size;
    //asm volatile("vsetvli %0, %1, e64, m1" : "=r"(avlen) : "r"(req_vlen));
    

    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        // load the initial values of the vector v_out in v1 
        asm volatile("vle.v v1, (%0)" : : "r"(&v_out[0]+row_offset));
        // load the values of the intermediate vector in v2
        asm volatile("vle.v v2, (%0)" : : "r"(&v_inter[0]+block_i*spM.col_block_size));
        // add the values of the intermediate vector to the values of the vector v_out
        asm volatile("vfadd.vv v1, v1, v2");
        // store the result
        asm volatile("vse.v v1, (%0)" : : "r"(&v_out[0]+row_offset));
    }


    
    #endif

    free(mask_array);
    free(v_inter);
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
    case ECSR:
        return spMv_ecsr(*(spM.M.mECSR), v_in, v_out);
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

