#include "spMv.h"
#include "debug.h"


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
    #ifdef rvv
    int req_vlen, avlen; 
    size_t i, j;
    // load the X vector
    // Load the vector -> Persume that vec_len is long enough for the row
    req_vlen = spM.num_rows;
    asm volatile("vsetvli %0, %1, e64, m1, ta, ma" : "=r"(avlen) : "r"(req_vlen));
    // allocate vector for intermediate results
    double* v_inter = (double *)malloc(spM.num_nonzeros * sizeof(double));

    // load v_in      
    asm volatile("vle64.v v1, (%0)" : : "r"(&v_in[0]));
    
    for (i = 0; i < spM.num_nonzeros; i=i+avlen)
    {
        
        // load the values 
        asm volatile("vle64.v v2, (%0)" : : "r"(&spM.data[i]));
        // load the col index
        asm volatile("vle64.v v3, (%0)" : : "r"(&spM.col[i]));
        // gather the values of the vector v_in according the col index
        asm volatile("vrgather.vv v4, v1, v3");
        // multiply the values with the data
        asm volatile("vfmul.vv v4, v2, v4");
        // store the result
        asm volatile("vse64.v v4, (%0)" : : "r"(&v_inter[i]));
    }


    
    // to be done 
    // for(; i< spM.num_nonzeros; i++)
    // {
    //     v_out[spM.col[i]] += spM.data[i] * v_in[spM.col[i]];
    // }

    // sum the values of the intermediate vector
    for (i = 0; i < spM.num_rows; i++)
    {
        for (j = spM.rowptr[i]; j < spM.rowptr[i + 1]; j++)
        {
            v_out[i] += v_inter[j];
        }
    }


    #if DEBUG
    // store the result 
    // iterate over the rows
    // print the input vector 
    for (i = 0; i < spM.num_rows; i++)
    {
        printf("v_in[%zu] = %f\n", i, v_in[i]);
    }

    // print the sparse matrix 
    for (i = 0; i < spM.num_nonzeros; i++)
    {
        printf("spM.data[%zu] = %f\n", i, spM.data[i]);
    }

    // print the sparse matrix 
    for (i = 0; i < spM.num_nonzeros; i++)
    {
        printf("v_inter[%zu] = %f\n", i, v_inter[i]);
    }


    for(i = 0; i < spM.num_nonzeros; i++)
    {
        printf("spM.col[%zu] = %zu\n", i, spM.col[i]);
    }

    for(i = 0; i < spM.num_rows + 1; i++)
    {
        printf("spM.rowptr[%zu] = %zu\n", i, spM.rowptr[i]);
    }

    for (i = 0; i < spM.num_rows; i++)
    {
        printf("v_out[%zu] = %f\n", i, v_out[i]);
    }
    #endif

    #endif
    return v_out;
}

double *spMv_vell(struct mtx_ELL spM, double *v_in, double *v_out)
{   
   
    //     for (size_t j = 0; j < spM.num_elementsinrow; j++)
    //         v_out[i] += spM.data[j * spM.num_rows + i] * v_in[spM.col[j * spM.num_rows + i]];
    // return v_out;
    #ifdef rvv
    int req_vlen, avlen;
    size_t i, j;
    
    // load the X vector
    // Load the vector -> Persume that vec_len is long enough for the row
    req_vlen = spM.num_rows;
    asm volatile("vsetvli %0, %1, e64, m1, ta, ma" : "=r"(avlen) : "r"(req_vlen));
    
    // load X vector
    asm volatile("vle64.v v1, (%0)" : : "r"(&v_in[0]));
    // create mask
    int* mask_array = (int *)malloc(spM.num_rows * sizeof(int));
    for (i = 0; i < spM.num_rows; i++)
    {
        mask_array[i] = i > spM.num_elementsinrow;
    }
    asm volatile("vle64.v v0, (%0)" : : "r"(&mask_array[0]));
    asm volatile("vmslt.vx v0, v0, %0" : : "r"(spM.num_elementsinrow));

    #if DEBUG
    
    double* v_inter = (double *)malloc(spM.num_rows * sizeof(double));
    #endif


    for (size_t i = 0; i < spM.num_rows; i++){
        // load row of nnz values
        asm volatile("vle64.v v2, (%0), v0.t" : : "r"(&spM.data[i * spM.num_elementsinrow]));
        asm volatile("vle64.v v3, (%0), v0.t" : : "r"(&spM.col[i * spM.num_elementsinrow]));
        // gather the values of the vector v_in according the col index
        asm volatile("vrgather.vv v4, v1, v3");
        // multiply the values with the data
        asm volatile("vfmul.vv v4, v2, v4");
        asm volatile("vfsub.vv v5, v4, v4"); // set v5 to 0, for reduction 
        // reduce the values
        asm volatile("vfredsum.vs v4, v4, v5");
        // store the result
        asm volatile("vfmv.f.s %0, v4" : "=f"(v_out[i]));
    }

    #if DEBUG

    printf("%d", spM.num_elementsinrow);

    for( i = 0; i < avlen; i++)
    {
        printf("v_out[%zu] = %f\n", i, v_out[i]);
    }

    for ( i = 0; i<12 ; i++)
    {
        printf("spm.data[%zu] = %f\n", i, spM.data[i]);
    }

    for ( i = 0; i<12 ; i++)
    {
        printf("spm.col[%zu] = %d\n", i, spM.col[i]);
    }

    printf("spM.num_rows = %zu\n", spM.num_rows);


    #endif
    #endif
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

