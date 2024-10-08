#include "spMv.h"
#include "debug.h"
#include <arm_sve.h> // LINK: https://developer.arm.com/architectures/instruction-sets/intrinsics/#f:@navigationhierarchiessimdisa=[sve]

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
    
    #ifdef arm
    size_t i,ri=0;;

    // Mask array for the vector length
    svbool_t pg = svwhilelt_b64((uint64_t)0, (uint64_t)spM.row_block_size);

    size_t data_block_offset = 0;

    // iterate over the blocks
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        
         // load the values of the vector v_in
        // svld1 by the default is the same svld1_f64
        svfloat64_t v1 = svld1_f64(pg, &v_in[col_offset]);
        
        // generate the mask for the values that are not in the current block
        svbool_t pg_mask = svwhilelt_b64((uint64_t)0, (uint64_t)spM.blocks[block_i].num_elementsinrow);
        
        for(i = 0; i < spM.blocks[block_i].num_nonzeros ; i=i+svcntd())
        {    
            // load the values of the matrix
            svfloat64_t v2 = svld1_f64(pg_mask, &spM.data[i + data_block_offset]);
            // load the col index
            svuint64_t v3 = svld1_u64(pg_mask, &spM.col[i + data_block_offset]); 
            // gather the values of the vector v_in according the col index
            svfloat64_t v4 = svtbl_f64(v1, v3);
            // multiply the values with the data
            v4 = svmul_f64_z(pg_mask, v2, v4);
            // store the result
            svst1_f64(pg_mask, &v_inter[i+data_block_offset], v4);
            //asm volatile("vse64.v v4, (%0)" : : "r"(&v_inter[i + data_block_offset]));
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

    int req_vlen2, avlen2;
    double sum=0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t block_row=0;
        while(spM.rowptr[ri]  < spM.blocks[block_i].num_nonzeros){
            size_t r=block_row+row_offset;
            
            req_vlen2 = -(spM.rowptr[ri] - spM.rowptr[ri+1]);
            if (req_vlen2 != 0)
            {   
                // Mask array for the vector length
                svbool_t pg = svwhilelt_b64((uint64_t)0, (uint64_t)req_vlen2);
                
                // Load the values of the vector v_intermediate
                size_t element_index = spM.blocks[block_i].block_offset + spM.rowptr[ri];
                svfloat64_t v1 = svld1_f64(pg, &v_inter[element_index]);
                
                // Perform reduction
                double sum = svaddv_f64(pg, v1);
                
                // Store the result
                v_out[r] += sum;
            }
            ri++;
            block_row++;
        }
        ri++;
    }


    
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
    // // allocate vector for intermediate results
    double* v_inter = (double *)malloc(spM.num_blocks * spM.col_block_size * sizeof(double));

    #ifdef arm
    size_t i, r, ri = 0;
    // Mask array for the vector length

    size_t data_block_offset = 0;
    // iterate over the blocks

    svbool_t pg = svwhilelt_b64((uint64_t)0, (uint64_t)spM.row_block_size);

    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;


        // load the values of the vector v_in
        // svld1 by the default is the same svld1_f64
        svfloat64_t v1 = svld1_f64(pg, &v_in[col_offset]);
        
        // generate the mask for the values that are not in the current block
        svbool_t pg_mask = svwhilelt_b64((uint64_t)0, (uint64_t)spM.blocks[block_i].num_elementsinrow);

        for(r = 0; r < spM.row_block_size ; r++)
        {    
            size_t offset = r * spM.blocks[block_i].num_elementsinrow;
            // load the values of the matrix
            svfloat64_t v2 = svld1_f64(pg_mask, &spM.data[offset + data_block_offset]);
            // load the col index
            svuint64_t v3 = svld1_u64(pg_mask, &spM.col[offset + data_block_offset]);
            // gather the values of the vector v_in according to the col index
            svfloat64_t v4 = svtbl_f64(v1, v3);
            // multiply the values with the data
            v4 = svmul_f64_z(pg_mask, v2, v4);
            // masked reduction
            v_inter[ri] = svadda_f64(pg_mask, 0.0, v4);
            ri++;
        }
        data_block_offset += spM.row_block_size * spM.blocks[block_i].num_elementsinrow;
    }

    #if DEBUG
    for(i = 0; i < spM.num_nonzeros; i++)
    {
        printf("v_inter[%zu] = %f\n", i, v_inter[i]);
    }

    // reduction loop
    pg = svwhilelt_b64((uint64_t)0, (uint64_t)spM.col_block_size);
    
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        // load the initial values of the vector v_out in v1 
        svfloat64_t v1 = svld1(pg, &v_out[row_offset]);
        // load the values of the intermediate vector in v2
        svfloat64_t v2 = svld1(pg, &v_inter[block_i * spM.col_block_size]);
        // add the values of the intermediate vector to the values of the vector v_out
        v1 = svadd_f64_z(pg, v1, v2);
        // store the result
        svst1(pg, &v_out[row_offset], v1);
    }
    #endif
    #endif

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

