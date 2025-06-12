#include "spMv.h"
#include <math.h>
#include <stdint.h>


double *spMv_coo(struct mtx_COO spM, double *v_in, double *v_out)
{
    // for (size_t i = 0; i < spM.num_nonzeros; i++)
    //     v_out[spM.row[i]] += spM.data[i] * v_in[spM.col[i]];
    // return v_out;

    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        for (size_t i = 0; i < spM.blocks[block_i].num_nonzeros; i++)
        {
            size_t element_index = spM.blocks[block_i].block_offset + i;
            v_out[spM.row[element_index] + row_offset] +=
                spM.data[element_index] * v_in[spM.col[element_index] + col_offset];
        }
    }
    return v_out;
}

double *spMv_csr(struct mtx_CSR spM, double *v_in, double *v_out)
{
    // for (size_t i = 0; i < spM.num_rows; i++)
    //     for (size_t j = spM.rowptr[i]; j < spM.rowptr[i + 1]; j++)
    //         v_out[i] += spM.data[j] * v_in[spM.col[j]];
    size_t ri = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t block_row = 0;
        while (spM.rowptr[ri] < spM.blocks[block_i].num_nonzeros)
        {
            size_t r = block_row + row_offset;
            for (size_t i = spM.rowptr[ri]; i < spM.rowptr[ri + 1]; i++)
            {
                size_t element_index = spM.blocks[block_i].block_offset + i;
                v_out[r] += spM.data[element_index] * v_in[spM.col[element_index] + col_offset];
                //printf("r = %zu ", r); 
                //printf("Index: %zu \n",spM.col[ri]);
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
    // for (size_t i = 0; i < spM.num_rows; i++)
    //     for (size_t j = spM.rowptr[i]; j < spM.rowptr[i + 1]; j++)
    //         v_out[i] += spM.data[j] * v_in[spM.col[j]];
    size_t ri = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t block_row = 0;
        while (spM.rowptr[ri + 1] >= spM.rowptr[ri])
        {
            size_t r = block_row + row_offset;
            size_t col_i = 0;
            for (size_t i = spM.rowptr[ri]; i < spM.rowptr[ri + 1]; i++)
            {
                size_t element_index = spM.blocks[block_i].block_offset + i;
                v_out[r] += spM.data[element_index] * v_in[col_offset + spM.col[ri] + col_i];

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
    // for (size_t i = 0; i < spM.num_rows; i++)
    //     for (size_t j = 0; j < spM.num_elementsinrow; j++)
    //         v_out[i] += spM.data[j * spM.num_rows + i] * v_in[spM.col[j * spM.num_rows + i]];
    // print the data field in spm
    
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        // row-major order multiplication
        // for (size_t r = 0; r < spM.row_block_size; r++)
        // {
        //     for (size_t i = 0; i < spM.blocks[block_i].num_elementsinrow; i++)
        //     {
        //         size_t element_index = r * spM.blocks[block_i].num_elementsinrow + spM.blocks[block_i].block_offset +
        //         i; v_out[row_offset + r] += spM.data[element_index] * v_in[spM.col[element_index] + col_offset];
        //     }
        // }
        
      
        for (size_t r = 0; r < spM.row_block_size; r++)
        {
            for (size_t i = 0; i < spM.blocks[block_i].num_elementsinrow; i++)
            {
                size_t element_index = i * spM.row_block_size + spM.blocks[block_i].block_offset + r;
                v_out[row_offset + r] += spM.data[element_index] * v_in[spM.col[element_index] + col_offset];

            }
        }
    }

    return v_out;
}


double *spMv_vcsr(struct mtx_CSR spM, double *v_in, double *v_out)
{
    // allocate vector for intermediate results
    double *v_inter = (double *)malloc(spM.num_nonzeros * sizeof(double));
    uint64_t *v_help = (uint64_t *)malloc(spM.row_block_size * sizeof(double));

#ifdef rvv
    int avlen, traverse;
    size_t i, ri = 0, occupy_vec = 0, block_row = 0, data_block_offset = 0;
    size_t col_offset, row_offset;
    int begin_vec, end_vec;
    double temp;
    
    // set the vector length; It is equal to the row block size of the matrix
    asm volatile("vsetvli %0, %1, e64, m1, tu, mu" : "=r"(avlen) : "r"(spM.row_block_size));

    // initialize the v31 as index array
    asm volatile("vid.v v31");

    // comment: it breaks on last block, this is something with gather operation
    for (size_t block_i = 0; block_i < spM.num_blocks-1; block_i++)
    {

        // ROW and COL offset
        col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;

        // load the vector
        //asm volatile("vle.v v1, (%0)" : : "r"(&v_in[0] + col_offset));

        temp = 0.0;
        traverse = 0;
        block_row = 0;
       
        for (i = 0; i < spM.blocks[block_i].num_nonzeros; i = i + avlen)
        {   
            // // load the values of the matrix
            asm volatile("vle64.v v2, (%0)" : : "r"(&spM.data[i + data_block_offset]));
            // move v2 to v4
            asm volatile("vle64.v v3, (%0)" : : "r"(&spM.col[i + data_block_offset]));
            asm volatile("vsll.vx v3, v3, %0 " : : "r"(3)); // multiply the col index with 8
           
            asm volatile("vluxei64.v v4, (%0), v3" : : "r"(&v_in[col_offset]));
            // multiply the values with the data
            asm volatile("vfmul.vv v4, v2, v4");

            // predicated reduction
            while (occupy_vec < avlen && (traverse * avlen + occupy_vec) < spM.blocks[block_i].num_nonzeros)
            {
                begin_vec = spM.rowptr[ri + 1] - avlen * traverse;
                end_vec = (((int)spM.rowptr[ri] - avlen * traverse) >= 0) ? (spM.rowptr[ri] - avlen * traverse) : 0;

                asm volatile("vmslt.vx v29, v31, %0" : : "r"(begin_vec));
                asm volatile("vmslt.vx v30, v31, %0" : : "r"(end_vec));
                asm volatile("vxor.vv v0, v29, v30");
                asm volatile("vfredsum.vs v6, v4, v5, v0.t");
                asm volatile("vfmv.f.s %0, v6" : "=f"(temp));

                v_out[block_row + row_offset] += temp;
                occupy_vec += (begin_vec - end_vec);

                if (occupy_vec <= avlen)
                {
                    block_row++;
                    ri++;
                }
            }
            traverse++;
            occupy_vec = 0;
        }
        occupy_vec = 0;
        ri++;

        // calculate the last elements using the remaining non-zero elements
        data_block_offset += spM.blocks[block_i].num_nonzeros;
    }

    // unroll last block
    // ROW and COL offset
    col_offset = spM.blocks[spM.num_blocks-1].block_index_col * spM.col_block_size;
    row_offset = spM.blocks[spM.num_blocks-1].block_index_row * spM.row_block_size;
    // load the vector
    //asm volatile("vle.v v1, (%0)" : : "r"(&v_in[0] + col_offset));
    temp = 0.0;
    traverse = 0;
    block_row = 0;

    for (i = 0; i < (spM.blocks[spM.num_blocks-1].num_nonzeros/avlen)*avlen; i = i + avlen){
        // // load the values of the matrix

        asm volatile("vle64.v v2, (%0)" : : "r"(&spM.data[i + data_block_offset]));
        // move v2 to v4
        asm volatile("vle64.v v3, (%0)" : : "r"(&spM.col[i + data_block_offset]));
        asm volatile("vsll.vx v3, v3, %0 " : : "r"(3)); // multiply the col index with 8
        asm volatile("vluxei64.v v4, (%0), v3" : : "r"(&v_in[col_offset]));
        // multiply the values with the data
        asm volatile("vfmul.vv v4, v2, v4");

        // predicated reduction
        while (occupy_vec < avlen && (traverse * avlen + occupy_vec) < spM.blocks[spM.num_blocks-1].num_nonzeros)
        {
            begin_vec = spM.rowptr[ri + 1] - avlen * traverse;
            end_vec = (((int)spM.rowptr[ri] - avlen * traverse) >= 0) ? (spM.rowptr[ri] - avlen * traverse) : 0;

            asm volatile("vmslt.vx v29, v31, %0" : : "r"(begin_vec));
            asm volatile("vmslt.vx v30, v31, %0" : : "r"(end_vec));
            asm volatile("vxor.vv v0, v29, v30");
            asm volatile("vfredsum.vs v6, v4, v5, v0.t");
            asm volatile("vfmv.f.s %0, v6" : "=f"(temp));

            v_out[block_row + row_offset] += temp;
            occupy_vec += (begin_vec - end_vec);

            if (occupy_vec <= avlen)
            {
                block_row++;
                ri++;
            }
        }
        traverse++;
        occupy_vec = 0;
    }
    occupy_vec = 0;

    // calculate the last elements using the remaining non-zero elements
    while (spM.rowptr[ri + 1] >= spM.rowptr[ri] )
    {
    
        size_t r = block_row + row_offset;
        for (size_t i = spM.rowptr[ri]; i < spM.rowptr[ri + 1]; i++)
        {
            size_t element_index = spM.num_nonzeros - spM.blocks[spM.num_blocks-1].num_nonzeros + i;
            v_out[r] += spM.data[element_index] * v_in[spM.col[element_index] + col_offset];
            //printf("r = %zu ", r); 
            //printf("Index: %zu \n",spM.col[ri]);
        }
        ri++;
        block_row++;
    }
    ri++;
    // print the col values

    // data_block_offset += spM.blocks[spM.num_blocks-1].num_nonzeros;

    // calculate for 

    #endif
    free(v_inter);
    free(v_help);


    return v_out;
}


double *spMv_vcsr_back(struct mtx_CSR spM, double *v_in, double *v_out)
{
    // allocate vector for intermediate results
    double *v_inter = (double *)malloc(spM.num_nonzeros * sizeof(double));
    uint64_t *v_help = (uint64_t *)malloc(spM.row_block_size * sizeof(double));

#ifdef rvv
    int avlen, traverse;
    size_t i, ri = 0, occupy_vec = 0, block_row = 0, data_block_offset = 0;
    size_t col_offset, row_offset;
    int begin_vec, end_vec;
    double temp;

    // set the vector length; It is equal to the row block size of the matrix
    asm volatile("vsetvli %0, %1, e64, m1, ta, ma" : "=r"(avlen) : "r"(spM.row_block_size));

    // initialize the v31 as index array
    asm volatile("vid.v v31");

#if DEBUG1
    for (i = 0; i < spM.num_nonzeros + 1; i++)
    {
        printf("spM.ptr[%zu] = %ld\n", i, spM.rowptr[i]);
    }

    printf("**************\n");

    for (i = 0; i < spM.num_nonzeros + 1; i++)
    {
        printf("spM.data[%zu] = %f\n", i, spM.data[i]);
    }
#endif

    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {

        // ROW and COL offset
        col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;

        // load the vector
        asm volatile("vle64.v v1, (%0)" : : "r"(&v_in[0] + col_offset));

        temp = 0.0;
        traverse = 0;
        block_row = 0;
        for (i = 0; i < spM.blocks[block_i].num_nonzeros; i = i + avlen)
        {

#if DEBUG1
            printf("**************\n");
            printf("BLOCK = %d\n", block_i);
            printf("**************\n");
#endif
            // // load the values of the matrix
            asm volatile("vle64.v v2, (%0)" : : "r"(&spM.data[i + data_block_offset]));
            // move v2 to v4
            asm volatile("vle64.v v3, (%0)" : : "r"(&spM.col[i + data_block_offset]));
            // gather the values of the vector v_in according the col index
            asm volatile("vrgather.vv v4, v1, v3");
            // multiply the values with the data
            asm volatile("vfmul.vv v4, v2, v4");
            // predicated reduction
            while (occupy_vec < avlen && (traverse * avlen + occupy_vec) < spM.blocks[block_i].num_nonzeros)
            {

                //  generate the mask for the values according to the rowptr
                //  Case Rowptr = [3,5]
                //  idx | 76543210
                //  i   | 00011111 (v29 = vID < 5 )
                // i+1  | 00000111 (v30 = vID < 3 )
                // mask = v29 ^ v30 = 00011000
                begin_vec = spM.rowptr[ri + 1] - avlen * traverse;
                end_vec = (((int)spM.rowptr[ri] - avlen * traverse) >= 0) ? (spM.rowptr[ri] - avlen * traverse) : 0;
#if DEBUG1
                printf("Traversal = %d\n", traverse);
                printf("begin_vec = %d, rowPtr_next = %d\n", begin_vec, spM.rowptr[ri + 1]);
                printf("end_vec = %d, rowPtr_cur = %d\n", end_vec, spM.rowptr[ri]);
#endif

                asm volatile("vmslt.vx v29, v31, %0" : : "r"(begin_vec));
                asm volatile("vmslt.vx v30, v31, %0" : : "r"(end_vec));
                asm volatile("vxor.vv v0, v29, v30");
                asm volatile("vfredsum.vs v6, v4, v5, v0.t");
                asm volatile("vfmv.f.s %0, v6" : "=f"(temp));

                v_out[block_row + row_offset] += temp;

                occupy_vec += (begin_vec - end_vec);
#if DEBUG1
                printf("**** occupy_vec = %d\n", occupy_vec);
                printf("temp = %f\n", temp);
                printf("v_out[%d] = %f\n", block_row + row_offset, v_out[block_row + row_offset]);
#endif
                if (occupy_vec <= avlen)
                {
                    block_row++;
                    ri++;
                }
            }
            traverse++;
            occupy_vec = 0;
        }
        occupy_vec = 0;
        ri++;

        // print the col values

        data_block_offset += spM.blocks[block_i].num_nonzeros;
    }

    // reduction loop

    // for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    // {
    //     size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
    //     size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
    //     size_t block_row=0;
    //     while(spM.rowptr[ri]  < spM.blocks[block_i].num_nonzeros){
    //         size_t r=block_row+row_offset;
    //         for (size_t i = spM.rowptr[ri]; i < spM.rowptr[ri+1]; i++)
    //         {
    //             size_t element_index=spM.blocks[block_i].block_offset+i;
    //             v_out[r] += v_inter[element_index];
    //         }
    //         ri++;
    //         block_row++;
    //     }
    //     ri++;
    // }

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
    for (i = 0; i <= spM.num_nonzeros + 1; i++)
    {
        printf("spM.row_ptr[%zu] = %ld\n", i, spM.rowptr[i]);
    }

#endif

#endif

    free(v_inter);
    free(v_help);

    return v_out;
}

// v2 version: relies on vector gather instruction and loads/saves the output when we enter a new row block
double *spMv_vell_vrgather(struct mtx_ELL spM, double *v_in, double *v_out)
{
   
#ifdef rvv
    int req_vlen, avlen;
    size_t r = 0;

    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    asm volatile("vsetvli %0, %1, e64, m1, tu, mu" : "=r"(avlen) : "r"(req_vlen));

    // initialize the v31 as index array
    asm volatile("vid.v v31");
    asm volatile("vsub.vv v2, v2, v2");

    for (size_t i = 0; i < spM.num_elements; i++) {
        printf("spM.data[%zu] = %f\n", i, spM.data[i]);
    }


    size_t data_block_offset = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {   
        
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        
        if((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i-1].block_index_row)){
            asm volatile("vle64.v v4, (%0)" : : "r"(&v_out[row_offset]));
        }

        if((block_i == 0) || (spM.blocks[block_i].block_index_col != spM.blocks[block_i-1].block_index_col)){
            asm volatile("vle64.v v3, (%0)" : : "r"(&v_in[col_offset]));
        }
        for (r = 0; r < spM.blocks[block_i].num_elementsinrow; r++)
        {   
            // load the data 
            asm volatile("vle64.v v1, (%0) " : : "r"(&spM.data[r* spM.row_block_size + data_block_offset]));
            // load the col index. 
            asm volatile("vle64.v v2, (%0)" : : "r"(&spM.col[r* spM.row_block_size + data_block_offset]));
            // load the v_in 
            asm volatile("vrgather.vv v5, v3, v2");
            // multiply the values with the data
            asm volatile("vfmacc.vv v4, v1, v5");
        }
        data_block_offset += spM.row_block_size * spM.blocks[block_i].num_elementsinrow;
        if((block_i == spM.num_blocks-1) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i+1].block_index_row)){
            asm volatile("vse64.v v4, (%0)" : : "r"(&v_out[row_offset]));
        }
    }
    // store the result
#endif

    return v_out;
}

// _vrgather_lmul version: relies on vector gather instruction and loads/saves the output when we enter a new row block. Employs also LMUL > 1
double *spMv_vell_vrgather_lmul(struct mtx_ELL spM, double *v_in, double *v_out)
{
   
#ifdef rvv
    int req_vlen, avlen, lmul;
    size_t r = 0;

    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    lmul = req_vlen / 64; // assuming the row block size is a multiple of 64
    if (lmul == 1) {
        asm volatile("vsetvli %0, %1, e64, m1, tu, mu" : "=r"(avlen) : "r"(req_vlen));
    } else if (lmul == 2) {
        asm volatile("vsetvli %0, %1, e64, m2, tu, mu" : "=r"(avlen) : "r"(req_vlen));
    } else if (lmul == 4) {
        asm volatile("vsetvli %0, %1, e64, m4, tu, mu" : "=r"(avlen) : "r"(req_vlen));
    } else {
        printf("Unsupported LMUL value: %d\n", lmul);
    }



    size_t data_block_offset = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {   
        
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        
        if((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i-1].block_index_row)){
            asm volatile("vle64.v v12, (%0)" : : "r"(&v_out[row_offset]));
        }

        if((block_i == 0) || (spM.blocks[block_i].block_index_col != spM.blocks[block_i-1].block_index_col)){
            asm volatile("vle64.v v8, (%0)" : : "r"(&v_in[col_offset]));
        }
        for (r = 0; r < spM.blocks[block_i].num_elementsinrow; r++)
        {   
            // load the data 
            asm volatile("vle64.v v0, (%0) " : : "r"(&spM.data[r* spM.row_block_size + data_block_offset]));
            // load the col index. 
            asm volatile("vle64.v v4, (%0)" : : "r"(&spM.col[r* spM.row_block_size + data_block_offset]));
            // load the v_in 
            asm volatile("vrgather.vv v16, v8, v4");
            // multiply the values with the data
            asm volatile("vfmacc.vv v12, v0, v16");
        }
        data_block_offset += spM.row_block_size * spM.blocks[block_i].num_elementsinrow;
        if((block_i == spM.num_blocks-1) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i+1].block_index_row)){
            asm volatile("vse64.v v12, (%0)" : : "r"(&v_out[row_offset]));
        }
    }
    // store the result
#endif

    return v_out;
}

// _vrgather_lmul version: relies on vector gather instruction and loads/saves the output when we enter a new row block. Employs also LMUL > 1
double *spMv_vell(struct mtx_ELL spM, double *v_in, double *v_out)
{
   
#ifdef rvv
    int req_vlen, avlen, lmul;
    size_t r = 0;

    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    lmul = req_vlen / 64; // assuming the row block size is a multiple of 64
    asm volatile("vsetvli %0, %1, e64, m1, tu, mu" : "=r"(avlen) : "r"(req_vlen));
    

    size_t data_block_offset = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {   
        
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        
        if((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i-1].block_index_row)){
            asm volatile("vle64.v v12, (%0)" : : "r"(&v_out[row_offset]));
        }

        if((block_i == 0) || (spM.blocks[block_i].block_index_col != spM.blocks[block_i-1].block_index_col)){
            asm volatile("vle64.v v8, (%0)" : : "r"(&v_in[col_offset]));
        }
        for (r = 0; r < spM.blocks[block_i].num_elementsinrow; r++)
        {   
            // load the data 
            asm volatile("vle64.v v0, (%0) " : : "r"(&spM.data[r* spM.row_block_size + data_block_offset]));
            // load the col index. 
            asm volatile("vle64.v v4, (%0)" : : "r"(&spM.col[r* spM.row_block_size + data_block_offset]));
            // load the v_in 
            asm volatile("vrgather.vv v16, v8, v4");
            // multiply the values with the data
            asm volatile("vfmacc.vv v12, v0, v16");
        }
        data_block_offset += spM.row_block_size * spM.blocks[block_i].num_elementsinrow;
        if((block_i == spM.num_blocks-1) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i+1].block_index_row)){
            asm volatile("vse64.v v12, (%0)" : : "r"(&v_out[row_offset]));
        }
    }
    // store the result
#endif

    return v_out;
}

// v1 version: relies on gather instruction and loads/saves the output when we enter a new row block
double *spMv_vell_v1(struct mtx_ELL spM, double *v_in, double *v_out)
{
   
#ifdef rvv
    int req_vlen, avlen;
    size_t r = 0;
    
    //double *v_inter = (double *)malloc(spM.num_nonzeros * sizeof(double));

    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    asm volatile("vsetvli %0, %1, e64, m1, tu, mu" : "=r"(avlen) : "r"(req_vlen));

    // initialize the v31 as index array
    asm volatile("vsub.vv v2, v2, v2");

    size_t data_block_offset = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {   
        
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        
        if((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i-1].block_index_row)){
            asm volatile("vle64.v v4, (%0)" : : "r"(&v_out[row_offset]));
        }
        for (r = 0; r < spM.blocks[block_i].num_elementsinrow; r++)
        {   
            // load the data 
            asm volatile("vle64.v v1, (%0) " : : "r"(&spM.data[r* spM.row_block_size + data_block_offset]));
            // load the col index. Multiply the col index with 8, because the data is stored in 8 bytes 
            asm volatile("vle64.v v2, (%0)" : : "r"(&spM.col[r* spM.row_block_size + data_block_offset]));
            asm volatile("vsll.vx v2, v2, %0 " : : "r"(3)); // multiply the col index with 8
            // gather the values of the vector v_in according the col index
            asm volatile("vluxei64.v v3, (%0), v2" : : "r"(&v_in[col_offset]));  
            // multiply the values with the data
            asm volatile("vfmacc.vv v4, v1, v3");
        }
        data_block_offset += spM.row_block_size * spM.blocks[block_i].num_elementsinrow;
        if((block_i == spM.num_blocks-1) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i+1].block_index_row)){
            asm volatile("vse64.v v4, (%0)" : : "r"(&v_out[row_offset]));
        }
    }
    // store the result
#endif

    return v_out;
}

// v1_lmul version: relies on gather instruction and loads/saves the output when we enter a new row block. Employs also 
double *spMv_vell_v1_lmul(struct mtx_ELL spM, double *v_in, double *v_out)
{
   
#ifdef rvv
    int req_vlen, avlen;
    size_t r = 0;
    
    //double *v_inter = (double *)malloc(spM.num_nonzeros * sizeof(double));

    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    asm volatile("vsetvli %0, %1, e64, m4, tu, mu" : "=r"(avlen) : "r"(req_vlen));

    printf("avlen = %d\n", avlen);
    size_t data_block_offset = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {   
        
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        
        if((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i-1].block_index_row)){
            asm volatile("vle64.v v12, (%0)" : : "r"(&v_out[row_offset]));
        }
        for (r = 0; r < spM.blocks[block_i].num_elementsinrow; r++)
        {   
            // load the data 
            asm volatile("vle64.v v0, (%0) " : : "r"(&spM.data[r* spM.row_block_size + data_block_offset]));
            // load the col index. Multiply the col index with 8, because the data is stored in 8 bytes 
            asm volatile("vle64.v v4, (%0)" : : "r"(&spM.col[r* spM.row_block_size + data_block_offset]));
            asm volatile("vsll.vx v4, v4, %0 " : : "r"(3)); // multiply the col index with 8
            // gather the values of the vector v_in according the col index
            asm volatile("vluxei64.v v8, (%0), v4" : : "r"(&v_in[col_offset]));  
            // multiply the values with the data
            asm volatile("vfmacc.vv v12, v0, v8");
        }
        data_block_offset += spM.row_block_size * spM.blocks[block_i].num_elementsinrow;
        if((block_i == spM.num_blocks-1) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i+1].block_index_row)){
            asm volatile("vse64.v v12, (%0)" : : "r"(&v_out[row_offset]));
        }
    }
    // store the result
#endif

    return v_out;
}


// Basic version of the vell. The row is always saved before entering the new block
double *spMv_vell_basic(struct mtx_ELL spM, double *v_in, double *v_out)
{
   
#ifdef rvv
    int req_vlen, avlen;
    size_t r = 0;
    
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    asm volatile("vsetvli %0, %1, e64, m1, tu, mu" : "=r"(avlen) : "r"(req_vlen));

    // initialize the v31 as index array
    asm volatile("vid.v v31");
    asm volatile("vsub.vv v2, v2, v2");

    size_t data_block_offset = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {   
        
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        asm volatile("vle64.v v4, (%0)" : : "r"(&v_out[row_offset]));
        // create the mask 
       // asm volatile("vmslt.vx v0, v31, %0" : : "r"(spM.blocks[block_i].num_elementsinrow));
        asm volatile("vmslt.vx v0, v31, %0" : : "r"(spM.blocks[block_i].num_elementsinrow));
        for (r = 0; r < spM.blocks[block_i].num_elementsinrow; r++)
        {   
            // load the data 
            asm volatile("vle64.v v1, (%0) " : : "r"(&spM.data[r* spM.row_block_size + data_block_offset]));
            // load the col index. Multiply the col index with 8, because the data is stored in 8 bytes 
            asm volatile("vle64.v v2, (%0)" : : "r"(&spM.col[r* spM.row_block_size + data_block_offset]));
            asm volatile("vsll.vx v2, v2, %0 " : : "r"(3)); // multiply the col index with 8
            // gather the values of the vector v_in according the col index
            asm volatile("vluxei64.v v3, (%0), v2" : : "r"(&v_in[col_offset]));  
            // multiply the values with the data
            asm volatile("vfmacc.vv v4, v1, v3");
        }
        data_block_offset += spM.row_block_size * spM.blocks[block_i].num_elementsinrow;
        asm volatile("vse64.v v4, (%0)" : : "r"(&v_out[row_offset]));

    }
    // store the result
#endif

    return v_out;
}

#define MAX(x, y) (((x) > (y)) ? (x) : (y))
#define MIN(x, y) (((x) < (y)) ? (x) : (y))

double *spMv_dia(struct mtx_DIA spM, double *v_in, double *v_out)
{
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;

        struct mtx_DIA_block *data_block = &spM.data_blocks[block_i];
        for (size_t i = 0; i < data_block->num_diagonals; i++)
        {
            const int diagonal_offset = data_block->offsets[i];
            for (size_t j = 0; j < data_block->longest_diagonal; j++)
            {
                const double val = data_block->data[i * data_block->longest_diagonal + j];
                const size_t mtx_col = j + MAX(0, diagonal_offset);
                const size_t mtx_row = j - MIN(diagonal_offset, 0);

                if (val != 0)
                {
                    const size_t source_idx = col_offset + mtx_col; // index in the input vector
                    const size_t target_idx = row_offset + mtx_row; // index in the output vector

                    v_out[target_idx] += val * v_in[source_idx];
                }
            }
        }
    }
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
    case DIA:
        return spMv_dia(*(spM.M.mDIA), v_in, v_out);
    default:
        return v_in;
    }
}

size_t get_flops_spMv(struct mtx_stats stats)
{
    size_t flops = 0;
    switch (stats.format)
    {
    case COO:
        flops = 2 * stats.nonzero_elements;
        break;
    case CSR:
        flops = 2 * stats.nonzero_elements;
        break;
    case ELL:
        flops = 2 * stats.total_elements;
        break;
    case vELL:
        flops = 2 * stats.total_elements;
        break;
    case vCSR:
        flops = 2 * stats.nonzero_elements;
        break;
    default:
        break;
    }
    return flops;
}
