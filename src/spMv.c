#include "spMv.h"
#include <math.h>
#include <stdint.h>

#define MAX(x, y) (((x) > (y)) ? (x) : (y))
#define MIN(x, y) (((x) < (y)) ? (x) : (y))

/*
STEPS for adding new spMv function:
1. Write function in thes file
2. Modify function fp_t *spMv(matrix spM, fp_t *v_in, fp_t *v_out) in this file by adding a new shorthand designation case for the new function
3. Modify get_flops_spMv(struct mtx_stats stats) in this file by adding the new shorthand designation case and computing FLOPS approprietly
4. Modify E_SPMV_FORMAT in mtx_sparse.h, by adding the new shorthand designation into a suitable place
5. Modify str_spmv_format[] in mtx_sparse.c, by adding the string of the new shorthand designation into the same place as it is in E_SPMV_FORMAT!
6. Modify arg parser in main.c to accept the new format. Do not forget to modify suitable group selections e.g. VECTOR to include the new function.
7. Modify the loop for (int f = COO; f < ALL; f++) in main.c by adding a new case for the new spMv function.
*/

fp_t *spMv_coo(struct mtx_COO spM, fp_t *restrict v_in, fp_t *restrict v_out)
{
    // for (size_t i = 0; i < spM.num_nonzeros; i++)
    //     v_out[spM.row[i]] += spM.data[i] * v_in[spM.col[i]];
    // return v_out;
    const fp_t *restrict data_ptr = spM.data;
    const index_t *restrict col_ptr = spM.col;
    const index_t *restrict row_ptr = spM.row;
    const size_t row_block_size = spM.row_block_size;
    const size_t col_block_size = spM.col_block_size;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        const size_t row_offset = spM.blocks[block_i].block_index_row * row_block_size;
        const size_t col_offset = spM.blocks[block_i].block_index_col * col_block_size;
        const size_t offset = spM.blocks[block_i].block_offset;
        const size_t num_nonzeros = spM.blocks[block_i].num_nonzeros;
        for (size_t i = 0; i < num_nonzeros; i++)
        {
            const size_t element_index = offset + i;
            v_out[row_ptr[element_index] + row_offset] +=
                data_ptr[element_index] * v_in[col_ptr[element_index] + col_offset];
        }
    }
    return v_out;
}

fp_t *spMv_csr(struct mtx_CSR spM, fp_t *restrict v_in, fp_t *restrict v_out)
{
    // for (size_t i = 0; i < spM.num_rows; i++)
    //     for (size_t j = spM.rowptr[i]; j < spM.rowptr[i + 1]; j++)
    //         v_out[i] += spM.data[j] * v_in[spM.col[j]];
    size_t ri = 0;
    const fp_t *restrict data_ptr = spM.data;
    const index_t *restrict col_ptr = spM.col;
    const size_t *restrict rowptr = spM.rowptr;
    const size_t row_block_size = spM.row_block_size;
    const size_t col_block_size = spM.col_block_size;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        const size_t row_offset = spM.blocks[block_i].block_index_row * row_block_size;
        const size_t col_offset = spM.blocks[block_i].block_index_col * col_block_size;
        const size_t offset = spM.blocks[block_i].block_offset; 
        size_t block_row = 0;
        const size_t num_nonzeros = spM.blocks[block_i].num_nonzeros;
        while (rowptr[ri] < num_nonzeros)
        {
            const size_t r = block_row + row_offset;
            for (size_t i = rowptr[ri]; i < rowptr[ri + 1]; i++)
            {
                const size_t element_index = offset + i;
                v_out[r] += data_ptr[element_index] * v_in[col_ptr[element_index] + col_offset];
            }
            ri++;
            block_row++;
        }
        ri++;
    }
    return v_out;
}

fp_t *spMv_ecsr(struct mtx_ECSR spM, fp_t *restrict v_in, fp_t *restrict v_out)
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

fp_t *spMv_ell(struct mtx_ELL spM, fp_t *restrict v_in, fp_t *restrict v_out)
{
    // for (size_t i = 0; i < spM.num_rows; i++)
    //     for (size_t j = 0; j < spM.num_elementsinrow; j++)
    //         v_out[i] += spM.data[j * spM.num_rows + i] * v_in[spM.col[j * spM.num_rows + i]];
    // print the data field in spm
    const fp_t *restrict data_ptr = spM.data;
    const index_t *restrict col_ptr = spM.col;
    const size_t row_block_size = spM.row_block_size; 
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        const size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        const size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        const size_t offset = spM.blocks[block_i].block_offset;
        const size_t valid_rows = MIN(row_block_size, spM.num_rows - row_offset);
        const size_t ncols = spM.blocks[block_i].num_elementsinrow;
        // row-major order multiplication
        // for (size_t r = 0; r < spM.row_block_size; r++)
        // {
        //     for (size_t i = 0; i < spM.blocks[block_i].num_elementsinrow; i++)
        //     {
        //         size_t element_index = r * spM.blocks[block_i].num_elementsinrow + spM.blocks[block_i].block_offset +
        //         i; v_out[row_offset + r] += spM.data[element_index] * v_in[spM.col[element_index] + col_offset];
        //     }
        // }
        for (size_t i = 0; i < ncols; i++)
        {
            const size_t tmp = offset + i * row_block_size;
            for (size_t r = 0; r < valid_rows; r++)
            {
                //if(row_offset + r >=spM.num_rows) break;
                const size_t element_index =  tmp + r;
                v_out[row_offset + r] += data_ptr[element_index] * v_in[col_ptr[element_index] + col_offset];
            }
        }
    }

    return v_out;
}

// Todo: implement the lmul version of the vcsr
fp_t *spMv_vcsr_mgather(__attribute__((unused)) struct mtx_CSR spM, __attribute__((unused)) fp_t *restrict v_in, fp_t *restrict v_out)
{

#if rvv==1
    int avlen, req_vlen, max_vlen, lmul;
    size_t i, ri = 0, block_row = 0, data_block_offset = 0;
    index_t begin_vec, end_vec;
    fp_t temp;
    const size_t row_block_size = spM.row_block_size;
    const size_t col_block_size = spM.col_block_size;
    const size_t *restrict rowptr = spM.rowptr;
    // get maximum number of elements in the vector
    req_vlen = -1;
    asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(max_vlen) : "r"(req_vlen));
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;

    lmul = req_vlen / max_vlen;
    if (lmul <= 1)
    {
        asm volatile("vsetvli %0, %1, "vtype" , m1 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 2)
    {
        asm volatile("vsetvli %0, %1, "vtype" , m2 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 4)
    {
        asm volatile("vsetvli %0, %1, "vtype" , m4 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else
    {
        printf("Unsupported LMUL value: %d\n", lmul);
        return v_out; // return the output vector without any changes
    }
    const uint32_t vlen = avlen;
    uint32_t occupy_vec = 0, traverse = 0;
    // initialize the v31 as index array
    //asm volatile("vfmv.v.f v20, %0" :: "f"(zero));
    asm volatile("vid.v v28");
    asm volatile("vxor.vv v20, v20, v20"); // set v20 to zero
    // comment: it breaks on last block, this is something with gather operation
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {

        // ROW and COL offset
        const size_t col_offset = spM.blocks[block_i].block_index_col * col_block_size;
        const size_t row_offset = spM.blocks[block_i].block_index_row * row_block_size;
        const size_t num_nonzeros = spM.blocks[block_i].num_nonzeros;
        temp = 0.0;
        traverse = 0;
        block_row = 0;
        int diff = 0;
	    const fp_t *restrict base_data = &spM.data[data_block_offset];
        const index_t *restrict base_col = &spM.col[data_block_offset];
	    for (i = 0; i < num_nonzeros; i = i + vlen)
        {
            diff =  num_nonzeros - i;
            asm volatile("vmslt.vx v0, v28, %0" : : "r"(diff));
	        const fp_t *data_ptr = base_data + i;
            const index_t *col_ptr = base_col + i;
            asm volatile(" "vload" v4, (%0), v0.t" : : "r"(data_ptr));
            asm volatile(" "vload" v8, (%0), v0.t" : : "r"(col_ptr));
            asm volatile("vsll.vx v8, v8, %0 " : : "r"(shift)); // multiply the col index with 8
            asm volatile(" "vlind" v12, (%0), v8, v0.t" : : "r"(&v_in[col_offset]));
            asm volatile("vfmul.vv v12, v12, v4");

            // predicated reduction
            while (occupy_vec < vlen && (traverse * vlen + occupy_vec) < num_nonzeros)
            {
                begin_vec = rowptr[ri + 1] - vlen * traverse;
                end_vec = (rowptr[ri] > vlen * traverse) ? (rowptr[ri] - vlen * traverse) : 0;

                asm volatile("vmslt.vx v4, v28, %0" : : "r"(begin_vec));
                asm volatile("vmslt.vx v8, v28, %0" : : "r"(end_vec));
                asm volatile("vxor.vv v0, v4, v8");
                asm volatile("vfredsum.vs v4, v12, v20, v0.t");
                asm volatile("vfmv.f.s %0, v4" : "=f"(temp));

                v_out[block_row + row_offset] += temp;
                occupy_vec += (begin_vec - end_vec);

                if (occupy_vec <= vlen)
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
        data_block_offset += num_nonzeros;
    }
    /*
    // unroll last block
    // ROW and COL offset
    col_offset = spM.blocks[spM.num_blocks - 1].block_index_col * col_block_size;
    row_offset = spM.blocks[spM.num_blocks - 1].block_index_row * row_block_size;
    // load the vector
    temp = 0.0;
    traverse = 0;
    block_row = 0;
    
    for (i = 0; i < (spM.blocks[spM.num_blocks - 1].num_nonzeros / vlen) * vlen; i = i + vlen)
    {
        // // load the values of the matrix

        asm volatile(" "vload" v4, (%0)" : : "r"(&spM.data[i + data_block_offset]));
        asm volatile(" "vload" v8, (%0)" : : "r"(&spM.col[i + data_block_offset]));
        asm volatile("vsll.vx v8, v8, %0 " : : "r"(shift)); // multiply the col index with 8
        asm volatile(" "vlind" v12, (%0), v8" : : "r"(&v_in[col_offset]));
        asm volatile("vfmul.vv v12, v12, v4");

        // predicated reduction
        while (occupy_vec < vlen && (traverse * vlen + occupy_vec) < spM.blocks[spM.num_blocks - 1].num_nonzeros / vlen)
        {
            begin_vec = rowptr[ri + 1] - avlen * traverse;
            end_vec = (rowptr[ri] > avlen * traverse)  ? (rowptr[ri] - avlen * traverse) : 0;

            asm volatile("vmslt.vx v4, v28, %0" : : "r"(begin_vec));
            asm volatile("vmslt.vx v8, v28, %0" : : "r"(end_vec));
            asm volatile("vxor.vv v0, v4, v8");
            asm volatile("vfredsum.vs v4, v12, v20, v0.t");
            asm volatile("vfmv.f.s %0, v4" : "=f"(temp));

            v_out[block_row + row_offset] += temp;
            occupy_vec += (begin_vec - end_vec);

            if (occupy_vec <= vlen)
            {
                block_row++;
                ri++;
            }
        }
        traverse++;
        temp = occupy_vec;
        occupy_vec = 0;
    }

    if (temp > avlen)
    {
        v_out[block_row + row_offset ] = 0.0; // reset th output vector

    }
    occupy_vec = 0;
    // calculate the last elements using the remaining non-zero elements
    while (rowptr[ri] < spM.blocks[spM.num_blocks - 1].num_nonzeros)
    {   

        size_t r = block_row + row_offset;
        for (size_t i = rowptr[ri]; i < rowptr[ri + 1]; i++)
        {   
            size_t element_index = spM.blocks[spM.num_blocks - 1].block_offset + i;
            v_out[r] += spM.data[element_index] * v_in[spM.col[element_index] + col_offset];
        }
        ri++;
        block_row++;

    }
    ri++;
    */
#endif
    
    return v_out;
}



fp_t *spMv_vcsr_vgather(__attribute__((unused)) struct mtx_CSR spM, __attribute__((unused)) fp_t *restrict v_in, fp_t *restrict v_out)
{

#if rvv==1
    int  avlen=0, req_vlen, max_vlen, lmul;
    size_t ri = 0, block_row = 0, data_block_offset = 0;
    uint32_t begin_vec = 0, end_vec = 0;
    fp_t temp=0.0;
    // get maximum number of elements in the vector
    req_vlen = -1;
    const size_t row_block_size = spM.row_block_size;
    const size_t col_block_size = spM.col_block_size;
    const size_t *restrict rowptr = spM.rowptr;
    asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(max_vlen) : "r"(req_vlen));
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;

    lmul = req_vlen / max_vlen;
    if (lmul <= 1)
    {
        asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask"" : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 2)
    {
        asm volatile("vsetvli %0, %1, "vtype", m2 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 4)
    {
        asm volatile("vsetvli %0, %1, "vtype", m4 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else
    {
        printf("Unsupported LMUL value: %d\n", lmul);
        return v_out; // return the output vector without any changes
    }
    const uint32_t vlen = avlen;
    uint32_t occupy_vec = 0, traverse = 0;
    // initialize the v31 as index array
    asm volatile("vxor.vv v24, v24, v24"); // set v24 to zero
    asm volatile("vid.v v28");

    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {

        // ROW and COL offset
        const size_t col_offset = spM.blocks[block_i].block_index_col * col_block_size;
        const size_t row_offset = spM.blocks[block_i].block_index_row * row_block_size;
        // load the vector
        asm volatile(" "vload" v4, (%0)" : : "r"(&v_in[col_offset]));

        temp = 0.0;
        traverse = 0;
        block_row = 0;
        
        const fp_t *restrict base_data = &spM.data[data_block_offset];
        const index_t *restrict base_col = &spM.col[data_block_offset];
        const size_t num_nonzeros = spM.blocks[block_i].num_nonzeros;
        for (size_t i = 0; i < num_nonzeros; i = i + vlen)
        {

            const fp_t *data_ptr = base_data + i;
            const index_t *col_ptr = base_col + i;
            // // load the values of the matrix
            asm volatile(" "vload" v8, (%0)" : : "r"(data_ptr));
            // move v2 to v4
            asm volatile(" "vload" v12, (%0)" : : "r"(col_ptr));
            // gather the values of the vector v_in according the col index
            asm volatile("vrgather.vv v16, v4, v12");
            // multiply the values with the data
            asm volatile("vfmul.vv v16, v8, v16");
            // predicated reduction
            while (occupy_vec < vlen && (traverse * vlen + occupy_vec) < num_nonzeros)
            {
                begin_vec = rowptr[ri + 1] - vlen * traverse;
                //possible bug regarding types???
                end_vec = (rowptr[ri] > vlen * traverse) ? (rowptr[ri] - vlen * traverse) : 0;
                asm volatile("vmslt.vx v8, v28, %0" : : "r"(begin_vec));
                asm volatile("vmslt.vx v12, v28, %0" : : "r"(end_vec));
                asm volatile("vxor.vv v0, v8, v12");
                asm volatile("vfredsum.vs v20, v16, v24, v0.t");
                asm volatile("vfmv.f.s %0, v20" : "=f"(temp));
                
                v_out[block_row + row_offset] += temp;
                occupy_vec += (begin_vec - end_vec);
                if (occupy_vec <= vlen)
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

        data_block_offset += num_nonzeros;
    }
#endif

    return v_out;
}

fp_t *spMv_vell_vgather(__attribute__((unused)) struct mtx_ELL spM, __attribute__((unused)) fp_t *restrict v_in, fp_t *restrict v_out)
{

#if rvv==1
    // set the vector length; It is equal to the row block size of the matrix
    int req_vlen, avlen, lmul, max_vlen;
    size_t r = 0, diff;

    // get maximum number of elements in the vector
    req_vlen = -1;
    // Example with macro:
    asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(max_vlen) : "r"(req_vlen));
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    const size_t block_rows = spM.row_block_size;
    const size_t block_cols = spM.col_block_size;
    lmul = req_vlen / max_vlen; 
    if (lmul <= 1)
    {
        asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 2)
    {
        asm volatile("vsetvli %0, %1, "vtype", m2 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 4)
    {
        asm volatile("vsetvli %0, %1, "vtype", m4 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else
    {
        printf("Unsupported LMUL value: %d\n", lmul);
        return v_out; // return the output vector without any changes
    }
    size_t data_block_offset = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {

        const size_t col_offset = spM.blocks[block_i].block_index_col * block_rows;
        const size_t row_offset = spM.blocks[block_i].block_index_row * block_cols;
        const size_t ncols = spM.blocks[block_i].num_elementsinrow;

        if ((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i - 1].block_index_row))
        {
            asm volatile(" "vload"  v12, (%0)" : : "r"(&v_out[row_offset]));
        }

        if ((block_i == 0) || (spM.blocks[block_i].block_index_col != spM.blocks[block_i - 1].block_index_col))
        {
            asm volatile(" "vload"  v8, (%0)" : : "r"(&v_in[col_offset]));
        }
        const fp_t *restrict base_data = &spM.data[data_block_offset];
        const index_t *restrict base_col = &spM.col[data_block_offset];
        
        for (r = 0; r < ncols; r++)
        {
            const fp_t *data_ptr = base_data + r * block_rows;
            const index_t *col_ptr = base_col + r * block_rows;

            // load the data
            asm volatile(" "vload"  v0, (%0) " : : "r"(data_ptr));
            // load the col index.
            asm volatile(" "vload"  v4, (%0)" : : "r"(col_ptr));
            // load the v_in
            asm volatile("vrgather.vv v16, v8, v4");
            // multiply the values with the data
            asm volatile("vfmacc.vv v12, v0, v16");
        }
        data_block_offset += block_rows * ncols;
        if ((block_i == spM.num_blocks - 1) ||
            (spM.blocks[block_i].block_index_row != spM.blocks[block_i + 1].block_index_row))
        {   
            diff = (row_offset + block_rows) > spM.num_rows ? spM.num_rows - row_offset : block_rows;
            asm volatile("vmslt.vx v0, v28, %0" : : "r"(diff));
            asm volatile(" "vstore" v12, (%0), v0.t" : : "r"(&v_out[row_offset]));
        }
    }
    // store the result
#endif

    return v_out;
}

fp_t *spMv_vell_vgather_roofline(__attribute__((unused)) struct mtx_ELL spM, __attribute__((unused)) fp_t *restrict v_in, fp_t *restrict v_out)
{

#if rvv==1
    // set the vector length; It is equal to the row block size of the matrix
    int req_vlen, avlen, lmul, max_vlen;
    size_t r = 0, diff;

    // get maximum number of elements in the vector
    req_vlen = -1;
    // Example with macro:
    asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(max_vlen) : "r"(req_vlen));
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    const size_t block_rows = spM.row_block_size;
    const size_t block_cols = spM.col_block_size;
    lmul = req_vlen / max_vlen; 
    if (lmul <= 1)
    {
        asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 2)
    {
        asm volatile("vsetvli %0, %1, "vtype", m2 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 4)
    {
        asm volatile("vsetvli %0, %1, "vtype", m4 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else
    {
        printf("Unsupported LMUL value: %d\n", lmul);
        return v_out; // return the output vector without any changes
    }
    size_t data_block_offset = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {

        const size_t col_offset = spM.blocks[block_i].block_index_col * block_rows;
        const size_t row_offset = spM.blocks[block_i].block_index_row * block_cols;
        const size_t ncols = spM.blocks[block_i].num_elementsinrow;

        if ((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i - 1].block_index_row))
        {
            asm volatile(" "vload"  v12, (%0)" : : "r"(&v_out[row_offset]));
        }

        if ((block_i == 0) || (spM.blocks[block_i].block_index_col != spM.blocks[block_i - 1].block_index_col))
        {
            asm volatile(" "vload"  v8, (%0)" : : "r"(&v_in[col_offset]));
        }
        const fp_t *restrict base_data = &spM.data[data_block_offset];
        const index_t *restrict base_col = &spM.col[data_block_offset];
        asm volatile("vid.v v28"); // initialize the v28 as index array
        for (r = 0; r < ncols; r++)
        {
            const fp_t *data_ptr = base_data + r * block_rows;
            const index_t *col_ptr = base_col + r * block_rows;

            // load the data
			// ROOFLINE 4 naj bo vektor zaporednih indeksov 0,1,2,3....
            asm volatile(" "vload"  v0, (%0) " : : "r"(data_ptr));
            // load the col index.
            asm volatile(" "vload"  v4, (%0)" : : "r"(col_ptr));
            // load the v_in
            asm volatile("vrgather.vv v16, v8, v28");
            // multiply the values with the data
            asm volatile("vfmacc.vv v12, v0, v16");
        }
        data_block_offset += block_rows * ncols;
        if ((block_i == spM.num_blocks - 1) ||
            (spM.blocks[block_i].block_index_row != spM.blocks[block_i + 1].block_index_row))
        {   
            diff = (row_offset + block_rows) > spM.num_rows ? spM.num_rows - row_offset : block_rows;
            asm volatile("vmslt.vx v0, v28, %0" : : "r"(diff));
            asm volatile(" "vstore" v12, (%0), v0.t" : : "r"(&v_out[row_offset]));
        }
    }
    // store the result
#endif

    return v_out;
}

// v1_lmul version: relies on gather instruction and loads/saves the output when we enter a new row block. Employs also
fp_t *spMv_vell_mgather(__attribute__((unused)) struct mtx_ELL spM, __attribute__((unused)) fp_t *restrict v_in, fp_t *restrict v_out)
{
#if rvv==1
    int req_vlen, avlen, lmul, max_vlen;
    size_t r = 0, diff;

    // gssssst maximum number of elements in the vector
    req_vlen = -1;

    // Example with macro:
    asm volatile("vsetvli %0, %1, " vtype ", m1 "tail_mask" "  : "=r"(max_vlen) : "r"(req_vlen));
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;
    const size_t block_rows = spM.row_block_size;
    const size_t block_cols = spM.col_block_size;
    lmul = req_vlen / max_vlen; // assuming the row block size is a multiple of 64. Todo: automaticlaly detect the
                                // maximum of elements in the vector
    if (lmul <= 1)
    {
        asm volatile("vsetvli %0, %1, " vtype ", m1 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 2)
    {
        asm volatile("vsetvli %0, %1, " vtype ", m2 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 4)
    {
        asm volatile("vsetvli %0, %1, " vtype ", m4 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else
    {
        printf("Unsupported LMUL value: %d\n", lmul);
        return v_out; // return the output vector without any changes
    }   

    asm volatile("vid.v v28"); // initialize the v28 as index array
    size_t data_block_offset = 0;
    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {

        size_t col_offset = spM.blocks[block_i].block_index_col * block_cols;
        size_t row_offset = spM.blocks[block_i].block_index_row * block_rows;
        const size_t ncols= spM.blocks[block_i].num_elementsinrow;

        if ((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i - 1].block_index_row))
        {
            asm volatile(" "vload" v12, (%0)" : : "r"(&v_out[row_offset]));
        }
        const fp_t *restrict base_data = &spM.data[data_block_offset];
        const index_t *restrict base_col = &spM.col[data_block_offset];
        for (r = 0; r < ncols; r++)
        {
            const fp_t *data_ptr = base_data + r * block_rows;
            const index_t *col_ptr = base_col + r * block_rows;
            // load the data
            asm volatile(" "vload" v0, (%0) " : : "r"(data_ptr));
            // load the col index. Multiply the col index with 8, because the data is stored in 8 bytes
            asm volatile(" "vload" v4, (%0)" : : "r"(col_ptr));
            asm volatile("vsll.vx v4, v4, %0 " : : "r"(shift)); // multiply the col index with 8
            // gather the values of the vector v_in according the col index
            asm volatile(" "vlind" v8, (%0), v4" : : "r"(&v_in[col_offset]));
            // multiply the values with the data
            asm volatile("vfmacc.vv v12, v0, v8");
        }
        data_block_offset += block_rows * ncols;
        if ((block_i == spM.num_blocks - 1) ||
            (spM.blocks[block_i].block_index_row != spM.blocks[block_i + 1].block_index_row))
        {
            diff = (row_offset + block_rows) > spM.num_rows ? spM.num_rows - row_offset : block_rows;
            asm volatile("vmslt.vx v0, v28, %0" : : "r"(diff));
            asm volatile(" "vstore" v12, (%0), v0.t" : : "r"(&v_out[row_offset]));
        }
    }
    // store the result
#endif

    return v_out;
}


fp_t *spMv_dia(struct mtx_DIA spM, fp_t *restrict v_in, fp_t *restrict v_out)
{

    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        const size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;
        const size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;

        struct mtx_DIA_block *data_block = &spM.data_blocks[block_i];
        const size_t stride = data_block->longest_diagonal;
        const fp_t *restrict data_ptr = data_block->data;
        const size_t num_diagonals=data_block->num_diagonals;
        for (size_t i = 0; i < num_diagonals; i++)
        {
            const int offset = data_block->offsets[i];
            const int offset_a = abs(offset);
            const int offset_pos = offset>0?offset:0;//MAX(0, offset);
            const int offset_neg = offset<0?-offset:0;//-MIN(0, offset);
            for (size_t j = 0; j < stride - offset_a; j++)
            {
                const fp_t val = data_ptr[i * stride + j];
                //if (val == 0) continue;
                const size_t source_idx = col_offset + j + offset_pos; // index in the input vector
                const size_t target_idx = row_offset + j + offset_neg; // index in the output vector
                v_out[target_idx] += val * v_in[source_idx];
            }
        }
    }
    return v_out;
}

fp_t *spMv_vdia_vgather(__attribute__((unused)) struct mtx_DIA spM, __attribute__((unused)) fp_t *restrict v_in, fp_t *restrict v_out)
{
#if rvv==1
    int req_vlen, avlen, lmul, max_vlen, slideup_offset;

    // get maximum number of elements in the vector
    req_vlen = -1;
    asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(max_vlen) : "r"(req_vlen));
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;

    lmul = req_vlen / max_vlen; // assuming the row block size is a multiple of 64. Todo: automaticlaly detect the
                                // maximum of elements in the vector
    if (lmul <= 1)
    {
        asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 2)
    {
        asm volatile("vsetvli %0, %1, "vtype", m2 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 4)
    {
        asm volatile("vsetvli %0, %1, "vtype", m4 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else
    {
        printf("Unsupported LMUL value: %d\n", lmul);
        return v_out; // return the output vector without any changes
    }
    asm volatile("vxor.vv v4, v4, v4"); // set v4 to zero
    asm volatile("vid.v v28");



    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        const size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        const size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;

        struct mtx_DIA_block *data_block = &spM.data_blocks[block_i];
        
        const size_t stride = data_block->longest_diagonal;
        const fp_t *restrict data_ptr = data_block->data;

        // load the result vector
        if ((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i - 1].block_index_row))
        {
            asm volatile(" "vload" v12, (%0)" : : "r"(&v_out[row_offset]));
        }

        // load the input vector
        if ((block_i == 0) || (spM.blocks[block_i].block_index_col != spM.blocks[block_i - 1].block_index_col))
        {
            asm volatile(" "vload" v8, (%0)" : : "r"(&v_in[col_offset]));
        }
        // lower part of the diagonal
        asm volatile("vxor.vv v4, v4, v4");

        for (size_t i = 0; i < data_block->num_diagonals; i++)
        {   
            const int offset = data_block->offsets[i];
            asm volatile(" "vload" v16, (%0) " : : "r"(&data_ptr[i * stride]));
            if (offset < 0)
            {
                // load the diagonal data
                // multiply the diagonal data with the input vector
                asm volatile("vfmul.vv v16, v16, v8");
                slideup_offset = -offset; // make the offset negative for vslideup
                asm volatile("vslideup.vx v4, v16, %0" : : "r"(slideup_offset));
                asm volatile("vfadd.vv v12, v12, v4");
            }
            else
            {
                // load the diagonal data
                // multiply the diagonal data with the input vector
                // slidedown the data according to the diagonal offset
                asm volatile("vmslt.vx v0, v28, %0" : : "r"(stride-offset));
                asm volatile("vslidedown.vx v4, v8, %0" : : "r"(offset));
                asm volatile("vfmacc.vv v12, v16, v4, v0.t");
            }
        }

        // store the result vector
        if ((block_i == spM.num_blocks - 1) ||
            (spM.blocks[block_i].block_index_row != spM.blocks[block_i + 1].block_index_row))
        {
            asm volatile(" "vstore" v12, (%0)" : : "r"(&v_out[row_offset]));
        }
    }
#endif
    return v_out;
}

fp_t *spMv_vdia_vgather_roofline(__attribute__((unused)) struct mtx_DIA spM, __attribute__((unused)) fp_t *v_in, fp_t *v_out)
{
#if rvv==1
    int req_vlen, avlen, lmul, max_vlen, slideup_offset;

    // get maximum number of elements in the vector
    req_vlen = -1;
    asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(max_vlen) : "r"(req_vlen));
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;

    lmul = req_vlen / max_vlen; // assuming the row block size is a multiple of 64. Todo: automaticlaly detect the
                                // maximum of elements in the vector
    if (lmul <= 1)
    {
        asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 2)
    {
        asm volatile("vsetvli %0, %1, "vtype", m2 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 4)
    {
        asm volatile("vsetvli %0, %1, "vtype", m4 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else
    {
        printf("Unsupported LMUL value: %d\n", lmul);
        return v_out; // return the output vector without any changes
    }
    asm volatile("vxor.vv v4, v4, v4"); // set v4 to zero
    asm volatile("vid.v v28");



    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;

        struct mtx_DIA_block *data_block = &spM.data_blocks[block_i];
        
        const size_t stride = data_block->longest_diagonal;
        const fp_t *restrict data_ptr = data_block->data;

        // load the result vector
        if ((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i - 1].block_index_row))
        {
            asm volatile(" "vload" v12, (%0)" : : "r"(&v_out[row_offset]));
        }

        // load the input vector
        if ((block_i == 0) || (spM.blocks[block_i].block_index_col != spM.blocks[block_i - 1].block_index_col))
        {
            asm volatile(" "vload" v8, (%0)" : : "r"(&v_in[col_offset]));
        }
        // lower part of the diagonal
        asm volatile("vxor.vv v4, v4, v4");
		// Offset naj bo 0 slideup in slide down naj se vedno zgodi
        for (size_t i = 0; i < data_block->num_diagonals; i++)
        {   
            const int offset = 0;
            asm volatile(" "vload" v16, (%0) " : : "r"(&data_ptr[i * stride]));
            if (offset < 0)
            {
                // load the diagonal data
                // multiply the diagonal data with the input vector
                asm volatile("vfmul.vv v16, v16, v8");
                slideup_offset = -offset; // make the offset negative for vslideup
                asm volatile("vslideup.vx v4, v16, %0" : : "r"(slideup_offset));
                asm volatile("vfadd.vv v12, v12, v16");
            }
            else
            {
                // load the diagonal data
                // multiply the diagonal data with the input vector
                // slidedown the data according to the diagonal offset
                asm volatile("vmslt.vx v0, v28, %0" : : "r"(stride-offset));
                asm volatile("vslidedown.vx v4, v8, %0" : : "r"(offset));
                asm volatile("vfmacc.vv v12, v16, v4, v0.t");
            }
        }

        // store the result vector
        if ((block_i == spM.num_blocks - 1) ||
            (spM.blocks[block_i].block_index_row != spM.blocks[block_i + 1].block_index_row))
        {
            asm volatile(" "vstore" v12, (%0)" : : "r"(&v_out[row_offset]));
        }
    }
#endif
    return v_out;
}

fp_t *spMv_vdia_mgather(__attribute__((unused)) struct mtx_DIA spM, __attribute__((unused)) fp_t *restrict v_in, fp_t *restrict v_out)
{
#if rvv==1
    int req_vlen, avlen, lmul, max_vlen, slideup_offset;

    // get maximum number of elements in the vector
    req_vlen = -1;
    asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(max_vlen) : "r"(req_vlen));
    // set the vector length; It is equal to the row block size of the matrix
    req_vlen = spM.row_block_size;

    lmul = req_vlen / max_vlen; // assuming the row block size is a multiple of 64. Todo: automaticlaly detect the
                                // maximum of elements in the vector
    if (lmul <= 1)
    {
        asm volatile("vsetvli %0, %1, "vtype", m1 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 2)
    {
        asm volatile("vsetvli %0, %1, "vtype", m2 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else if (lmul == 4)
    {
        asm volatile("vsetvli %0, %1, "vtype", m4 "tail_mask" " : "=r"(avlen) : "r"(req_vlen));
    }
    else
    {
        printf("Unsupported LMUL value: %d\n", lmul);
        return v_out; // return the output vector without any changes
    }

    asm volatile("vid.v v28");
    asm volatile("vxor.vv v4, v4, v4"); // set v4 to zero


    for (size_t block_i = 0; block_i < spM.num_blocks; block_i++)
    {
        size_t col_offset = spM.blocks[block_i].block_index_col * spM.col_block_size;
        size_t row_offset = spM.blocks[block_i].block_index_row * spM.row_block_size;

        struct mtx_DIA_block *data_block = &spM.data_blocks[block_i];
        const size_t stride = data_block->longest_diagonal;
        const fp_t *restrict data_ptr = data_block->data;

        // load the result vector
        if ((block_i == 0) || (spM.blocks[block_i].block_index_row != spM.blocks[block_i - 1].block_index_row))
        {
            asm volatile(" "vload" v12, (%0)" : : "r"(&v_out[row_offset]));
        }

        asm volatile(" "vload" v8, (%0)" : : "r"(&v_in[col_offset]));

        // lower part of the diagonal
        for (size_t i = 0; i < data_block->num_diagonals; i++)
        {   
            const int offset = data_block->offsets[i];
            asm volatile(" "vload" v16, (%0) " : : "r"(&data_ptr[i * stride]));

            if (offset < 0)
            {
                // load the diagonal data
                // multiply the diagonal data with the input vector
                asm volatile("vfmul.vv v16, v16, v8");
                slideup_offset = -offset; // make the offset negative for vslideup
                asm volatile("vslideup.vx v4, v16, %0" : : "r"(slideup_offset));
                asm volatile("vfadd.vv v12, v12, v4");
            }
            else
            {
                // load the diagonal data
                asm volatile("vmslt.vx v0, v28, %0" : : "r"(stride-offset));
                asm volatile("vslidedown.vx v4, v28, %0" : : "r"(offset));
                asm volatile("vsll.vx v4, v4, %0 " : : "r"(shift)); // multiply the col index with 8
                asm volatile(" "vlind" v8, (%0), v4, v0.t" : : "r"(&v_in[col_offset]));
                asm volatile("vfmacc.vv v12, v16, v8");
            }
        }

        asm volatile("vxor.vv v4, v4, v4");

        // store the result vector
        if ((block_i == spM.num_blocks - 1) ||
            (spM.blocks[block_i].block_index_row != spM.blocks[block_i + 1].block_index_row))
        {
            asm volatile(" "vstore" v12, (%0)" : : "r"(&v_out[row_offset]));
        }
    }
#endif
    return v_out;
}


fp_t *spMv(matrix spM, fp_t *v_in, fp_t *v_out)
{
    switch (spM.format)
    {
    case COO:
        return spMv_coo(*(spM.M.mCOO), v_in, v_out);
    case CSR:
        return spMv_csr(*(spM.M.mCSR), v_in, v_out);
    case ECSR:
        return spMv_ecsr(*(spM.M.mECSR), v_in, v_out);
    case vCSRVG:
        return spMv_vcsr_vgather(*(spM.M.mCSR), v_in, v_out);
    case vCSRMG:
        return spMv_vcsr_mgather(*(spM.M.mCSR), v_in, v_out);
    case ELL:
        return spMv_ell(*(spM.M.mELL), v_in, v_out);
    case vELLVG:
        return spMv_vell_vgather(*(spM.M.mELL), v_in, v_out);
    case vELLMG:
        return spMv_vell_mgather(*(spM.M.mELL), v_in, v_out);
    case vELLRVG:
        return spMv_vell_vgather_roofline(*(spM.M.mELL), v_in, v_out);
    case DIA:
        return spMv_dia(*(spM.M.mDIA), v_in, v_out);
    case vDIAVG:
        return spMv_vdia_vgather(*(spM.M.mDIA), v_in, v_out);
    case vDIARVG:
        return spMv_vdia_vgather_roofline(*(spM.M.mDIA), v_in, v_out);
    case vDIAMG:
        return spMv_vdia_mgather(*(spM.M.mDIA), v_in, v_out);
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
    case DIA:
        flops = 2 * stats.total_elements_wT;
        break;
    case vDIAVG:
        flops = 2 * stats.total_elements;
        break;
    case vDIARVG:
        flops = 2 * stats.total_elements;
        break;
    case vDIAMG:
        flops = 2 * stats.total_elements;
        break;
    case ELL:
        flops = 2 * stats.total_elements;
        break;
    case vELLVG:
        flops = 2 * stats.total_elements;
        break;
    case vELLRVG:
        flops = 2 * stats.total_elements;
        break;
    case vELLMG:
        flops = 2 * stats.total_elements;
        break;
    case vCSRVG:
        flops = 2 * stats.nonzero_elements;
        break;
    case vCSRMG:
        flops = 2 * stats.nonzero_elements;
        break;
    default:
        break;
    }
    return flops;
}
