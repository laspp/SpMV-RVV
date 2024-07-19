#include "mtx_sparse.h"

struct mtx_MM
{
    size_t row;
    size_t col;
    double data;
};

int mtx_COO_compare(const void *a, const void *b)
{
    struct mtx_MM aa = *(struct mtx_MM *)a;
    struct mtx_MM bb = *(struct mtx_MM *)b;

    if (aa.row < bb.row)
        return -1;
    else if (aa.row > bb.row)
        return +1;
    else if (aa.col < bb.col)
        return -1;
    else if (aa.col > bb.col)
        return +1;
    else
        return 0;
}

struct mtx_COO * remove_zero_blocks(struct mtx_COO *mCOO){
    size_t num_blocks = mCOO->num_blocks;
    size_t block_i = 0;
    size_t block_i_last = 0;
    //remove zero blocks
    while(block_i < num_blocks){
        while(block_i<num_blocks && mCOO->blocks[block_i].num_nonzeros == 0){
            block_i++;
        }
        if(block_i < num_blocks){
            mCOO->blocks[block_i_last] = mCOO->blocks[block_i];
            block_i_last++;
            block_i++;
        }
    }
    mCOO->num_blocks = block_i_last;
    mCOO->blocks = (block *)realloc(mCOO->blocks, mCOO->num_blocks*sizeof(block));
    return mCOO;  
}
struct mtx_COO * compute_block_offsets(struct mtx_COO *mCOO){

    size_t offset=0;
    for (size_t i = 0; i < mCOO->num_blocks; i++)
    {
        mCOO->blocks[i].block_offset = offset;
        offset += mCOO->blocks[i].num_nonzeros;
    }
    return mCOO;
}


int mtx_COO_create_from_file(struct mtx_COO *mCOO, size_t row_block_size, size_t col_block_size, FILE *f)
{
    char line[1024];

    // skip comments
    do
    {
        if (fgets(line, 1024, f) == NULL)
            return 1;
    } while (line[0] == '%');
    // get matrix size
    if (sscanf(line, "%zu %zu %zu", &(mCOO->num_rows), &(mCOO->num_cols), &(mCOO->num_nonzeros)) != 3)
        return 1;
    // compute number of blocks (inefficient but works if the matrix is not to big)
    size_t num_blocks_row = 0;
    size_t num_blocks_col = 0;
    if(row_block_size*col_block_size > 0){
        num_blocks_row = (mCOO->num_rows + row_block_size - 1) / (row_block_size);
        num_blocks_col = (mCOO->num_cols + col_block_size - 1) / (col_block_size);
        mCOO->num_blocks = num_blocks_row*num_blocks_col;
        mCOO->row_block_size = row_block_size;
        mCOO->col_block_size = col_block_size;
    } else {
        num_blocks_col=1;
        num_blocks_row=1;
        mCOO->num_blocks=1;
        mCOO->row_block_size = mCOO->num_rows;
        mCOO->col_block_size = mCOO->num_cols;
    }
    // allocate matrix
    struct mtx_MM *mMM = (struct mtx_MM *)malloc(mCOO->num_nonzeros * sizeof(struct mtx_MM));
    mCOO->data = (double *)malloc(mCOO->num_nonzeros * sizeof(double));
    mCOO->col = (size_t *)malloc(mCOO->num_nonzeros * sizeof(size_t));
    mCOO->row = (size_t *)malloc(mCOO->num_nonzeros * sizeof(size_t));
    mCOO->blocks = (block *)calloc(mCOO->num_blocks,sizeof(block));
    // read data
    for (size_t i = 0; i < mCOO->num_nonzeros; i++)
    {
        if(fscanf(f, "%zu %zu %lf\n", &mMM[i].row, &mMM[i].col, &mMM[i].data)){
            mMM[i].row--; /* adjust from 1-based to 0-based row/column */
            mMM[i].col--;
        }
    }
    fclose(f);

    // sort elements
    qsort(mMM, mCOO->num_nonzeros, sizeof(struct mtx_MM), mtx_COO_compare);
    // compute block sizes
    for (size_t i = 0; i < mCOO->num_nonzeros; i++)
    {
        //compute block index
        size_t block_index_row = mMM[i].row / mCOO->row_block_size;
        size_t block_index_col = mMM[i].col / mCOO->col_block_size;
        size_t block_i = block_index_row*num_blocks_col + block_index_col;
        if(mCOO->blocks[block_i].num_nonzeros == 0){
            mCOO->blocks[block_i].block_index_row = block_index_row;
            mCOO->blocks[block_i].block_index_col = block_index_col;
        } 
        mCOO->blocks[block_i].num_nonzeros++;
    }
    mCOO = remove_zero_blocks(mCOO);
    mCOO = compute_block_offsets(mCOO);
    //reorder elements
    for (size_t i = 0; i < mCOO->num_nonzeros; i++)
    {
        //compute block index
        size_t block_index_row = mMM[i].row / mCOO->row_block_size;
        size_t block_index_col = mMM[i].col / mCOO->col_block_size;
        size_t block_i = block_index_row*num_blocks_col + block_index_col;
        size_t element_index= mCOO->blocks[block_i].block_offset;
        mCOO->data[element_index] = mMM[i].data;
        mCOO->row[element_index] = mMM[i].row%mCOO->row_block_size;
        mCOO->col[element_index] = mMM[i].col%mCOO->col_block_size;
        mCOO->blocks[block_i].block_offset++;
    }
    //fix block offsets
    for (size_t block_i = 0; block_i < mCOO->num_blocks; block_i++)
    {
        mCOO->blocks[block_i].block_offset -= mCOO->blocks[block_i].num_nonzeros;
    }
    free(mMM);
    return 0;
}

int mtx_COO_free(struct mtx_COO *mCOO)
{
    free(mCOO->data);
    free(mCOO->col);
    free(mCOO->row);
    free(mCOO->blocks);

    return 0;
}

int mtx_CSR_create_from_mtx_COO(struct mtx_CSR *mCSR, struct mtx_COO *mCOO)
{
    mCSR->num_nonzeros = mCOO->num_nonzeros;
    mCSR->num_rows = mCOO->num_rows;
    mCSR->num_cols = mCOO->num_cols;

    mCSR->data = (double *)malloc(mCSR->num_nonzeros * sizeof(double));
    mCSR->col = (size_t *)malloc(mCSR->num_nonzeros * sizeof(size_t));
    mCSR->rowptr = (size_t *)calloc(mCSR->num_rows + 1, sizeof(size_t));
    mCSR->data[0] = mCOO->data[0];
    mCSR->col[0] = mCOO->col[0];
    mCSR->rowptr[0] = 0;
    mCSR->rowptr[mCSR->num_rows] = mCSR->num_nonzeros;
    for (size_t i = 1; i < mCSR->num_nonzeros; i++)
    {
        mCSR->data[i] = mCOO->data[i];
        mCSR->col[i] = mCOO->col[i];
        if (mCOO->row[i] > mCOO->row[i - 1])
        {
            size_t r = mCOO->row[i];
            while (r > 0 && mCSR->rowptr[r] == 0)
                mCSR->rowptr[r--] = i;
        }
    }

    return 0;
}

int mtx_CSR_free(struct mtx_CSR *mCSR)
{
    free(mCSR->data);
    free(mCSR->col);
    free(mCSR->rowptr);

    return 0;
}

int mtx_ELL_create_from_mtx_CSR(struct mtx_ELL *mELL, struct mtx_CSR *mCSR)
{
    mELL->num_nonzeros = mCSR->num_nonzeros;
    mELL->num_rows = mCSR->num_rows;
    mELL->num_cols = mCSR->num_cols;
    mELL->num_elementsinrow = 0;

    for (size_t i = 0; i < mELL->num_rows; i++)
        if (mELL->num_elementsinrow < mCSR->rowptr[i + 1] - mCSR->rowptr[i])
            mELL->num_elementsinrow = mCSR->rowptr[i + 1] - mCSR->rowptr[i];
    mELL->num_elements = mELL->num_rows * mELL->num_elementsinrow;
    mELL->data = (double *)calloc(mELL->num_elements, sizeof(double));
    mELL->col = (size_t *)calloc(mELL->num_elements, sizeof(size_t));
    for (size_t i = 0; i < mELL->num_rows; i++)
    {
        for (size_t j = mCSR->rowptr[i]; j < mCSR->rowptr[i + 1]; j++)
        {
            size_t ELL_j = (j - mCSR->rowptr[i]) * mELL->num_rows + i;
            mELL->data[ELL_j] = mCSR->data[j];
            mELL->col[ELL_j] = mCSR->col[j];
        }
    }

    return 0;
}

int mtx_ELL_free(struct mtx_ELL *mELL)
{
    free(mELL->col);
    free(mELL->data);

    return 0;
}