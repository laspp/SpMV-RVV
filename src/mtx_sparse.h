#ifdef __cplusplus

extern "C"
{

#endif

#ifndef MTX_SPARSE
#define MTX_SPARSE

#include <stdio.h>
#include <stdio.h>
#include <stdlib.h>

    typedef enum E_SPMV_FORMAT
    {
        COO = 0,
        CSR,
        ECSR,
        ELL,
        vCSR,
        vELL,
        DIA,
        ALL
    } SPMV_FORMAT;

    typedef union u_mtx
    {
        struct mtx_COO *mCOO;
        struct mtx_CSR *mCSR;
        struct mtx_ECSR *mECSR;
        struct mtx_ELL *mELL;
        struct mtx_DIA *mDIA;
    } mtx;

    typedef struct s_matrix
    {
        SPMV_FORMAT format;
        mtx M;
    } matrix;

    typedef struct s_block
    {
        size_t block_offset;
        size_t num_nonzeros;
        size_t block_index_row;
        size_t block_index_col;
        size_t num_elementsinrow;

    } block;

    struct mtx_COO // COOrdinates
    {
        size_t *row;
        size_t *col;
        double *data;
        block *blocks;
        size_t num_blocks;
        size_t row_block_size;
        size_t col_block_size;
        size_t num_rows;
        size_t num_cols;
        size_t num_nonzeros;
    };

    struct mtx_CSR // Compressed Sparse Row
    {
        size_t *rowptr;
        size_t *col;
        double *data;
        block *blocks;
        size_t num_blocks;
        size_t row_block_size;
        size_t col_block_size;
        size_t num_rows;
        size_t num_cols;
        size_t num_nonzeros;
    };

    struct mtx_ELL // ELLiptic (developed by authors of ellipctic package)
    {
        size_t *col;
        double *data;
        block *blocks;
        size_t num_blocks;
        size_t row_block_size;
        size_t col_block_size;
        size_t num_rows;
        size_t num_cols;
        size_t num_nonzeros;
        size_t num_elements;
    };

    struct mtx_ECSR // Extended Sparse Row Vector
    {
        size_t *rowptr;
        size_t *col;
        double *data;
        block *blocks;
        size_t num_blocks;
        size_t row_block_size;
        size_t col_block_size;
        size_t num_rows;
        size_t num_cols;
        size_t num_nonzeros;
        size_t num_elements;
    };

    struct mtx_DIA_block
    {
        size_t longest_diagonal;
        size_t num_diagonals;
        int *offsets;
        double *data;
    };

    struct mtx_DIA
    {
        struct mtx_DIA_block *data_blocks;
        block *blocks;
        size_t num_blocks;
        size_t row_block_size;
        size_t col_block_size;
        size_t num_rows;
        size_t num_cols;
        size_t num_nonzeros;
        size_t num_elements;
    };

    int mtx_COO_create_from_file(struct mtx_COO *mCOO, size_t row_block_size, size_t col_block_size, FILE *f);
    int mtx_COO_free(struct mtx_COO *mCOO);

    int mtx_CSR_create_from_mtx_COO(struct mtx_CSR *mCSR, struct mtx_COO *mCOO);
    int mtx_CSR_free(struct mtx_CSR *mCSR);

    int mtx_ELL_create_from_mtx_CSR(struct mtx_ELL *mELL, struct mtx_CSR *mCSR);
    int mtx_ELL_free(struct mtx_ELL *mELL);

    int mtx_ECSR_create_from_mtx_CSR(struct mtx_ECSR *mECSR, struct mtx_CSR *mCSR);
    int mtx_ECSR_free(struct mtx_ECSR *mECSR);

    int mtx_DIA_create_from_mtx_COO(struct mtx_DIA *mDIA, struct mtx_COO *mCOO);
    int mtx_DIA_free(struct mtx_DIA *mDIA);

    void print_matrix(struct mtx_COO m);
    void print_matrix_csr(struct mtx_CSR m);
    void print_matrix_ell(struct mtx_ELL m);

#endif

#ifdef __cplusplus
}

#endif
