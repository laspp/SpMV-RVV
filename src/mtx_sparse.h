#ifdef __cplusplus

extern "C"
{

#endif

#ifndef MTX_SPARSE
#define MTX_SPARSE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include "fp_type.h"
#include "uthash.h"

typedef enum E_SPMV_FORMAT
    {
        COO = 0,
        CSR,
        ECSR,
        vCSRVG,
        vCSRMG,
        ELL,
        vELLVG,
        vELLRVG,
        vELLMG,
        DIA,
        vDIAVG,
        vDIARVG,
        vDIAMG,
        ALL
    } SPMV_FORMAT;

#define STRFORMAT(format) #format

    extern const char *str_spmv_format[];
    typedef union u_mtx {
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

    typedef struct {
    size_t block_index_row;
    size_t block_index_col;
    } block_key_t;

    typedef struct {
    block_key_t block_index;
    size_t num_nonzeros;
    UT_hash_handle hh;
    
    } block_hash;

    typedef struct {
    block_key_t block_index;
    size_t block_id;
    UT_hash_handle hh;
    } block_index_map;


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
        index_t *row;
        index_t *col;
        fp_t *data;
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
        index_t *col;
        fp_t *data;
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
        index_t *col;
        index_t *colR;
        fp_t *data;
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
        index_t *col;
        fp_t *data;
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
        fp_t *data;
    };

    struct mtx_DIA
    {
        struct mtx_DIA_block *data_blocks;
        block *blocks;
        fp_t * global_data;
        size_t num_blocks;
        size_t row_block_size;
        size_t col_block_size;
        size_t num_rows;
        size_t num_cols;
        size_t num_nonzeros;
        size_t num_elements;
    };

    struct mtx_stats
    {
        SPMV_FORMAT format;
        size_t rows;
        size_t cols;
        size_t blocks;
        size_t nonzero_elements;
        size_t total_elements;
        size_t total_elements_wT;
        size_t memory_footprint;
        size_t flops;
        unsigned int iterations;
        unsigned long cycles;
        double time;
        fp_t result;
    };

    struct mtx_stats mtx_COO_create_from_file(struct mtx_COO *mCOO, size_t row_block_size, size_t col_block_size,
                                              FILE *f);
    struct mtx_stats mtx_COO_load(struct mtx_COO *mCOO, FILE *f);
    int mtx_COO_dump(struct mtx_COO *mCOO, FILE *f);
    int mtx_COO_free(struct mtx_COO *mCOO);

    struct mtx_stats mtx_CSR_create_from_mtx_COO(struct mtx_CSR *mCSR, struct mtx_COO *mCOO);
    int mtx_CSR_free(struct mtx_CSR *mCSR);

    struct mtx_stats mtx_ELL_create_from_mtx_CSR(struct mtx_ELL *mELL, struct mtx_CSR *mCSR);
    int mtx_ELL_free(struct mtx_ELL *mELL);

    int mtx_ECSR_create_from_mtx_CSR(struct mtx_ECSR *mECSR, struct mtx_CSR *mCSR);
    int mtx_ECSR_free(struct mtx_ECSR *mECSR);

    struct mtx_stats mtx_DIA_create_from_mtx_COO(struct mtx_DIA *mDIA, struct mtx_COO *mCOO);
    int mtx_DIA_free(struct mtx_DIA *mDIA);

    void print_matrix_coo(struct mtx_COO m);
    void print_matrix_csr(struct mtx_CSR m);
    void print_matrix_ell(struct mtx_ELL m);
    void print_stats(struct mtx_stats);

#endif

#ifdef __cplusplus
}

#endif
