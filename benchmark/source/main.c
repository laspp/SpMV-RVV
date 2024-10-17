#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mtx_sparse.h"
#include "pagerank.h"

// hello from the otherside 

void print_pagerank(double *pagerank, size_t n)
{
    printf("v_out = [ ");
    for (size_t i = 0; i < n; i++)
    {
        printf("%f ", pagerank[i]);
    }
    printf("]\n");
}

void print_matrix(struct mtx_COO m)
{
    printf("Matrix contents by blocks:\n");
    for (size_t block_i = 0; block_i < m.num_blocks; block_i++)
    {   
        printf("NNZ in block: %zu\n", m.blocks[block_i].num_nonzeros);
        for (size_t i = 0; i < m.blocks[block_i].num_nonzeros; i++)
        {
            size_t element_index = m.blocks[block_i].block_offset + i;
            printf("%zu %zu %zu %zu %f\n", m.blocks[block_i].block_index_row, m.blocks[block_i].block_index_col, m.row[element_index], m.col[element_index], m.data[element_index]);
        }
        printf("\n");
    }
}

void print_matrix_csr(struct mtx_CSR m)
{
    printf("CSR Matrix contents by blocks:\n");
    size_t ri = 0;
    for (size_t block_i = 0; block_i < m.num_blocks; block_i++)
    {
        while (m.rowptr[ri] < m.blocks[block_i].num_nonzeros)
        {
            for (size_t i = m.rowptr[ri]; i < m.rowptr[ri + 1]; i++)
            {
                size_t element_index = m.blocks[block_i].block_offset + i;
                printf("%zu %zu %zu %zu %f\n", m.blocks[block_i].block_index_row, m.blocks[block_i].block_index_col, m.rowptr[ri], m.col[element_index], m.data[element_index]);
            }
            ri++;
        }
        ri++;
        printf("\n");
    }
}

void print_matrix_ell(struct mtx_ELL m)
{   
    printf("ELL Matrix contents by blocks:\n");
    for (size_t block_i = 0; block_i < m.num_blocks; block_i++)
    {
        for (size_t r = 0; r < m.row_block_size; r++)
        {   
            //printf("NNZ: %zu\n", m.blocks[block_i].num_nonzeros);
            //printf("NNZ/NER: %zu\n", m.blocks[block_i].num_nonzeros/m.blocks[block_i].num_elementsinrow);
            for (size_t i = 0; i < m.blocks[block_i].num_elementsinrow; i++)
            {
                size_t element_index = m.blocks[block_i].block_offset + r * m.blocks[block_i].num_elementsinrow + i;
                printf("%zu %zu %zu %zu %f\n", m.blocks[block_i].block_index_row, m.blocks[block_i].block_index_col, r, m.col[element_index], m.data[element_index]);
            }
        }
        printf("\n");
    }
    printf("Number of rows: %zu \n",m.num_rows);

}

void benchmark(matrix spM, size_t n, int print_result)
{
    double *pagerank = compute_pagerank(spM, n);
    if (print_result)
        print_pagerank(pagerank, n);
    // release memory
    free(pagerank);
}

int main(int argc, char *argv[])
{
    FILE *f;
    struct mtx_COO mCOO;
    struct mtx_CSR mCSR;
    struct mtx_ELL mELL;
    struct mtx_ECSR mECSR;

    printf("Hello from here \n");
    
    if (argc < 3)
    {
        fprintf(stderr, "Usage: %s [martix-market-filename] [format] [print result (1 - yes)/(0 - no)] [block_size_row] [block_size_column]\n", argv[0]);
        exit(1);
    }
    else
    {   
        f = fopen(argv[1], "r");
        if (f == NULL){
            printf("File not found \n");
            exit(1);
        }
    }
    
    printf("Hello from here /n");
    
    SPMV_FORMAT formats[ALL] = {0};
    if (!strncmp(argv[2], "COO", 3))
        formats[COO] = 1;
    else if (!strncmp(argv[2], "CSR", 3))
        formats[CSR] = 1;
    else if (!strncmp(argv[2], "ECSR", 4))
        formats[ECSR] = 1;
    else if (!strncmp(argv[2], "ELL", 3))
        formats[ELL] = 1;
    else if (!strncmp(argv[2], "vCSR", 4))
        formats[vCSR] = 1;
    else if (!strncmp(argv[2], "vELL", 4))
        formats[vELL] = 1;
    else if (!strncmp(argv[2], "ALL", 3))
    {
        for (int i = 0; i < ALL; i++)
            formats[i] = 1;
    }
    else
    {
        fprintf(stderr, "Usage: %s [martix-market-filename] [format] [print result (1 - yes)/(0 - no)] [block_size_row] [block_size_column] [print (1 - yes)/(0 - no)]\n", argv[0]);
        exit(1);
    }

    int print_result = 0;
    if (argc > 3 && atoi(argv[3]) == 1)
        print_result = 1;

    // block size
    size_t row_block_size = 0;
    size_t col_block_size = 0;
    if (argc > 5)
    {
        row_block_size = atoi(argv[4]);
        col_block_size = atoi(argv[5]);
    }

    // create sparse matrices
    if (mtx_COO_create_from_file(&mCOO, row_block_size, col_block_size, f) != 0)
        exit(1);
    size_t n = mCOO.num_cols;
  
    mtx_CSR_create_from_mtx_COO(&mCSR, &mCOO);
    mtx_ELL_create_from_mtx_CSR(&mELL, &mCSR);
    mtx_ECSR_create_from_mtx_CSR(&mECSR, &mCSR);
    printf("Matrix : %s rows: %lu, cols: %lu, nonzero: %lu, blocks: %lu\n", argv[1], mCOO.num_rows, mCOO.num_cols, mCOO.num_nonzeros, mCOO.num_blocks);
    //print_matrix(mCOO);
    //print_matrix_csr(mCSR);
    //print_matrix_ell(mELL);
    for (int f = COO; f < ALL; f++)
    {
        if (formats[f])
        {
            matrix spM;
            spM.format = f;
            switch (f)
            {
            case COO:
                spM.M.mCOO = &mCOO;
                printf("COO: ");
                break;
            case CSR:
                spM.M.mCSR = &mCSR;
                printf("CSR: ");
                break;
            case ECSR:
                printf("ECSR: ");
                spM.M.mECSR = &mECSR;
                break;
            case ELL:
                printf("ELL: ");
                spM.M.mELL = &mELL;
                break;
            case vCSR:
                printf("vCSR: ");
                spM.M.mCSR = &mCSR;
                break;
            case vELL:
                printf("vELL: ");
                spM.M.mELL = &mELL;
                break;
            }
            // Benchmarking
            benchmark(spM, n, print_result);
        }
    }
    printf("\n");
    // release memory
    mtx_COO_free(&mCOO);
    mtx_CSR_free(&mCSR);
    mtx_ELL_free(&mELL);
    mtx_ECSR_free(&mECSR);
    
    return 0;
}