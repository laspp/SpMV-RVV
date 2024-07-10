#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mtx_sparse.h"
#include "pagerank.h"

void print_pagerank(double *pagerank, size_t n)
{
    for (size_t i = 0; i < n; i++)
    {
        printf("%f\n", pagerank[i]);
    }
}

void print_matrix(struct mtx_COO m){
    for (size_t i = 0; i < m.num_nonzeros; i++)
    {
        printf("%zu %zu %f\n", m.row[i], m.col[i], m.data[i]);
    }
}

int main(int argc, char *argv[])
{
    FILE *f;
    struct mtx_COO mCOO;
    struct mtx_CSR mCSR;
    struct mtx_ELL mELL;

    if (argc < 3)
    {
        fprintf(stderr, "Usage: %s [martix-market-filename] [format] [print (1 - yes)/(0 - no)]\n", argv[0]);
        exit(1);
    }
    else
    {
        if ((f = fopen(argv[1], "r")) == NULL)
            exit(1);
    }
    SPMV_FORMAT formats[ALL] = {0};
    if (!strncmp(argv[2], "COO", 3))
        formats[COO] = 1;
    else if (!strncmp(argv[2], "CSR", 3))
        formats[CSR] = 1;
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
        fprintf(stderr, "Usage: %s [martix-market-filename] [format] [print (1 - yes)/(0 - no)]\n", argv[0]);
        exit(1);
    }
    // Benchmarking

    // create sparse matrices
    if (mtx_COO_create_from_file(&mCOO, f) != 0)
        exit(1);
    size_t n = mCOO.num_cols;
    mtx_CSR_create_from_mtx_COO(&mCSR, &mCOO);
    mtx_ELL_create_from_mtx_CSR(&mELL, &mCSR);
    printf("Matrix : %s rows: %lu, cols: %lu, nonzero: %lu\n",argv[1], mCOO.num_rows, mCOO.num_cols, mCOO.num_nonzeros);
    //print_matrix(mCOO);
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
            double *pagerank = compute_pagerank(spM, n);
            if (argc > 3 && atoi(argv[3]) == 1)
                print_pagerank(pagerank, n);
            // release host memory
            free(pagerank);
        }
    }
    // release host memory
    mtx_COO_free(&mCOO);
    mtx_CSR_free(&mCSR);
    mtx_ELL_free(&mELL);

    return 0;
}