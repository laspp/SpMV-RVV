#include "mtx_sparse.h"
#include "pagerank.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

void print_pagerank(fp_t *pagerank, size_t n)
{
    printf("v_out = [ ");
    for (size_t i = 0; i < n; i++)
    {
        printf("%f ", pagerank[i]);
    }
    printf("]\n");
}

FILE *open_matrix_file(const char *mtx_path, int *cache, size_t block_size)
{
    // Find last '/' to separate directory and filename
    const char *last_sep = strrchr(mtx_path, '/');
    size_t dir_len = last_sep ? (size_t)(last_sep - mtx_path + 1) : 0;

    // Extract base name from mtx_path (e.g., "matrix" from "matrix.mtx")
    const char *filename = mtx_path + dir_len;
    char basename[256] = {0};
    const char *dot = strrchr(filename, '.');
    if (dot)
    {
        size_t base_len = (size_t)(dot - filename);
        strncpy(basename, filename, base_len);
        basename[base_len] = '\0';
    }
    else
    {
        strncpy(basename, filename, sizeof(basename) - 1);
    }

    // Construct full path to the binary file
    char bin_path[1024];
    snprintf(bin_path, sizeof(bin_path), "%.*s%s_%ld_%s.bin", (int)dir_len, mtx_path, basename, block_size ,FP_TYPE);

    // Check if binary file exists
    struct stat st;
    if (stat(bin_path, &st) == 0 && S_ISREG(st.st_mode))
    {
        *cache = 1; // Indicate that the binary file exists
        return fopen(bin_path, "rb");
    }
    else
    {
        *cache = 0;
        return fopen(mtx_path, "r");
    }
}

FILE* open_matrix_cache_file(const char *mtx_path, size_t block_size) {
    // Find directory part
    const char *last_sep = strrchr(mtx_path, '/');
    size_t dir_len = last_sep ? (size_t)(last_sep - mtx_path + 1) : 0;

    // Extract base name (e.g., "matrix" from "matrix.mtx")
    const char *filename = mtx_path + dir_len;
    char basename[256] = {0};
    const char *dot = strrchr(filename, '.');
    if (dot) {
        size_t base_len = (size_t)(dot - filename);
        if (base_len >= sizeof(basename)) base_len = sizeof(basename) - 1;
        strncpy(basename, filename, base_len);
        basename[base_len] = '\0';
    } else {
        strncpy(basename, filename, sizeof(basename) - 1);
    }

    // Build full binary path
    char bin_path[1024];
    snprintf(bin_path, sizeof(bin_path), "%.*s%s_%ld_%s.bin",
             (int)dir_len, mtx_path, basename, block_size, FP_TYPE);

    // Open file for binary writing (truncates if exists)
    FILE *f = fopen(bin_path, "wb");
    if (!f) {
        perror("Failed to open binary file for writing");
    }
    return f;
}

void benchmark(matrix spM, size_t n, struct mtx_stats stats, int iters, int print_result)
{
    fp_t *pagerank = compute_pagerank(spM, n, iters, &stats);
    if (print_result)
        print_pagerank(pagerank, n);
    stats.result = 0.0;
    size_t im = 1;
    for (size_t i = 0; i < n; i++)
    {
        stats.result += (pagerank[i] - stats.result) / im;
        im++;
    }
    // release memory
    free(pagerank);
    print_stats(stats);
}

int main(int argc, char *argv[])
{
    FILE *f;
    int cache = 0;
    size_t row_block_size = 0;
    size_t col_block_size = 0;
    SPMV_FORMAT formats[ALL] = {0};
    //double start, stop;
    struct mtx_COO mCOO;
    struct mtx_CSR mCSR;
    struct mtx_DIA mDIA;
    struct mtx_ELL mELL;
    struct mtx_ECSR mECSR;

    if (argc < 3)
    {
       fprintf(stderr,
            "Usage: %s [martix-market-filename] [format] [block_size_row] "
            "[block_size_column] [iters] [print result (1 - yes)/(0 - no)]\n"
            "Available formats: COO, CSR, ECSR, ELL, vCSRVG, vCSRMG, VCSR, vELLVG, vELLMG, VELL, DIA, vDIAVG, vDIAMG, SCALAR, "
            "VECTOR, ALL\n",
            argv[0]);

        exit(1);
    }
    else
    {
        
        if (!strncmp(argv[2], "COO", 3))
            formats[COO] = 1;
        else if (!strncmp(argv[2], "CSR", 3))
            formats[CSR] = 1;
        else if (!strncmp(argv[2], "ECSR", 4))
            formats[ECSR] = 1;
        else if (!strncmp(argv[2], "ELL", 3))
            formats[ELL] = 1;
        else if (!strncmp(argv[2], "vCSRVG", 6))
            formats[vCSRVG] = 1;
        else if (!strncmp(argv[2], "vCSRMG", 6))
            formats[vCSRMG] = 1;
        else if (!strncmp(argv[2], "vELLVG", 6))
            formats[vELLVG] = 1;
        else if (!strncmp(argv[2], "vELLRVG", 7))
            formats[vELLRVG] = 1;
        else if (!strncmp(argv[2], "vELLMG", 6))
            formats[vELLMG] = 1;
        else if (!strncmp(argv[2], "DIA", 3))
            formats[DIA] = 1;
        else if (!strncmp(argv[2], "vDIAVG", 6))
            formats[vDIAVG] = 1;
        else if (!strncmp(argv[2], "vDIARVG", 7))
            formats[vDIARVG] = 1;
        else if (!strncmp(argv[2], "vDIAMG", 6))
            formats[vDIAMG] = 1;
        else if (!strncmp(argv[2], "VCSR", 4))
        {
            formats[vCSRVG] = 1;
            formats[vCSRMG] = 1;
        }

        else if (!strncmp(argv[2], "VELL", 4))
        {
            formats[vELLVG] = 1;
            formats[vELLMG] = 1;
        }
        else if (!strncmp(argv[2], "VDIA", 4))
        {
            formats[vDIAVG] = 1;
            formats[vDIAMG] = 0;
        }
        else if (!strncmp(argv[2], "SCALAR", 6))
        {
            formats[COO] = 1;
            formats[CSR] = 1;
            formats[ELL] = 1;
            formats[DIA] = 1;
        }
        else if (!strncmp(argv[2], "VECTOR", 6))
        {
            formats[vCSRVG] = 1;
            formats[vCSRMG] = 1;
            formats[vELLVG] = 1;
            formats[vELLMG] = 1;
            formats[vDIAVG] = 1;
            formats[vDIAMG] = 0;
        }
        else if (!strncmp(argv[2], "ROOFLINE", 8))
        {
            formats[vELLRVG] = 1;
            formats[vDIARVG] = 1;
        }
        else if (!strncmp(argv[2], "ALL", 3))
        {
            for (int i = 0; i < ALL; i++)
                if((i==ECSR)||(i==vDIAMG))
                    formats[i] = 0;
                else
                    formats[i] = 1;
        }
        else
        {
            fprintf(stderr,
                    "Usage: %s [martix-market-filename] [format] [block_size_row] "
                    "[block_size_column] [iters] [print result (1 - yes)/(0 - no)]\n"
                    "Available formats: COO, CSR, ECSR, ELL, vCSRVG, vCSRMG, VCSR, vELLVG, vELLMG, VELL, DIA, vDIAVG, vDIAMG, SCALAR, "
                    "VECTOR, ALL\n",
                    argv[0]);
            exit(1);
        }
        // block size
        if (argc > 4)
        {
            row_block_size = atoi(argv[3]);
            col_block_size = atoi(argv[4]);
        }
        if ((f=open_matrix_file(argv[1], &cache, row_block_size)) == NULL)
            exit(1);
    }
    // max iterations
    int iters = 1;
    if (argc > 5)
        iters = atoi(argv[5]);
    int print_result = 0;
    if (argc > 6 && atoi(argv[6]) == 1)
        print_result = 1;
    
    double start_preprocess = timestamp();
    // create sparse matrices
    char *matrix_name;
    (matrix_name = strrchr(argv[1], '/')) ? ++matrix_name : (matrix_name = argv[1]);
    //start = timestamp();
    struct mtx_stats stats_COO;
    if (cache){
        stats_COO = mtx_COO_load(&mCOO, f);
    }else{
        stats_COO = mtx_COO_create_from_file(&mCOO, row_block_size, col_block_size, f);
        FILE *cache_file = open_matrix_cache_file(argv[1], row_block_size);
        mtx_COO_dump(&mCOO, cache_file);
    }
    //stop = timestamp();
    //printf("Time to COO create: %f\n", stop - start);
    size_t n = mCOO.num_cols;
    //start = timestamp();
    struct mtx_stats stats_CSR = mtx_CSR_create_from_mtx_COO(&mCSR, &mCOO);
    //stop = timestamp();
    //printf("Time to CSR create: %f\n", stop - start);
    //start = timestamp();
    struct mtx_stats stats_ELL = mtx_ELL_create_from_mtx_CSR(&mELL, &mCSR);
    //stop = timestamp();
    //printf("Time to ELL create: %f\n", stop - start);
    //start = timestamp();
    struct mtx_stats stats_DIA = mtx_DIA_create_from_mtx_COO(&mDIA, &mCOO);
    //stop = timestamp();
    //printf("Time to DIA create: %f\n", stop - start);
    // mtx_ECSR_create_from_mtx_CSR(&mECSR, &mCSR);
    double stop_preprocess = timestamp();
    printf(
        "Matrix: %s Fp: %s Rows: %zu Cols: %zu Nonzeros: %zu Block size: %zu x %zu Blocks: %zu Preprocess time: %f\n",
        matrix_name, FP_TYPE, mCOO.num_rows, mCOO.num_cols, mCOO.num_nonzeros, mCOO.row_block_size, mCOO.col_block_size,
        mCOO.num_blocks, stop_preprocess - start_preprocess);
    printf("\n");
    struct mtx_stats stats;
    // print header
    printf("%-8s %10s %10s %10s %10s %10s %10s %10s %10s %10s %15s %10s\n", "FORMAT", "ROWS", "COLS", "BLOCKS", "TOTAL",
           "NNZ", "MEM[MB]", "FLOPS", "ITERS", "TIME", "CYCLES", "RESULT");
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
                if (print_result)
                {
                    print_matrix_coo(mCOO);
                }
                stats = stats_COO;
                stats.format=COO;
                break;
            case CSR:
                spM.M.mCSR = &mCSR;
                if (print_result)
                {
                    print_matrix_csr(mCSR);
                }
                stats = stats_CSR;
                stats.format = CSR;
                break;
            case ECSR:
                spM.M.mECSR = &mECSR;
                stats = stats_CSR;
                break;
            case vCSRVG:
                spM.M.mCSR = &mCSR;
                if (print_result)
                {
                    print_matrix_csr(mCSR);
                }
                stats = stats_CSR;
                stats.format = vCSRVG;
                break;
            case vCSRMG:
                spM.M.mCSR = &mCSR;
                if (print_result)
                {
                    print_matrix_csr(mCSR);
                }
                stats = stats_CSR;
                stats.format = vCSRMG;
                break;
            case ELL:
                spM.M.mELL = &mELL;
                if (print_result)
                {
                    print_matrix_ell(mELL);
                }
                stats = stats_ELL;
                stats.format = ELL;
                break;
            case vELLVG:
                spM.M.mELL = &mELL;
                if (print_result)
                {
                    print_matrix_ell(mELL);
                }
                
                stats = stats_ELL;
                stats.format = vELLVG;
                break;
            case vELLRVG:
                spM.M.mELL = &mELL;
                if (print_result)
                {
                    print_matrix_ell(mELL);
                }
                
                stats = stats_ELL;
                stats.format = vELLRVG;
                break;
            case vELLMG:
                spM.M.mELL = &mELL;
                if (print_result)
                {
                    print_matrix_ell(mELL);
                }
                stats = stats_ELL;
                stats.format = vELLMG;
                break;
            case DIA:
                spM.M.mDIA = &mDIA;
                stats = stats_DIA;
                stats.format = DIA;
                break;
            case vDIAVG:
                spM.M.mDIA = &mDIA;
                stats = stats_DIA;
                stats.format = vDIAVG;
                break;
            case vDIARVG:
                spM.M.mDIA = &mDIA;
                stats = stats_DIA;
                stats.format = vDIARVG;
                break;
            case vDIAMG:
                spM.M.mDIA = &mDIA;
                stats = stats_DIA;
                stats.format = vDIAMG;
                break;
            }
            // Benchmarking
            benchmark(spM, n, stats, iters, print_result);
        }
    }
    printf("\n");
    // release memory
    mtx_COO_free(&mCOO);
    mtx_CSR_free(&mCSR);
    mtx_ELL_free(&mELL);
    mtx_DIA_free(&mDIA);
    // mtx_ECSR_free(&mECSR);

    return 0;
}