#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../inc/spmv_lib.h"
//#include "../inc/kernel_rvv.h" // RISCV RVV
#define BLOCK_SIZE 16



int main(int argc, char* argv[]) {
    if (argc != 2) {
        printf("Usage: ./program <comp_mat>\n");
        return 1;
    }

    
    // load original matrix from file 
    sp_mat_info info;
    get_size(&info, argv[1]);
    
    printf("num_rows: %d, num_cols: %d, num_nonzeros: %d\n", info.num_rows, info.num_cols, info.num_nonzeros);

    int block_size_row = BLOCK_SIZE;
    int block_size_col = BLOCK_SIZE;

    int num_blocks_row = (info.num_rows/block_size_row);
    int num_blocks_col = (info.num_cols/block_size_col) ;
    int num_blocks = (num_blocks_col) * (num_blocks_row);

    printf("num_blocks: %d\n", num_blocks);

    block_coo* coo_array = (block_coo*)malloc(num_blocks * sizeof(block_coo));
    for (int i = 0; i < num_blocks; i++) {
        coo_array[i].block_size_row = block_size_row;
        coo_array[i].block_size_col = block_size_col;
        coo_array[i].block_index_row = i / num_blocks_col;
        coo_array[i].block_index_col = i % num_blocks_col;
        coo_array[i].num_nonzeros = 0;
    }

    // read matrix 

    load_matrix_s_all(coo_array, argv[1]);
    int no_blocks = num_blocks;

    // for (int i = 0; i < no_blocks; i++) {
    //    print_block_coo(&coo_array[i]);
    //    printf("***************************************************\n");
    // }
    printf("####################################################\n");



    int no_blocks_filter = 0;
    //no_blocks = remove_zero_blocks(coo_array,no_blocks);
    block_coo* coo_array_filter = remove_zero_blocks(coo_array,&no_blocks_filter,no_blocks);
    printf("New number of blocks: %d\n", no_blocks_filter);

    block_cycdiag* cmat = (block_cycdiag*)malloc(no_blocks_filter*sizeof(block_cycdiag));

    block_mat mat_tmp;
  
    printf("####################################################\n");
    // SpMV operation 
    int* x = (int*)malloc(info.num_cols * sizeof(int));
    int* y = (int*)malloc(info.num_rows * sizeof(int));
    int* y_ref = (int*)malloc(info.num_rows * sizeof(int));
    int* y_diag = (int*)malloc(info.num_rows * sizeof(int));
    
    for ( int i = 0; i < info.num_rows; i++) {
        y[i] = 0;
        y_ref[i] = 0;
        y_diag[i] = 0;
    }
    for ( int i = 0; i < info.num_cols; i++) {
        x[i] = 1;
    }
    


    for (int i = 0; i < no_blocks_filter; i++) {
        coo2cycdiag(&coo_array_filter[i], &cmat[i]);
        //print_cycdiag(&cmat[i]);
    }    
    
    int test = 0;
    coo2mat(&coo_array_filter[test], &mat_tmp);
    // print_block_mat(&mat_tmp);
    // print_block_coo(&coo_array_filter[test]);
    // print_cycdiag(&cmat[test]);
    for (int i = 0; i < no_blocks_filter; i++) {
        //print_cycdiag(&cmat[i]);
        coo_spmv(&coo_array_filter[i], x, y_ref);
        cyc_spmv(&cmat[i], x, y_diag);
    }

    long long int diff = 0;
    for (int i = 0; i < info.num_rows; i++) {
        printf("i: %d, yref: %d, ydiag: %d, diff: %d \n", i, y_ref[i], y_diag[i], y_ref[i] - y_diag[i]);
        diff += abs(y_ref[i] - y_diag[i]);
    }
    
    printf("diff between coo and cycdiag spmv: %lld \n", diff);
    // free memory

    free_block_coo(coo_array, no_blocks);
    free_block_coo(coo_array_filter, no_blocks_filter);
    free_block_cycdiag(cmat, no_blocks_filter);
    // for (int i = 0; i < no_blocks; i++) {
    //     free(coo_array[i].elems);
    // }
    // free(coo_array); //realloc bug: the original pointer you passed in ceases to be yours
    // for (int i = 0; i < no_blocks_filter; i++) {
    //     free(coo_array_filter[i].elems);
    // }
    // free(coo_array_filter); //realloc bug: the original pointer you passed in ceases to be yours
    
    // for (int i = 0; i < no_blocks_filter; i++) {
    //     free(cmat[i].mat->matrix->matrix[0]);
    //     free(cmat[i].mat->matrix->matrix);
    //     free(cmat[i].vec);
    // }
    // free(cmat);

    
    free(x);
    free(y);
    free(y_ref);
    free(y_diag);

    return 0;
}

