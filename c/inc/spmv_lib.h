#ifndef SPMV_LIB_H
#define SPMV_LIB_H

#define MAX_ROWS 100
#define MAX_COLS 100
#define LINE_SIZE 600
#define NON_ZERO_RATIO 4 // denotes the NON Z

// The main structure is sp_elem which contains
// index of column, index of row, and a value at that index

typedef struct {
    int row;
    int column;
    int value;
} sp_elem;


// This code defines a struct called block_coo that represents a block of elements in a sparse matrix.
// It contains information about the elements, the number of non-zero elements, and the size and index of the block.
typedef struct {
    sp_elem* elems;
    int num_nonzeros;
    int block_size_row;
    int block_size_col;
    int block_index_row;
    int block_index_col;
} block_coo;

typedef struct {
    int num_nonzeros;
    int num_rows;
    int num_cols;
} sp_mat_info;

typedef struct {
    int** matrix;
    int row;
    int col;
} MAT_int;

typedef struct {
    MAT_int* matrix;
    long long int bitvector;
    char *bitvector_array;
} CYCF_MAT_int;

typedef struct {
    // bitvector for determing the nonzero diagonals
    CYCF_MAT_int* mat;    
    int num_nonzeros;
    int block_index_row;
    int block_index_col;
    sp_elem* vec; // supplementary vector for diagonals that have small number of non-zero elements 
} block_cycdiag;

typedef struct {
    MAT_int* mat;
    int num_nonzeros;
    int block_index_row;
    int block_index_col;
} block_mat;

typedef struct {
    int* vector;
    int size;
} VEC_int;



// converting functions
void coo2cycdiag(block_coo* in, block_cycdiag* out);
void coo2mat(block_coo* in, block_mat* out);
void coo2cycdiag(block_coo* in, block_cycdiag* out);

// loading matrix functions
void load_matrix_s_all( block_coo* matrix, char* filename); // main function for loading matrices
void skip_overhead(FILE* file, int* row_number, int* col_number, int* val_number);
void get_size(sp_mat_info* info, char* filename);
void parse_line(char* line, int* row, int* col, double* val);

// spmv functions 
void cyc_spmv(block_cycdiag* matrix, int* x, int* y); // spmv for cyclic diag
void coo_spmv(block_coo* matrix, int* x, int* y); // spmv for coo

// auxilary functions for cyc_spmv 
void mac_vector_int(int* row, int* col, int* result, int size);
void vector_shift_left(int* vec, int shift, int size);

// print functions for block_coo, block_cycdiag, and block_mat
void print_block_mat(block_mat* matrix);
void print_cycdiag(block_cycdiag* matrix);
void print_block_coo(block_coo* matrix);

// Auxilary functions
void append_element_to_block(block_coo* matrix, int row, int col, int val);
block_coo* remove_zero_blocks(block_coo* array_in, int *size, int no_elements);


// memory free 
void free_block_coo(block_coo* matrix, int size);
void free_block_cycdiag(block_cycdiag* matrix, int size);

#endif