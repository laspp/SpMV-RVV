#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../inc/spmv_lib.h"




void parse_line(char* line, int* row, int* col, double* val) {
    char* token = strtok(line, " ");
    *row = atoi(token);
    token = strtok(NULL, " ");
    *col = atoi(token);
    token = strtok(NULL, " ");
    // if it is end of line then val is 1
    // it token empty
    if(token==NULL) {
        *val = 1;
        return;
    }

    *val = atof(token);
  
}


// Matrix vector product functions

void skip_overhead(FILE* file, int* row_number, int* col_number, int* val_number) {
    char line[LINE_SIZE];
    fgets(line, sizeof(line), file);
    double valD;
    // Skip the lines that start with symbol %
    while (line[0] == '%') {
        fgets(line, sizeof(line), file);
    }
    parse_line(line, row_number, col_number, &valD);
    *val_number = valD; 
}

void print_block_coo(block_coo* matrix) {
    printf("Printing matrix: block %d %d\n", matrix->block_index_row, matrix->block_index_col);
    for ( int i = 0; i < matrix->num_nonzeros; i++) {
        printf("%d %d %d\n", matrix->elems[i].row, matrix->elems[i].column, matrix->elems[i].value);
    }
}

//Append element to the block
void append_element_to_block(block_coo* matrix, int row, int col, int val) {

    matrix->num_nonzeros++;

    // reshape the matrix if necessary
    matrix->elems = (sp_elem*)realloc(matrix->elems, matrix->num_nonzeros * sizeof(sp_elem));
    
    // append the element to the end of the block
    matrix->elems[matrix->num_nonzeros-1].row = row;
    matrix->elems[matrix->num_nonzeros-1].column = col;
    matrix->elems[matrix->num_nonzeros-1].value = val;
}

block_coo* remove_zero_blocks(block_coo* array_in, int *size, int no_elements) {
    int j = 0;
    for (int i = 0; i < no_elements; i++) {
        if(array_in[i].num_nonzeros > 0) {
            j++;
        }
    }
    *size = j;
    block_coo* array_out = (block_coo*)malloc( *size * sizeof(block_coo));

    j = 0;
    for (int i = 0; i < no_elements; i++) {
        if(array_in[i].num_nonzeros > 0) {
            //array_out[j] = array_in[i];
            array_out[j].num_nonzeros = array_in[i].num_nonzeros;
            array_out[j].block_size_row = array_in[i].block_size_row;
            array_out[j].block_size_col = array_in[i].block_size_col;
            array_out[j].block_index_row = array_in[i].block_index_row;
            array_out[j].block_index_col = array_in[i].block_index_col;
            array_out[j].elems = (sp_elem*)malloc(array_in[i].num_nonzeros * sizeof(sp_elem));
            memcpy(array_out[j].elems, array_in[i].elems, array_in[i].num_nonzeros * sizeof(sp_elem));
            j++;
        }
    }
    return array_out;
}


// read mtx file and return a matrix as array of struct sp_elem
void load_matrix_s_all( block_coo* matrix, char* filename) {
    
    FILE* file = fopen(filename, "r");
    if (file == NULL) {
        printf("Failed to open the file.\n");
        return;
    }

    // Skip the lines that start with symbol %
    char line[LINE_SIZE];
    

    // read first line and get the number of rows, columns and non-zero elements
    // they are written as three integer numbers with spaces
    int num_rows = 0;
    int num_cols = 0;
    int num_nonzeros = 0;
    skip_overhead(file,&num_rows, &num_cols, &num_nonzeros);
    
    // read the block of elements from matrix 
    // each element represents one line in the file
    // for each element, the line is written as three integer numbers with spaces
    // first integer is row, second is column and the last is value 
    printf("num_rows: %d, num_cols: %d, num_nonzeros: %d\n", num_rows, num_cols, num_nonzeros);

    
    // first check how many elements are in the block 
    
    int index = 0,block_index_col,block_index_row;
    int row, col;
    int val_int = 0;
    double val;
    while (fgets(line, sizeof(line), file)) {
        parse_line(line, &row, &col, &val);
        col--; row--;
        
    
        //printf("row: %d, col: %d, val: %f\n", row, col, val);

        // based on row and col calculate the block index
        block_index_row = row/matrix->block_size_row;
        block_index_col = col/matrix->block_size_col;
        
        int no_col_blocks = num_cols/matrix->block_size_col;

        index = block_index_row*no_col_blocks + block_index_col;

        val_int = 1;

        //printf("block_index_row: %d, block_index_col: %d, index: %d, row : %d, col: %d \n", block_index_row, block_index_col, index, row, col);

        append_element_to_block(&matrix[index], row, col, val_int);

    }

    //close file 
    fclose(file);
    
}









void get_size(sp_mat_info* info, char* filename) {
    
    FILE* file = fopen(filename, "r");
    if (file == NULL) {
        printf("Failed to open the file.\n");
        return;
    }

    
    // read first line and get the number of rows, columns and non-zero elements
    // they are written as three integer numbers with spaces
    int num_rows = 0;
    int num_cols = 0;
    int num_nonzeros = 0;
    skip_overhead(file,&num_rows, &num_cols, &num_nonzeros);
    
    // read the block of elements from matrix 
    // each element represents one line in the file
    // for each element, the line is written as three integer numbers with spaces
    // first integer is row, second is column and the last is value 
    printf("num_rows: %d, num_cols: %d, num_nonzeros: %d\n", num_rows, num_cols, num_nonzeros);

    info->num_rows = num_rows;
    info->num_cols = num_cols;
    info->num_nonzeros = num_nonzeros;

    //close file 
    fclose(file);
}

void vector_shift_left(int* vec, int shift, int size) {
    int i = 0;

    int* temp = (int*)malloc(sizeof(int) * size);

    
    
    if (shift == 0) {
        return;        
    }

    // copy all elements from the vector to temp
    for (int i = 0; i < size; i++) {
        temp[i] = vec[i];
    }

    // shift the vector
    for (i = shift; i < size; i++) {
        vec[i-shift] = temp[i];
    }

    // copy the remaining elements
    for (i = 0; i < shift; i++) {
        vec[size - shift + i] = temp[i];
    }

    free(temp);
    return;
}


void mac_vector_int(int* row, int* col, int* result, int size) {
    
    for (int i = 0; i < size; i++) {
        result[i] += row[i] * col[i];
    }

}



void cyc_spmv(block_cycdiag* matrix, int* x, int* y) {
    CYCF_MAT_int* mat_cyc = matrix->mat;
    int row_ind = 0;
    int shift = 0;
    int old_i = 0;
    int* vec = malloc(sizeof(int) * mat_cyc->matrix->col);
    for(int i = 0; i < mat_cyc->matrix->col; i++) {
        vec[i] = x[i + matrix->block_index_col*matrix->mat->matrix->col];
    }
    int offset_col = 0;
    int k = 0;

    // Cyclic diag multiplication with bitvector == 1
    for (int i = 0; i < mat_cyc->matrix->col; i++) {
        if (mat_cyc->bitvector_array[i] == 1)  {
            shift  = i - old_i;
            vector_shift_left(vec, shift, mat_cyc->matrix->col);
            mac_vector_int(mat_cyc->matrix->matrix[row_ind], vec, y + (matrix->block_index_row*matrix->mat->matrix->col), mat_cyc->matrix->col);
            old_i= i;
            // row_ind++; // Uncomment this when you eliminate rows with bitvector == 2
        }
        if (mat_cyc->bitvector_array[i]) {
            row_ind++; // this is for whole matrix without rows with bitvector == 2. 
        }
    }
    

    // COO based approach for rows with bitvector == 2
    offset_col = matrix->block_index_row*matrix->mat->matrix->col;
    k = 0;
    while(matrix->vec[k].row != -1) {
        y[offset_col + matrix->vec[k].row] += matrix->vec[k].value * vec[matrix->vec[k].column]; ;
        k++;
    }

         
    free(vec);
   
}


void coo_spmv(block_coo* matrix, int* x, int* y) {
    for (int i = 0; i < matrix->num_nonzeros; i++) {
        y[matrix->elems[i].row] += matrix->elems[i].value * x[matrix->elems[i].column];
    }
}



// Cyclic diagonal format matrix


void coo2cycdiag(block_coo* in, block_cycdiag* out) {
    // meta information 
    // Maximum block size is 64 in this version. In the future we need to 
    // define the bit vector using different type etc uint256 or so on 
    out->block_index_col = in->block_index_col;
    out->block_index_row = in->block_index_row;
    out->num_nonzeros = in->num_nonzeros;

    out->mat = (CYCF_MAT_int*)malloc(sizeof(CYCF_MAT_int));
    out->mat->matrix = (MAT_int*)malloc(sizeof(MAT_int));
    out->mat->matrix->row = 1;
    out->mat->bitvector_array = (char*)malloc(sizeof(char)*in->block_size_row);
    
    // converting to cycdiag 

    int i,j,k, count_nz= 0;
    int value, offset = 0;
    int processed_element = 0;
    long long int bit_vector = 0;
    // create a flag array for each processed element 
    // 0 -> not processed, 1 -> processed

    for(j = 0; j < in->block_size_row; j++){
        out->mat->bitvector_array[j] = 0;
    }

    out->mat->matrix->col= in->block_size_col;
    int* array_flag = (int*)malloc(sizeof(int)*in->num_nonzeros);
    for (i = 0; i < in->num_nonzeros; i++) {
        array_flag[i] = 0;
    }

    
    int **tmp_mat = (int**)malloc(sizeof(int*)*in->block_size_col);
  
    // allocate matrix for the array
    tmp_mat[0] = (int*)malloc(sizeof(int)*in->block_size_col*in->block_size_row);

    for(i = 1; i < in->block_size_col; i++){
        tmp_mat[i] = tmp_mat[0] + i * in->block_size_col;
    }



    for(i = 0; i < in->block_size_col; i++){
        for(j = 0; j < in->block_size_row; j++){
            tmp_mat[i][j] = 0;
        }
    }



    
    // For each diagonal query the elements from the original matrix
    // offset = 0 main diagonal, offset = 1 first sub diagonal, offset = 2 second sub diagonal and so on
    // processed_element is the number of processed elements
    // count_nz is flag for non-zero diagonals 
    // j and k are the row and column indices
    // value is the value of the element
    // bit_vector is the bit vector for the current main/subdiagonal 
    for(offset = 0; offset < in->block_size_col && processed_element != in->num_nonzeros; offset++){   
        count_nz = 0;
        for (i=0; i < in->num_nonzeros; i++) {
            // eliminate the offset of the block
            j = in->elems[i].row % in->block_size_row;
            k = in->elems[i].column % in->block_size_col;
            //printf("j: %d, k: %d\n", j, k);
            if(array_flag[i] == 1){
                continue;
            }

            // added when row is greater than col index 
            if(j > k){
                k = k + in->block_size_col;
            }
            value = in->elems[i].value;
            if((j == k + (offset%in->block_size_col)) || (j == k - (offset%in->block_size_col))){
                tmp_mat[offset][j] = value;
                count_nz = 1;
                array_flag[i] = 1;
            }
        }
        // add extra col elements to the array 
        processed_element = 0;
        for (i = 0; i < in->num_nonzeros; i++) {
            processed_element = processed_element + array_flag[i];
            //printf("processed_element: %d\n", processed_element);
        }

        if(count_nz == 1) {
            // just check not to add extra row
            if(processed_element != in->num_nonzeros){
                out->mat->matrix->row++;
                //printf("out->mat->matrix->row: %d\n", out->mat->matrix->row);
            }
            bit_vector = bit_vector | ((long long int)1 << (offset));
            out->mat->bitvector_array[offset] = 1; 
            //printf("bit_vector: %llx\n", bit_vector);
        }
        // determine the number of flags

    }   


    out->mat->bitvector = bit_vector;

    //out->mat->matrix->row = in->block_size_row;
    out->mat->matrix->matrix = (int**)malloc(sizeof(int*)*out->mat->matrix->row);

    out->mat->matrix->matrix[0] = (int*)malloc(sizeof(int)*out->mat->matrix->col*out->mat->matrix->row);

    for (i = 1; i < out->mat->matrix->row; i++) {
        out->mat->matrix->matrix[i] = out->mat->matrix->matrix[0] + i * out->mat->matrix->col;
    }

    // initialize the sp_elem vector to -1 
    out->vec = (sp_elem*)malloc(sizeof(sp_elem)*(in->num_nonzeros+1));
    for (i = 0; i < in->num_nonzeros+1; i++) {
        out->vec[i].row = -1;
        out->vec[i].column = -1;
        out->vec[i].value = -1;
        // printf("row: %d, column: %d, value: %d\n", out ->vec[i].row, out ->vec[i].column, out ->vec[i].value);
    }

    k = 0;
    int l = 0;
    int sum = 0;
    for(i = 0; i < in->block_size_row; i++){
        // When supporting higher sizes this line should be changed
        // bit_vector_tmp needs to be accordingly update 
        // I dont know how shift behaves with 128 shifts for example
        //long long int bit_vector_tmp = ((long long int)1 << i);
        if(out->mat->bitvector_array[i]){
            sum = 0;
            for(j = 0; j < in->block_size_col; j++){
                sum = sum + tmp_mat[i][j];
            }
            if (sum < out->mat->matrix->col/NON_ZERO_RATIO){
                out->mat->bitvector_array[i] = 2;
                for(j = 0; j < in->block_size_col; j++){
                    sum = sum + tmp_mat[i][j];
                    if(tmp_mat[i][j]){
                        out->vec[l].row =  j;// valid for lower triangle only
                        out->vec[l].column = (i+j) % in->block_size_col;
                        out->vec[l].value = tmp_mat[i][j];
                        l++;
                    }
                }
            }
            for (j = 0; j < in->block_size_col; j++) {
                out->mat->matrix->matrix[k][j] = tmp_mat[i][j];
            }
            k++;
        }
    }

   
    


    free(tmp_mat);
} 


void print_cycdiag(block_cycdiag* matrix) {
    int i, j;
    printf("Printing matrix\n");
    for ( i = 0; i < matrix->mat->matrix->row; i++) {
        for ( j = 0; j < matrix->mat->matrix->col; j++) {
            printf("%d ", matrix->mat->matrix->matrix[i][j]);
        }
        printf("\n");
    }

    printf("Bit vector: %llx\n", matrix->mat->bitvector);
    for (i = 0; i < matrix->mat->matrix->col; i++) {
        printf("%d ", matrix->mat->bitvector_array[i]);
    }

    printf("\nPrinting vector\n");
    int k = 0;
    while (matrix->vec[k].row != -1) {
        printf("(%d, %d, %d) ", matrix->vec[k].row, matrix->vec[k].column, matrix->vec[k].value);
        k++;
    }

    printf("\n");
}



/** Convert block_coo to block_mat **/

void coo2mat(block_coo* in, block_mat* out) {
    out->mat = (MAT_int*)malloc(sizeof(MAT_int));
    out->mat->row = in->block_size_row;
    out->mat->col = in->block_size_col;
    out->block_index_row = in->block_index_row;
    out->block_index_col = in->block_index_col;
    out->num_nonzeros = in->num_nonzeros;

    printf("Converting block to matrix\n");
    printf("Number of non-zero elements: %d\n", in->num_nonzeros);
    int row_index = 0;
    int col_index = 0;
    int i;
    out->mat->matrix = (int **) malloc(out->mat->row * sizeof(int *));
    out->mat->matrix[0] = (int *) malloc(out->mat->row * out->mat->col * sizeof(int));
    
    for (i = 0; i < in->num_nonzeros; i++) {
        // eliminate the offset of the block
        row_index = in->elems[i].row - in->block_index_row*in->block_size_row;
        col_index = in->elems[i].column - in->block_index_col*in->block_size_col;
        out->mat->matrix[0][row_index*out->mat->col + col_index] = in->elems[i].value;
        //printf("%d %d %d\n", row_index, col_index, in->elems[i].value);
    }
  
    for(i=1; i < out->mat->row; i++){
        // convert array to mat.matrix
        out->mat->matrix[i] = out->mat->matrix[0] + i * out->mat->col;
    }

 
   

}

void print_block_mat(block_mat* matrix) {
    int i, j;
    for ( i = 0; i < matrix->mat->row; i++) {
        for ( j = 0; j < matrix->mat->col; j++) {
            printf("%d (%d,%d) ", matrix->mat->matrix[i][j], i, j);
        }
        printf("\n");
    }
}


void free_block_coo(block_coo* matrix, int size){
    for (int i = 0; i < size; i++) {
        free(matrix[i].elems);
    }
    free(matrix);
}

void free_block_cycdiag(block_cycdiag* matrix, int size){
    for (int i = 0; i < size; i++) {
        free(matrix[i].mat->bitvector_array);
        free(matrix[i].mat->matrix->matrix);
        free(matrix[i].mat->matrix);
        free(matrix[i].mat);
        free(matrix[i].vec);
    }
    free(matrix);
}

