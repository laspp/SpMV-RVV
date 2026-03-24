#include "mtx_sparse.h"
#include <stdint.h>

const char *str_spmv_format[] = {STRFORMAT(COO),    STRFORMAT(CSR),    STRFORMAT(ECSR),   STRFORMAT(vCSRVG),
                                 STRFORMAT(vCSRMG), STRFORMAT(ELL),    STRFORMAT(vELLVG), STRFORMAT(vELLRVG), STRFORMAT(vELLMG),
                                 STRFORMAT(DIA),    STRFORMAT(vDIAVG), STRFORMAT(vDIARVG), STRFORMAT(vDIAMG), STRFORMAT(ALL)};
struct mtx_MM
{
    size_t row;
    size_t col;
    fp_t data;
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

int block_compare(const block_hash *a, const block_hash *b)
{
    size_t ar = a->block_index.block_index_row;
    size_t ac = a->block_index.block_index_col;
    size_t br = b->block_index.block_index_row;
    size_t bc = b->block_index.block_index_col;
    if (ar < br)
        return -1;
    else if (ar > br)
        return +1;
    else if (ac < bc)
        return -1;
    else if (ac > bc)
        return +1;
    else
        return 0;
}

struct mtx_COO *remove_zero_blocks(struct mtx_COO *mCOO)
{
    size_t num_blocks = mCOO->num_blocks;
    size_t block_i = 0;
    size_t block_i_last = 0;
    // remove zero blocks
    while (block_i < num_blocks)
    {
        while (block_i < num_blocks && mCOO->blocks[block_i].num_nonzeros == 0)
        {
            block_i++;
        }
        if (block_i < num_blocks)
        {
            mCOO->blocks[block_i_last] = mCOO->blocks[block_i];
            block_i_last++;
            block_i++;
        }
    }
    mCOO->num_blocks = block_i_last;
    mCOO->blocks = (block *)realloc(mCOO->blocks, mCOO->num_blocks * sizeof(block));
    return mCOO;
}
struct mtx_COO *compute_block_offsets(struct mtx_COO *mCOO)
{

    size_t offset = 0;
    for (size_t i = 0; i < mCOO->num_blocks; i++)
    {
        mCOO->blocks[i].block_offset = offset;
        offset += mCOO->blocks[i].num_nonzeros;
    }
    return mCOO;
}

int mtx_COO_dump(struct mtx_COO *mCOO, FILE *f)
{
    if (f == NULL)
        return -1;
    // Write header: num_rows, num_cols, num_nonzeros, num_blocks, row_block_size, col_block_size
    fwrite(&mCOO->num_rows, sizeof(size_t), 1, f);
    fwrite(&mCOO->num_cols, sizeof(size_t), 1, f);
    fwrite(&mCOO->num_nonzeros, sizeof(size_t), 1, f);
    fwrite(&mCOO->num_blocks, sizeof(size_t), 1, f);
    fwrite(&mCOO->row_block_size, sizeof(size_t), 1, f);
    fwrite(&mCOO->col_block_size, sizeof(size_t), 1, f);

    // Write blocks
    fwrite(mCOO->blocks, sizeof(block), mCOO->num_blocks, f);

    // Write row, col, data arrays
    fwrite(mCOO->row, sizeof(index_t), mCOO->num_nonzeros, f);
    fwrite(mCOO->col, sizeof(index_t), mCOO->num_nonzeros, f);
    fwrite(mCOO->data, sizeof(fp_t), mCOO->num_nonzeros, f);
    fclose(f);
    return 0;
}

// Function to read a COO matrix from a binary file
struct mtx_stats mtx_COO_load(struct mtx_COO *mCOO, FILE *f)
{
    struct mtx_stats stats = {0};
    if (f == NULL)
        return stats;

    // Read header
    if (fread(&mCOO->num_rows, sizeof(size_t), 1, f) != 1)
        return stats;
    if (fread(&mCOO->num_cols, sizeof(size_t), 1, f) != 1)
        return stats;
    if (fread(&mCOO->num_nonzeros, sizeof(size_t), 1, f) != 1)
        return stats;
    if (fread(&mCOO->num_blocks, sizeof(size_t), 1, f) != 1)
        return stats;
    if (fread(&mCOO->row_block_size, sizeof(size_t), 1, f) != 1)
        return stats;
    if (fread(&mCOO->col_block_size, sizeof(size_t), 1, f) != 1)
        return stats;

    // Allocate memory
    mCOO->blocks = (block *)malloc(mCOO->num_blocks * sizeof(block));
    mCOO->row = (index_t *)malloc(mCOO->num_nonzeros * sizeof(index_t));
    mCOO->col = (index_t *)malloc(mCOO->num_nonzeros * sizeof(index_t));
    mCOO->data = (fp_t *)malloc(mCOO->num_nonzeros * sizeof(fp_t));
    if (!mCOO->blocks || !mCOO->row || !mCOO->col || !mCOO->data)
        return stats;

    // Read blocks
    if (fread(mCOO->blocks, sizeof(block), mCOO->num_blocks, f) != mCOO->num_blocks)
        return stats;

    // Read row, col, data arrays
    if (fread(mCOO->row, sizeof(index_t), mCOO->num_nonzeros, f) != mCOO->num_nonzeros)
        return stats;
    if (fread(mCOO->col, sizeof(index_t), mCOO->num_nonzeros, f) != mCOO->num_nonzeros)
        return stats;
    if (fread(mCOO->data, sizeof(fp_t), mCOO->num_nonzeros, f) != mCOO->num_nonzeros)
        return stats;

    fclose(f);
    stats.format = COO;
    stats.rows = mCOO->num_rows;
    stats.cols = mCOO->num_cols;
    stats.blocks = mCOO->num_blocks;
    stats.nonzero_elements = mCOO->num_nonzeros;
    stats.total_elements = mCOO->num_nonzeros;
    // size = diagonal data + offsets + blocks (actual memory layout for DIA format)
    stats.memory_footprint = mCOO->num_nonzeros * sizeof(fp_t) + mCOO->num_nonzeros * sizeof(index_t) +
                             mCOO->num_nonzeros * sizeof(index_t) + mCOO->num_blocks * sizeof(block);
    return stats;
}

struct mtx_stats mtx_COO_create_from_file(struct mtx_COO *mCOO, size_t row_block_size, size_t col_block_size, FILE *f)
{
    char *line = NULL;
    size_t len = 0;
    // skip comments
    while (getline(&line, &len, f) != -1)
    {
        if (line[0] != '%')
            break;
    }
    // get matrix size
    if (sscanf(line, "%zu %zu %zu", &(mCOO->num_rows), &(mCOO->num_cols), &(mCOO->num_nonzeros)) != 3)
    {
        printf("Invalid mtx header\n");
        exit(1);
    }
    mCOO->row_block_size = row_block_size > 0 ? row_block_size : mCOO->num_rows;
    mCOO->col_block_size = col_block_size > 0 ? col_block_size : mCOO->num_cols;

    // allocate matrix
    struct mtx_MM *mMM = (struct mtx_MM *)malloc(mCOO->num_nonzeros * sizeof(struct mtx_MM));
    mCOO->data = (fp_t *)malloc(mCOO->num_nonzeros * sizeof(fp_t));
    mCOO->col = (index_t *)malloc(mCOO->num_nonzeros * sizeof(index_t));
    mCOO->row = (index_t *)malloc(mCOO->num_nonzeros * sizeof(index_t));
    if (!mMM || !mCOO->row || !mCOO->col || !mCOO->data)
    {
        printf("COO Allocation failure\n");
        exit(1);
    }
    // read data
    size_t i = 0;
    index_t r, c;
    fp_t val;
    while (i < mCOO->num_nonzeros && getline(&line, &len, f) != -1)
    {
        int num_elements = sscanf(line, INDEX_FMT " " INDEX_FMT " " FP_SCANF_FMT, &r, &c, &val);
        if (num_elements < 2)
            continue; // skip malformed
        if (num_elements == 2)
            val = 1.0;
        r--;
        c--;
        mMM[i].row = r;
        mMM[i].col = c;
        mMM[i].data = val;
        i++;
    }
    fclose(f);
    free(line);
    // Sort
    qsort(mMM, mCOO->num_nonzeros, sizeof(struct mtx_MM), mtx_COO_compare);
    // Create blocks
    block_hash *block_map = NULL;
    for (size_t i = 0; i < mCOO->num_nonzeros; i++)
    {
        size_t brow = mMM[i].row / mCOO->row_block_size;
        size_t bcol = mMM[i].col / mCOO->col_block_size;

        block_key_t block_index = {brow, bcol};
        block_hash *entry = NULL;
        HASH_FIND(hh, block_map, &block_index, sizeof(block_key_t), entry);
        if (!entry)
        {
            entry = calloc(1, sizeof(block_hash));
            entry->block_index = block_index;
            HASH_ADD(hh, block_map, block_index, sizeof(block_key_t), entry);
            fflush(stdout);
        }
        entry->num_nonzeros++;
    }
    HASH_SORT(block_map, block_compare);
    // Move blocks to flat array
    mCOO->num_blocks = HASH_COUNT(block_map);
    mCOO->blocks = malloc(mCOO->num_blocks * sizeof(block));
    block_index_map *block_lookup = NULL;

    block_hash *b, *tmp;
    size_t block_i = 0;
    HASH_ITER(hh, block_map, b, tmp)
    {
        mCOO->blocks[block_i].block_index_row = b->block_index.block_index_row;
        mCOO->blocks[block_i].block_index_col = b->block_index.block_index_col;
        mCOO->blocks[block_i].num_nonzeros = b->num_nonzeros;
        mCOO->blocks[block_i].block_offset = 0;

        block_index_map *map = malloc(sizeof(block_index_map));
        map->block_index = b->block_index;
        map->block_id = block_i;
        HASH_ADD(hh, block_lookup, block_index, sizeof(block_key_t), map);

        block_i++;
        HASH_DEL(block_map, b);
        free(b);
    }

    mCOO = compute_block_offsets(mCOO);
    // reorder elements according to blocks
    for (size_t i = 0; i < mCOO->num_nonzeros; i++)
    {
        // compute block index
        size_t block_index_row = mMM[i].row / mCOO->row_block_size;
        size_t block_index_col = mMM[i].col / mCOO->col_block_size;

        block_key_t block_index = {block_index_row, block_index_col};
        block_index_map *lookup = NULL;
        HASH_FIND(hh, block_lookup, &block_index, sizeof(block_key_t), lookup);

        size_t bidx = lookup->block_id;
        size_t idx = mCOO->blocks[bidx].block_offset++;
        mCOO->data[idx] = mMM[i].data;
        mCOO->row[idx] = mMM[i].row % mCOO->row_block_size;
        mCOO->col[idx] = mMM[i].col % mCOO->col_block_size;
    }
    // fix block offsets
    for (size_t block_i = 0; block_i < mCOO->num_blocks; block_i++)
    {
        mCOO->blocks[block_i].block_offset -= mCOO->blocks[block_i].num_nonzeros;
    }
    free(mMM);
    // Free block index map
    block_index_map *bi, *tmpi;
    HASH_ITER(hh, block_lookup, bi, tmpi)
    {
        HASH_DEL(block_lookup, bi);
        free(bi);
    }
    struct mtx_stats stats;
    stats.format = COO;
    stats.rows = mCOO->num_rows;
    stats.cols = mCOO->num_cols;
    stats.blocks = mCOO->num_blocks;
    stats.nonzero_elements = mCOO->num_nonzeros;
    stats.total_elements = mCOO->num_nonzeros;
    // size = data + row indices + col indices + blocks
    stats.memory_footprint = mCOO->num_nonzeros * sizeof(fp_t) + mCOO->num_nonzeros * sizeof(index_t) +
                             mCOO->num_nonzeros * sizeof(index_t) + mCOO->num_blocks * sizeof(block);
    return stats;
}

//handle symetric matrices
// struct mtx_stats mtx_COO_create_from_file(struct mtx_COO *mCOO, size_t row_block_size, size_t col_block_size, FILE *f)
// {
//     char *line = NULL;
//     size_t len = 0;
//     // Parse MatrixMarket header to check for symmetry
//     int is_symmetric = 0;
//     char *header_line = NULL;
    
//     while (getline(&line, &len, f) != -1)
//     {
//         // Look for the MatrixMarket header line
//         if (strncmp(line, "%%MatrixMarket", 14) == 0)
//         {
//             header_line = strdup(line);
//             // Parse the MatrixMarket format: %%MatrixMarket object format field symmetry
//             // Fields we care about: symmetry (5th field)
//             char obj[32], fmt[32], field[32], symmetry[32];
//             if (sscanf(header_line, "%%%%MatrixMarket %31s %31s %31s %31s", obj, fmt, field, symmetry) == 4)
//             {
//                 if (strcmp(symmetry, "symmetric") == 0 || 
//                     strcmp(symmetry, "skew-symmetric") == 0 || 
//                     strcmp(symmetry, "hermitian") == 0)
//                 {
//                     is_symmetric = 1;
//                     //printf("symmetric matrix\n");
//                 }
//             }
//             break;
//         }
//         // Also skip other comment lines
//         if (line[0] != '%')
//         {
//             // This is the matrix dimensions line, rewind conceptually by storing it
//             break;
//         }
//     }
    
//     // If we didn't find matrix dimensions yet, it's in the current 'line'
//     // If we found the MatrixMarket header, read the next non-comment line for dimensions
//     if (header_line == NULL && line[0] != '%')
//     {
//         // 'line' contains the dimensions
//     }
//     else
//     {
//         // Read next non-comment line for dimensions
//         while (getline(&line, &len, f) != -1)
//         {
//             if (line[0] != '%')
//                 break;
//         }
//     }
    
//     // get matrix size
//     size_t orig_num_nonzeros;
//     if (sscanf(line, "%zu %zu %zu", &(mCOO->num_rows), &(mCOO->num_cols), &orig_num_nonzeros) != 3)
//     {
//         printf("Invalid mtx header\n");
//         exit(1);
//     }
    
//     // If symmetric, allocate space for both lower and upper triangle
//     size_t max_nonzeros = orig_num_nonzeros;
//     if (is_symmetric)
//     {
//         // Allocate for potentially doubled size (worst case: no diagonal)
//         max_nonzeros = orig_num_nonzeros * 2;
//     }
    
//     mCOO->row_block_size = row_block_size > 0 ? row_block_size : mCOO->num_rows;
//     mCOO->col_block_size = col_block_size > 0 ? col_block_size : mCOO->num_cols;


//     // allocate matrix
//     struct mtx_MM *mMM = (struct mtx_MM *)malloc(max_nonzeros * sizeof(struct mtx_MM));
//     mCOO->data = (fp_t *)malloc(max_nonzeros * sizeof(fp_t));
//     mCOO->col = (index_t *)malloc(max_nonzeros * sizeof(index_t));
//     mCOO->row = (index_t *)malloc(max_nonzeros * sizeof(index_t));
//     if (!mMM || !mCOO->row || !mCOO->col || !mCOO->data)
//     {
//         printf("COO Allocation failure\n");
//         exit(1);
//     }
//     // read data
//     size_t i = 0;
//     index_t r, c;
//     fp_t val;
//     while (i < max_nonzeros && getline(&line, &len, f) != -1)
//     {
//         int num_elements = sscanf(line, INDEX_FMT " " INDEX_FMT " " FP_SCANF_FMT, &r, &c, &val);
//         if (num_elements < 2)
//             continue; // skip malformed
//         if (num_elements == 2)
//             val = 1.0;
//         r--;
//         c--;
//         mMM[i].row = r;
//         mMM[i].col = c;
//         mMM[i].data = val;
//         i++;
        
//         // If symmetric and off-diagonal, add the transpose
//         if (is_symmetric && r != c && i < max_nonzeros)
//         {
//             mMM[i].row = c;
//             mMM[i].col = r;
//             mMM[i].data = val;
//             i++;
//         }
//     }
//     fclose(f);
//     free(line);
//     if (header_line != NULL)
//         free(header_line);
    
//     // Update actual number of nonzeros
//     mCOO->num_nonzeros = i;
    
//     // Sort
//     qsort(mMM, mCOO->num_nonzeros, sizeof(struct mtx_MM), mtx_COO_compare);
//     // Create blocks
//     block_hash *block_map = NULL;
//     for (size_t i = 0; i < mCOO->num_nonzeros; i++)
//     {
//         size_t brow = mMM[i].row / mCOO->row_block_size;
//         size_t bcol = mMM[i].col / mCOO->col_block_size;

//         block_key_t block_index = {brow, bcol};
//         block_hash *entry = NULL;
//         HASH_FIND(hh, block_map, &block_index, sizeof(block_key_t), entry);
//         if (!entry)
//         {
//             entry = calloc(1, sizeof(block_hash));
//             entry->block_index = block_index;
//             HASH_ADD(hh, block_map, block_index, sizeof(block_key_t), entry);
//             fflush(stdout);
//         }
//         entry->num_nonzeros++;
//     }
//     HASH_SORT(block_map, block_compare);
//     // Move blocks to flat array
//     mCOO->num_blocks = HASH_COUNT(block_map);
//     mCOO->blocks = malloc(mCOO->num_blocks * sizeof(block));
//     block_index_map *block_lookup = NULL;

//     block_hash *b, *tmp;
//     size_t block_i = 0;
//     HASH_ITER(hh, block_map, b, tmp)
//     {
//         mCOO->blocks[block_i].block_index_row = b->block_index.block_index_row;
//         mCOO->blocks[block_i].block_index_col = b->block_index.block_index_col;
//         mCOO->blocks[block_i].num_nonzeros = b->num_nonzeros;
//         mCOO->blocks[block_i].block_offset = 0;

//         block_index_map *map = malloc(sizeof(block_index_map));
//         map->block_index = b->block_index;
//         map->block_id = block_i;
//         HASH_ADD(hh, block_lookup, block_index, sizeof(block_key_t), map);

//         block_i++;
//         HASH_DEL(block_map, b);
//         free(b);
//     }

//     mCOO = compute_block_offsets(mCOO);
//     // reorder elements according to blocks
//     for (size_t i = 0; i < mCOO->num_nonzeros; i++)
//     {
//         // compute block index
//         size_t block_index_row = mMM[i].row / mCOO->row_block_size;
//         size_t block_index_col = mMM[i].col / mCOO->col_block_size;

//         block_key_t block_index = {block_index_row, block_index_col};
//         block_index_map *lookup = NULL;
//         HASH_FIND(hh, block_lookup, &block_index, sizeof(block_key_t), lookup);

//         size_t bidx = lookup->block_id;
//         size_t idx = mCOO->blocks[bidx].block_offset++;
//         mCOO->data[idx] = mMM[i].data;
//         mCOO->row[idx] = mMM[i].row % mCOO->row_block_size;
//         mCOO->col[idx] = mMM[i].col % mCOO->col_block_size;
//     }
//     // fix block offsets
//     for (size_t block_i = 0; block_i < mCOO->num_blocks; block_i++)
//     {
//         mCOO->blocks[block_i].block_offset -= mCOO->blocks[block_i].num_nonzeros;
//     }
//     free(mMM);
//     // Free block index map
//     block_index_map *bi, *tmpi;
//     HASH_ITER(hh, block_lookup, bi, tmpi)
//     {
//         HASH_DEL(block_lookup, bi);
//         free(bi);
//     }
//     struct mtx_stats stats;
//     stats.format = COO;
//     stats.rows = mCOO->num_rows;
//     stats.cols = mCOO->num_cols;
//     stats.blocks = mCOO->num_blocks;
//     stats.nonzero_elements = mCOO->num_nonzeros;
//     stats.total_elements = mCOO->num_nonzeros;
//     // size = data + row indices + col indices + blocks
//     stats.memory_footprint = mCOO->num_nonzeros * sizeof(fp_t) + mCOO->num_nonzeros * sizeof(index_t) +
//                              mCOO->num_nonzeros * sizeof(index_t) + mCOO->num_blocks * sizeof(block);
//     return stats;
// }

int mtx_COO_free(struct mtx_COO *mCOO)
{
    free(mCOO->data);
    free(mCOO->col);
    free(mCOO->row);
    free(mCOO->blocks);

    return 0;
}

struct mtx_stats mtx_CSR_create_from_mtx_COO(struct mtx_CSR *mCSR, struct mtx_COO *mCOO)
{
    mCSR->num_nonzeros = mCOO->num_nonzeros;
    mCSR->num_rows = mCOO->num_rows;
    mCSR->num_cols = mCOO->num_cols;
    mCSR->num_blocks = mCOO->num_blocks;
    mCSR->row_block_size = mCOO->row_block_size;
    mCSR->col_block_size = mCOO->col_block_size;

    mCSR->data = (fp_t *)malloc(mCSR->num_nonzeros * sizeof(fp_t));
    mCSR->col = (index_t *)malloc(mCSR->num_nonzeros * sizeof(index_t));
    mCSR->blocks = (block *)calloc(mCSR->num_blocks, sizeof(block));
    mCSR->rowptr = (size_t *)calloc(mCSR->num_blocks * (mCSR->row_block_size + 1), sizeof(size_t));
    size_t total_rows = 0;
    for (size_t b = 0; b < mCOO->num_blocks; b++)
    {
        mCSR->blocks[b] = mCOO->blocks[b];
        mCSR->rowptr[total_rows] = 0;
        index_t old_r = 0;
        for (size_t i = 0; i < mCSR->blocks[b].num_nonzeros; i++)
        {
            size_t element_index = mCSR->blocks[b].block_offset + i;
            mCSR->data[element_index] = mCOO->data[element_index];
            mCSR->col[element_index] = mCOO->col[element_index];
            index_t r = mCOO->row[element_index];
            while (old_r < r)
            {
                total_rows++;
                mCSR->rowptr[total_rows] = i;
                old_r++;
            }
        }
        total_rows++;
        mCSR->rowptr[total_rows] = mCSR->blocks[b].num_nonzeros;
        total_rows++;
    }
    struct mtx_stats stats;
    stats.format = CSR;
    stats.rows = mCSR->num_rows;
    stats.cols = mCSR->num_cols;
    stats.blocks = mCSR->num_blocks;
    stats.nonzero_elements = mCSR->num_nonzeros;
    stats.total_elements = mCSR->num_nonzeros;
    // size = data + rowptrs + col indices + blocks
    stats.memory_footprint = mCSR->num_nonzeros * sizeof(fp_t) +
                             mCSR->num_blocks * (mCSR->row_block_size + 1) * sizeof(size_t) +
                             mCSR->num_nonzeros * sizeof(index_t) + mCOO->num_blocks * sizeof(block);
    return stats;
}

int mtx_CSR_free(struct mtx_CSR *mCSR)
{
    free(mCSR->data);
    free(mCSR->col);
    free(mCSR->rowptr);
    free(mCSR->blocks);

    return 0;
}

struct mtx_stats mtx_ELL_create_from_mtx_CSR(struct mtx_ELL *mELL, struct mtx_CSR *mCSR)
{
    mELL->num_nonzeros = mCSR->num_nonzeros;
    mELL->num_rows = mCSR->num_rows;
    mELL->num_cols = mCSR->num_cols;
    mELL->num_blocks = mCSR->num_blocks;
    mELL->row_block_size = mCSR->row_block_size;
    mELL->col_block_size = mCSR->col_block_size;
    mELL->blocks = (block *)calloc(mELL->num_blocks, sizeof(block));
    size_t ri = 0;
    size_t total_elements = 0;
    // find number of elements in row for each block
    for (size_t b = 0; b < mCSR->num_blocks; b++)
    {
        mELL->blocks[b] = mCSR->blocks[b];
        mELL->blocks[b].num_elementsinrow = 0;
        mELL->blocks[b].block_offset = total_elements;
        while (mCSR->rowptr[ri] < mELL->blocks[b].num_nonzeros)
        {
            if (mELL->blocks[b].num_elementsinrow < mCSR->rowptr[ri + 1] - mCSR->rowptr[ri])
                mELL->blocks[b].num_elementsinrow = mCSR->rowptr[ri + 1] - mCSR->rowptr[ri];
            ri++;
        }
        total_elements += mELL->row_block_size * mELL->blocks[b].num_elementsinrow;
        ri++;
    }
    mELL->num_elements = total_elements;
    mELL->data = (fp_t *)calloc(mELL->num_elements, sizeof(fp_t));
    mELL->col = (index_t *)calloc(mELL->num_elements, sizeof(index_t));
    mELL->colR = (index_t *)calloc(mELL->num_elements, sizeof(index_t));

    ri = 0;
    // copy data
    // row-major order
    // for (size_t b = 0; b < mELL->num_blocks; b++)
    // {
    //     size_t block_row = 0;
    //     while (mCSR->rowptr[ri] < mELL->blocks[b].num_nonzeros)
    //     {
    //         for (size_t i = mCSR->rowptr[ri]; i < mCSR->rowptr[ri + 1]; i++)
    //         {
    //             size_t element_index_csr = mCSR->blocks[b].block_offset + i;
    //             size_t element_index_ell = mELL->blocks[b].block_offset + block_row *
    //             mELL->blocks[b].num_elementsinrow + (i - mCSR->rowptr[ri]); mELL->data[element_index_ell] =
    //             mCSR->data[element_index_csr]; mELL->col[element_index_ell] = mCSR->col[element_index_csr];
    //         }
    //         ri++;
    //         block_row++;
    //     }
    //     ri++;
    // }
    // column-major order
    for (size_t b = 0; b < mELL->num_blocks; b++)
    {
        size_t block_col = 0;
        while (mCSR->rowptr[ri] < mELL->blocks[b].num_nonzeros)
        {
            for (size_t i = mCSR->rowptr[ri]; i < mCSR->rowptr[ri + 1]; i++)
            {
                size_t element_index_csr = mCSR->blocks[b].block_offset + i;
                size_t element_index_ell =
                    mELL->blocks[b].block_offset + (i - mCSR->rowptr[ri]) * mELL->row_block_size + block_col;
                mELL->data[element_index_ell] = mCSR->data[element_index_csr];
                mELL->col[element_index_ell] = mCSR->col[element_index_csr];
            }
            ri++;
            block_col++;
        }
        ri++;
    }

    for (size_t block_i = 0; block_i < mELL->num_blocks; block_i++)
    {
        const size_t offset = mELL->blocks[block_i].block_offset;
        const size_t ncols = mELL->blocks[block_i].num_elementsinrow;
        for (size_t i = 0; i < ncols; i++)
        {
            const size_t tmp = offset + i * mELL->row_block_size;
            for (size_t r = 0; r < mELL->row_block_size; r++)
            {
                const size_t element_index =  tmp + r;
                mELL->colR[element_index]=r;
            }
        }
    }
    struct mtx_stats stats;
    stats.format = ELL;
    stats.rows = mELL->num_rows;
    stats.cols = mELL->num_cols;
    stats.blocks = mELL->num_blocks;
    stats.nonzero_elements = mELL->num_nonzeros;
    stats.total_elements = mELL->num_elements;
    // size = data + col indices + blocks
    stats.memory_footprint =
        mELL->num_elements * sizeof(fp_t) + mELL->num_elements * sizeof(index_t) + mELL->num_blocks * sizeof(block);
    return stats;
}

int mtx_ELL_free(struct mtx_ELL *mELL)
{
    free(mELL->col);
    free(mELL->data);
    free(mELL->blocks);

    return 0;
}

int mtx_ECSR_create_from_mtx_CSR(struct mtx_ECSR *mECSR, struct mtx_CSR *mCSR)
{
    mECSR->num_nonzeros = mCSR->num_nonzeros;
    mECSR->num_rows = mCSR->num_rows;
    mECSR->num_cols = mCSR->num_cols;
    mECSR->num_blocks = mCSR->num_blocks;
    mECSR->row_block_size = mCSR->row_block_size;
    mECSR->col_block_size = mCSR->col_block_size;
    mECSR->blocks = (block *)calloc(mECSR->num_blocks, sizeof(block));
    size_t ri = 0;
    size_t total_elements = 0;
    for (size_t b = 0; b < mCSR->num_blocks; b++)
    {
        size_t block_rows = 0;
        mECSR->blocks[b] = mCSR->blocks[b];
        mECSR->blocks[b].num_elementsinrow = 0;
        mECSR->blocks[b].block_offset = total_elements;
        while (mCSR->rowptr[ri] < mCSR->blocks[b].num_nonzeros)
        {
            if (mCSR->rowptr[ri] < mCSR->rowptr[ri + 1])
            {
                size_t first_element = mCSR->col[mCSR->blocks[b].block_offset + mCSR->rowptr[ri]];
                size_t last_element = mCSR->col[mCSR->blocks[b].block_offset + mCSR->rowptr[ri + 1] - 1];

                if (mECSR->blocks[b].num_elementsinrow < last_element - first_element + 1)
                    mECSR->blocks[b].num_elementsinrow = last_element - first_element + 1;
                block_rows++;
            }
            ri++;
        }
        total_elements += block_rows * mECSR->blocks[b].num_elementsinrow;
        ri++;
    }
    mECSR->num_elements = total_elements;
    mECSR->data = (fp_t *)calloc(mECSR->num_elements, sizeof(fp_t));
    mECSR->rowptr = (size_t *)calloc(mECSR->num_blocks * (mECSR->row_block_size + 1), sizeof(size_t));
    mECSR->col = (index_t *)calloc(mECSR->num_blocks * (mECSR->row_block_size + 1), sizeof(index_t));
    ri = 0;
    for (size_t b = 0; b < mECSR->num_blocks; b++)
    {
        size_t block_row = 0;
        mECSR->rowptr[ri] = 0;
        while (mCSR->rowptr[ri] < mCSR->blocks[b].num_nonzeros)
        {
            for (size_t i = mCSR->rowptr[ri]; i < mCSR->rowptr[ri + 1]; i++)
            {
                size_t element_index_csr = mCSR->blocks[b].block_offset + i;
                size_t element_index_ecsr =
                    mECSR->blocks[b].block_offset + block_row * mECSR->blocks[b].num_elementsinrow +
                    mCSR->col[element_index_csr] - mCSR->col[mCSR->blocks[b].block_offset + mCSR->rowptr[ri]];
                mECSR->data[element_index_ecsr] = mCSR->data[element_index_csr];
            }
            if (mCSR->rowptr[ri] < mCSR->rowptr[ri + 1])
            {
                mECSR->rowptr[ri + 1] = mECSR->rowptr[ri] + mECSR->blocks[b].num_elementsinrow;
                block_row++;
                mECSR->col[ri] = mCSR->col[mCSR->blocks[b].block_offset + mCSR->rowptr[ri]];
            }
            else
            {
                mECSR->rowptr[ri + 1] = mECSR->rowptr[ri];
            }
            ri++;
        }
        ri++;
    }
    return 0;
}

int mtx_ECSR_free(struct mtx_ECSR *mECSR)
{
    free(mECSR->data);
    free(mECSR->blocks);
    free(mECSR->rowptr);
    free(mECSR->col);

    return 0;
}

struct mtx_stats mtx_DIA_create_from_mtx_COO(struct mtx_DIA *mDIA, struct mtx_COO *mCOO)
{
    mDIA->num_nonzeros = mCOO->num_nonzeros;
    mDIA->num_rows = mCOO->num_rows;
    mDIA->num_cols = mCOO->num_cols;
    mDIA->num_blocks = mCOO->num_blocks;
    mDIA->row_block_size = mCOO->row_block_size;
    mDIA->col_block_size = mCOO->col_block_size;

    mDIA->blocks = (block *)calloc(mDIA->num_blocks, sizeof(block));
    mDIA->data_blocks = (struct mtx_DIA_block *)calloc(mDIA->num_blocks, sizeof(struct mtx_DIA_block));

    size_t *block_num_diagonals = (size_t *)calloc(mCOO->num_blocks, sizeof(size_t));
    size_t total_diagonal_floats = 0;
    size_t total_diagonal_floats_wO = 0;

    // Step 1: Precompute number of diagonals per block and total memory required
    for (size_t i = 0; i < mCOO->num_blocks; i++) {
        size_t block_row_size = mCOO->row_block_size;
        size_t block_col_size = mCOO->col_block_size;
        size_t num_possible_diagonals = block_row_size + block_col_size - 1;
        size_t *possible_diagonals = (size_t *)calloc(num_possible_diagonals, sizeof(size_t));
        size_t num_diagonals = 0;

        for (size_t j = 0; j < mCOO->blocks[i].num_nonzeros; j++) {
            const size_t element_index = mCOO->blocks[i].block_offset + j;
            const size_t row = mCOO->row[element_index] % block_row_size;
            const size_t col = mCOO->col[element_index] % block_col_size;
            const size_t diagonal = col - row;
            const size_t diag_idx = diagonal + block_row_size - 1;
            if (possible_diagonals[diag_idx] == 0) {
                possible_diagonals[diag_idx] = 1;
                num_diagonals++;
            }
        }

        block_num_diagonals[i] = num_diagonals;
        total_diagonal_floats += num_diagonals * block_row_size;

        free(possible_diagonals);
    }
    total_diagonal_floats_wO = total_diagonal_floats;
    // Step 2: Allocate single contiguous memory for all block data
    mDIA->global_data = (fp_t *)calloc(total_diagonal_floats, sizeof(fp_t));
    size_t global_offset = 0;

    // Step 3: Populate per-block metadata and assign slices of global_data
    for (size_t i = 0; i < mCOO->num_blocks; i++) {
        mDIA->blocks[i] = mCOO->blocks[i];

        const size_t block_row_size = mCOO->row_block_size;
        const size_t block_col_size = mCOO->col_block_size;
        const size_t num_possible_diagonals = block_row_size + block_col_size - 1;

        size_t *possible_diagonals = (size_t *)calloc(num_possible_diagonals, sizeof(size_t));
        size_t *diagonals_to_data = (size_t *)calloc(num_possible_diagonals, sizeof(size_t));

        // Mark used diagonals
        for (size_t j = 0; j < mCOO->blocks[i].num_nonzeros; j++) {
            const size_t element_index = mCOO->blocks[i].block_offset + j;
            const size_t row = mCOO->row[element_index] % block_row_size;
            const size_t col = mCOO->col[element_index] % block_col_size;
            const size_t diagonal = col - row;
            possible_diagonals[diagonal + block_row_size - 1] = 1;
        }

        // Allocate and fill offset array
        size_t num_diagonals = block_num_diagonals[i];
        mDIA->data_blocks[i].num_diagonals = num_diagonals;
        mDIA->data_blocks[i].longest_diagonal = block_row_size;
        mDIA->data_blocks[i].offsets = (int *)calloc(num_diagonals, sizeof(int));

        mDIA->data_blocks[i].data = &mDIA->global_data[global_offset];
        global_offset += num_diagonals * block_row_size;

        size_t insert_idx = 0;
        for (size_t j = 0; j < num_possible_diagonals; j++) {
            if (possible_diagonals[j] == 1) {
                diagonals_to_data[j] = insert_idx;
                mDIA->data_blocks[i].offsets[insert_idx] = (int)j - (int)block_row_size + 1;
                total_diagonal_floats_wO-=abs(mDIA->data_blocks[i].offsets[insert_idx]);
                insert_idx++;
            }
        }

        // Fill diagonal data
        for (size_t j = 0; j < mCOO->blocks[i].num_nonzeros; j++) {
            const size_t element_index = mCOO->blocks[i].block_offset + j;
            const size_t row = mCOO->row[element_index] % block_row_size;
            const size_t col = mCOO->col[element_index] % block_col_size;
            const fp_t value = mCOO->data[element_index];
            const size_t diagonal = col - row;
            const size_t diag_idx = diagonal + block_row_size - 1;

            const int offset_val = mDIA->data_blocks[i].offsets[diagonals_to_data[diag_idx]];
            const size_t col_offset = offset_val <= 0 ? 0 : offset_val;

            const size_t data_idx = diagonals_to_data[diag_idx] * block_row_size + (col - col_offset);
            mDIA->data_blocks[i].data[data_idx] = value;
        }

        free(possible_diagonals);
        free(diagonals_to_data);
    }
    // Return stats
    struct mtx_stats stats;
    stats.format = DIA;
    stats.rows = mCOO->num_rows;
    stats.cols = mCOO->num_cols;
    stats.blocks = mCOO->num_blocks;
    stats.nonzero_elements = mCOO->num_nonzeros;
    stats.total_elements = total_diagonal_floats;
    stats.total_elements_wT = total_diagonal_floats_wO;
    stats.memory_footprint =
        total_diagonal_floats * sizeof(fp_t) +
        mCOO->num_blocks * sizeof(block) +
        mCOO->num_blocks * sizeof(struct mtx_DIA_block) +
        mCOO->num_blocks * sizeof(int *) + // for offsets
        mCOO->num_blocks * sizeof(int) * block_num_diagonals[0]; // rough estimate

    free(block_num_diagonals);
    return stats;
}

/* OLD PER BLOCK
struct mtx_stats mtx_DIA_create_from_mtx_COO(struct mtx_DIA *mDIA, struct mtx_COO *mCOO)
{
    mDIA->num_nonzeros = mCOO->num_nonzeros;
    mDIA->num_rows = mCOO->num_rows;
    mDIA->num_cols = mCOO->num_cols;
    mDIA->num_blocks = mCOO->num_blocks;
    mDIA->row_block_size = mCOO->row_block_size;
    mDIA->col_block_size = mCOO->col_block_size;
    mDIA->blocks = (block *)calloc(mDIA->num_blocks, sizeof(block));
    mDIA->data_blocks = (struct mtx_DIA_block *)calloc(mDIA->num_blocks, sizeof(struct mtx_DIA_block));

    for (size_t i = 0; i < mCOO->num_blocks; i++)
    {
        mDIA->blocks[i] = mCOO->blocks[i];

        size_t block_row_size = mCOO->row_block_size;
        size_t block_col_size = mCOO->col_block_size;
        size_t num_possible_diagonals = block_row_size + block_col_size - 1;
        size_t *possible_diagonals = (size_t *)calloc(num_possible_diagonals, sizeof(size_t));
        size_t *diagonals_to_data = (size_t *)calloc(num_possible_diagonals, sizeof(size_t));

        size_t num_diagonals = 0;
        size_t max_col = 0;
        for (size_t j = 0; j < mCOO->blocks[i].num_nonzeros; j++)
        {
            const size_t element_index = mCOO->blocks[i].block_offset + j;
            const size_t row = mCOO->row[element_index] % mCOO->row_block_size;
            const size_t col = mCOO->col[element_index] % mCOO->col_block_size;
            max_col = col > max_col ? col : max_col;
            const size_t diagonal = col - row;

            if (possible_diagonals[diagonal + block_row_size - 1] == 0)
            {
                possible_diagonals[diagonal + block_row_size - 1] = 1;
                num_diagonals++;
            }
        }

        mDIA->data_blocks[i].longest_diagonal = mCOO->row_block_size;
        mDIA->data_blocks[i].num_diagonals = num_diagonals;
        mDIA->data_blocks[i].offsets = (int *)calloc(num_diagonals, sizeof(int));
        mDIA->data_blocks[i].data = (fp_t *)calloc(num_diagonals * mDIA->data_blocks[i].longest_diagonal, sizeof(fp_t));

        size_t insert_idx = 0;
        for (size_t j = 0; j < num_possible_diagonals; j++)
        {
            if (possible_diagonals[j] == 1)
            {
                diagonals_to_data[j] = insert_idx;
                mDIA->data_blocks[i].offsets[insert_idx++] = (int)j - (int)block_row_size + 1;
            }
        }

        for (size_t j = 0; j < mCOO->blocks[i].num_nonzeros; j++)
        {
            const size_t element_index = mCOO->blocks[i].block_offset + j;
            const size_t row = mCOO->row[element_index] % mCOO->row_block_size;
            const size_t col = mCOO->col[element_index] % mCOO->col_block_size;
            const size_t diagonal = col - row;
            const fp_t value = mCOO->data[element_index];

            const size_t diagonal_idx = diagonal + block_row_size - 1;

            const size_t column_offset = mDIA->data_blocks[i].offsets[diagonals_to_data[diagonal_idx]] <= 0
                                             ? 0
                                             : mDIA->data_blocks[i].offsets[diagonals_to_data[diagonal_idx]];

            const size_t data_idx =
                diagonals_to_data[diagonal_idx] * mDIA->data_blocks[i].longest_diagonal + (col - column_offset);
            mDIA->data_blocks[i].data[data_idx] = value;
        }

        free(possible_diagonals);
        free(diagonals_to_data);
    }

    struct mtx_stats stats;
    stats.format = DIA;
    stats.rows = mCOO->num_rows;
    stats.cols = mCOO->num_cols;
    stats.blocks = mCOO->num_blocks;
    stats.nonzero_elements = mCOO->num_nonzeros;
    stats.total_elements = mCOO->num_nonzeros;
    // size = data + row indices + col indices + blocks
    stats.memory_footprint = mCOO->num_nonzeros * sizeof(fp_t) + mCOO->num_nonzeros * sizeof(size_t) +
                             mCOO->num_nonzeros * sizeof(size_t) + mCOO->num_blocks * sizeof(block);
    return stats;
}
*/
int mtx_DIA_free(struct mtx_DIA *mDIA)
{
    for (size_t i = 0; i < mDIA->num_blocks; ++i)
    {
        free(mDIA->data_blocks[i].offsets);
        //free(mDIA->data_blocks[i].data);
    }
    free(mDIA->data_blocks);
    free(mDIA->blocks);

    return 0;
}
void print_matrix_coo(struct mtx_COO m)
{
    printf("COO Matrix contents by blocks:\n");
    for (size_t block_i = 0; block_i < m.num_blocks; block_i++)
    {
        printf("NNZ in block: %zu\n", m.blocks[block_i].num_nonzeros);
        for (size_t i = 0; i < m.blocks[block_i].num_nonzeros; i++)
        {
            size_t element_index = m.blocks[block_i].block_offset + i;
            printf("%zu %zu " INDEX_FMT " " INDEX_FMT " %f\n", m.blocks[block_i].block_index_row,
                   m.blocks[block_i].block_index_col, m.row[element_index], m.col[element_index],
                   m.data[element_index]);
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
        size_t ri_b = 0;
        while (m.rowptr[ri] < m.blocks[block_i].num_nonzeros)
        {
            for (size_t i = m.rowptr[ri]; i < m.rowptr[ri + 1]; i++)
            {
                size_t element_index = m.blocks[block_i].block_offset + i;
                printf("%zu %zu %zu " INDEX_FMT " %f\n", m.blocks[block_i].block_index_row,
                       m.blocks[block_i].block_index_col, ri_b, m.col[element_index], m.data[element_index]);
            }
            ri++;
            ri_b++;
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
            // printf("NNZ: %zu\n", m.blocks[block_i].num_nonzeros);
            // printf("NNZ/NER: %zu\n", m.blocks[block_i].num_nonzeros/m.blocks[block_i].num_elementsinrow);
            //  row-major order
            //  for (size_t i = 0; i < m.blocks[block_i].num_elementsinrow; i++)
            //  {
            //      size_t element_index = m.blocks[block_i].block_offset + r * m.blocks[block_i].num_elementsinrow + i;
            //      printf("%zu %zu %zu %zu %f\n", m.blocks[block_i].block_index_row, m.blocks[block_i].block_index_col,
            //      r, m.col[element_index], m.data[element_index]);
            //  }
            //  column-major order
            for (size_t i = 0; i < m.blocks[block_i].num_elementsinrow; i++)
            {
                size_t element_index = i * m.row_block_size + m.blocks[block_i].block_offset + r;
                printf("%zu %zu %zu " INDEX_FMT " %f\n", m.blocks[block_i].block_index_row,
                       m.blocks[block_i].block_index_col, r, m.col[element_index], m.data[element_index]);
            }
        }
        printf("\n");
    }
}

void print_stats(struct mtx_stats stats)
{
    printf("%-8s %10zu %10zu %10zu %10zu %10zu %10.3f %10zu %10d %10.4f %15ld %10.4f\n", str_spmv_format[stats.format],
           stats.rows, stats.cols, stats.blocks, stats.total_elements, stats.nonzero_elements, ((double)stats.memory_footprint)/(1024*1024),
           stats.flops, stats.iterations, stats.time, stats.cycles, stats.result);
}