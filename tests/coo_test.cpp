#include <gtest/gtest.h>

extern "C"
{
#include "mtx_sparse.h"
#include "spMv.h"
}

TEST(COO_test, example_test)
{
    const char *example_coo = "5 4 8\n"
                              "1 1 1\n"
                              "1 3 2\n"
                              "2 2 3\n"
                              "4 1 4\n"
                              "4 2 5\n"
                              "5 2 6\n"
                              "5 3 7\n"
                              "5 4 8\n";

    struct mtx_COO mCOO;
    FILE *f = fmemopen((void *)example_coo, strlen(example_coo), "r");

    mtx_COO_create_from_file(&mCOO, 0, 0, f);

    ASSERT_EQ(mCOO.num_nonzeros, 8);
    ASSERT_EQ(mCOO.num_rows, 5);
    ASSERT_EQ(mCOO.num_cols, 4);

    mtx_COO_free(&mCOO);
}

TEST(COO_spMv, small_matrix_no_block)
{
    const char *small_matrix = "4 4 8\n"
                               "1 3 1.0\n"
                               "1 4 .5\n"
                               "2 1 .3333333333\n"
                               "3 1 .3333333333\n"
                               "3 2 .5\n"
                               "3 4 .5\n"
                               "4 1 .3333333333\n"
                               "4 2 .5\n";

    struct mtx_COO mCOO;
    FILE *f = fmemopen((void *)small_matrix, strlen(small_matrix), "r");
    mtx_COO_create_from_file(&mCOO, 0, 0, f);
    double v_in[] = {1.0, 1.0, 1.0, 1.0};
    double v_out[] = {0.0, 0.0, 0.0, 0.0};
    double true_result[] = {1.5, .3333333333, 1 + .3333333333, 0.5 + .3333333333};

    ASSERT_EQ(mCOO.num_nonzeros, 8);
    ASSERT_EQ(mCOO.row_block_size, 4);
    ASSERT_EQ(mCOO.col_block_size, 4);
    ASSERT_EQ(mCOO.num_blocks, 1);
    ASSERT_EQ(mCOO.num_rows, 4);
    ASSERT_EQ(mCOO.num_cols, 4);
    spMv_coo(mCOO, v_in, v_out);
    for (size_t i = 0; i < mCOO.num_rows; i++)
    {
        ASSERT_DOUBLE_EQ(v_out[i], true_result[i]);
    }
    mtx_COO_free(&mCOO);
}

TEST(COO_spMv, small_matrix_2x2_block)
{
    const char *small_matrix = "4 4 8\n"
                               "1 3 1.0\n"
                               "1 4 .5\n"
                               "2 1 .3333333333\n"
                               "3 1 .3333333333\n"
                               "3 2 .5\n"
                               "3 4 .5\n"
                               "4 1 .3333333333\n"
                               "4 2 .5\n";

    struct mtx_COO mCOO;
    FILE *f = fmemopen((void *)small_matrix, strlen(small_matrix), "r");
    mtx_COO_create_from_file(&mCOO, 2, 2, f);
    double v_in[] = {1.0, 1.0, 1.0, 1.0};
    double v_out[] = {0.0, 0.0, 0.0, 0.0};
    double true_result[] = {1.5, .3333333333, 1 + .3333333333, 0.5 + .3333333333};
    spMv_coo(mCOO, v_in, v_out);

    ASSERT_EQ(mCOO.num_nonzeros, 8);
    ASSERT_EQ(mCOO.num_rows, 4);
    ASSERT_EQ(mCOO.num_cols, 4);
    ASSERT_EQ(mCOO.row_block_size, 2);
    ASSERT_EQ(mCOO.col_block_size, 2);
    ASSERT_EQ(mCOO.num_blocks, 4);

    for (size_t i = 0; i < mCOO.num_rows; i++)
    {
        ASSERT_DOUBLE_EQ(v_out[i], true_result[i]);
    }

    mtx_COO_free(&mCOO);
}

TEST(COO_spMv, small_matrix_3x3_block)
{
    const char *small_matrix = "4 4 8\n"
                               "1 3 1.0\n"
                               "1 4 .5\n"
                               "2 1 .3333333333\n"
                               "3 1 .3333333333\n"
                               "3 2 .5\n"
                               "3 4 .5\n"
                               "4 1 .3333333333\n"
                               "4 2 .5\n";

    struct mtx_COO mCOO;
    FILE *f = fmemopen((void *)small_matrix, strlen(small_matrix), "r");
    mtx_COO_create_from_file(&mCOO, 3, 3, f);
    double v_in[] = {1.0, 1.0, 1.0, 1.0};
    double v_out[] = {0.0, 0.0, 0.0, 0.0};
    double true_result[] = {1.5, .3333333333, 1 + .3333333333, 0.5 + .3333333333};
    spMv_coo(mCOO, v_in, v_out);

    ASSERT_EQ(mCOO.num_nonzeros, 8);
    ASSERT_EQ(mCOO.num_rows, 4);
    ASSERT_EQ(mCOO.num_cols, 4);
    ASSERT_EQ(mCOO.row_block_size, 3);
    ASSERT_EQ(mCOO.col_block_size, 3);
    ASSERT_EQ(mCOO.num_blocks, 3);

    for (size_t i = 0; i < mCOO.num_rows; i++)
    {
        ASSERT_DOUBLE_EQ(v_out[i], true_result[i]);
    }

    mtx_COO_free(&mCOO);
}

TEST(COO_spMv, small_matrix_3x5_block)
{
    const char *small_matrix = "4 4 8\n"
                               "1 3 1.0\n"
                               "1 4 .5\n"
                               "2 1 .3333333333\n"
                               "3 1 .3333333333\n"
                               "3 2 .5\n"
                               "3 4 .5\n"
                               "4 1 .3333333333\n"
                               "4 2 .5\n";

    struct mtx_COO mCOO;
    FILE *f = fmemopen((void *)small_matrix, strlen(small_matrix), "r");
    mtx_COO_create_from_file(&mCOO, 3, 5, f);
    double v_in[] = {1.0, 1.0, 1.0, 1.0};
    double v_out[] = {0.0, 0.0, 0.0, 0.0};
    double true_result[] = {1.5, .3333333333, 1 + .3333333333, 0.5 + .3333333333};
    spMv_coo(mCOO, v_in, v_out);

    ASSERT_EQ(mCOO.num_nonzeros, 8);
    ASSERT_EQ(mCOO.num_rows, 4);
    ASSERT_EQ(mCOO.num_cols, 4);
    ASSERT_EQ(mCOO.row_block_size, 3);
    ASSERT_EQ(mCOO.col_block_size, 5);
    ASSERT_EQ(mCOO.num_blocks, 2);

    for (size_t i = 0; i < mCOO.num_rows; i++)
    {
        ASSERT_DOUBLE_EQ(v_out[i], true_result[i]);
    }

    mtx_COO_free(&mCOO);
}