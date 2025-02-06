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

    mtx_COO_create_from_file(&mCOO, 1, 1, f);

    ASSERT_EQ(mCOO.num_nonzeros, 8);
    ASSERT_EQ(mCOO.num_rows, 5);
    ASSERT_EQ(mCOO.num_cols, 4);

    mtx_COO_free(&mCOO);
}