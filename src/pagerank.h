#ifdef __cplusplus

extern "C"
{

#endif

#ifndef PAGERANK
#define PAGERANK
#include "fp_type.h"
#include "mtx_sparse.h"
#include "spMv.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>

    fp_t *compute_pagerank(matrix spM, size_t n_pages, unsigned int max_iterations, struct mtx_stats *stats);
    double timestamp();

#endif

#ifdef __cplusplus
}

#endif