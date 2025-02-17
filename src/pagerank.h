#ifdef __cplusplus

extern "C"
{

#endif

#ifndef PAGERANK
#define PAGERANK
#include <stdio.h>
#include <stdlib.h>
#include <sys/time.h>
#include <math.h>
#include <string.h>
#include "mtx_sparse.h"
#include "spMv.h"

double *compute_pagerank(matrix spM, size_t n_pages, unsigned int max_iterations, struct mtx_stats *stats);

#endif

#ifdef __cplusplus
}

#endif