#include "pagerank.h"
#include <time.h>

// RISC-V cycle counter not working
unsigned long read_cycles(void)
{
    unsigned long cycles;
#ifdef rvv
// asm volatile ("csrrs %0, 0xc00, x0" : "=r" (cycles) );
#endif
    cycles = clock();
    return cycles;
}

fp_t *damp_pagerank(fp_t *v, size_t n_pages, fp_t dampingFactor)
{
    for (size_t i = 0; i < n_pages; i++)
    {
        v[i] = dampingFactor * v[i] + (1.0 - dampingFactor) / n_pages;
    }
    return v;
}

int check_convergence(fp_t *v1, fp_t *v2, size_t n_pages, double epsilon)
{
    double sum = 0.0;
    for (size_t i = 0; i < n_pages; i++)
    {
        sum += fabs(v1[i] - v2[i]);
    }
    if (sum < epsilon)
        return 1;
    return 0;
}

double timestamp()
{
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return (double)tv.tv_sec + (double)tv.tv_usec / 1000000.0;
}

void print_p(fp_t *pagerank, fp_t *new_pagerank, size_t n)
{
    for (size_t i = 0; i < n; i++)
    {
        printf("%f %f\n", pagerank[i], new_pagerank[i]);
    }
    printf("\n");
}

fp_t *compute_pagerank(matrix spM, size_t n_pages, unsigned int max_iterations, struct mtx_stats *stats)
{
    fp_t *pagerank = (fp_t *)calloc(n_pages, sizeof(fp_t));
    if(pagerank == NULL)
    {
        printf("pagerank Memory allocation failed");
        exit(1);
    }
    fp_t *new_pagerank = (fp_t *)calloc(n_pages, sizeof(fp_t));
    if(new_pagerank == NULL)
    {
        printf("new_pagerank Memory allocation failed");
        exit(1);
    }
    //fp_t *temp_pagerank;
    //fp_t damping_factor = 0.85;
    //double epsilon = 0.0001;
    unsigned int iterations = 1;
    fp_t average_time = 0.0;
    unsigned long average_cycles = 0;

    // Initialize pagerank values
    for (size_t i = 0; i < n_pages; i++)
    {
#if DEBUG
        new_pagerank[i] = 0.0;
        pagerank[i] = i;
#else
        pagerank[i] = 1.0 / n_pages;
#endif
    }
    // R(t+1)=dMR(t)+(1-d)e/n*1
    // Iterate until convergence

#if DEBUG
    spMv(spM, pagerank, new_pagerank);
    print_p(pagerank, new_pagerank, n_pages);
#else
    for (;;)
    {
        memset(new_pagerank, 0, n_pages * sizeof(fp_t));
        double start = timestamp();
        unsigned long cycles_start = read_cycles();
        new_pagerank = spMv(spM, pagerank, new_pagerank);
        unsigned long cycles_stop = read_cycles();
        double stop = timestamp();
        average_time += (stop - start);
        average_cycles += (cycles_stop - cycles_start);
        //DISABLED pagerank
        //new_pagerank = damp_pagerank(new_pagerank, n_pages, damping_factor);
        //Uncomment if you want pagerank
        //temp_pagerank = pagerank;
        //pagerank = new_pagerank;
        //new_pagerank = temp_pagerank;

        //if (check_convergence(pagerank, new_pagerank, n_pages, epsilon) || iterations >= max_iterations)
        if (iterations >= max_iterations)
            break;
        iterations++;
    }
    stats->iterations = iterations;
    stats->time = average_time;
    stats->cycles = average_cycles;
    stats->flops = get_flops_spMv(*stats);
#endif
    // printf("Iterations: %d Average time: %f\n", iterations, average_time / iterations);
    //  Free memory
    //Uncomment if you want pagerank
    //free(new_pagerank);
    //return pagerank;
    free(pagerank);
    return new_pagerank;
}