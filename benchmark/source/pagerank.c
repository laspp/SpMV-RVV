#include "pagerank.h"
#include "debug.h"
#include <time.h>
#define ITERS 10

// RISC-V cycle counter
#ifdef arm
unsigned long read_cycles(void)
{
  unsigned long cycles;
  //asm volatile ("csrrs %0, 0xc00, x0" : "=r" (cycles) );
  // __asm__ __volatile__("mrs %0, cntvct_el0" : "=r"(r));
  __asm__ __volatile__("mrs %0, pmccntr_el0" : "=r"(cycles));
  return cycles;
}
#endif 



double *damp_pagerank(double *v, size_t n_pages, double dampingFactor)
{
    for (size_t i = 0; i < n_pages; i++)
    {
        v[i] = dampingFactor * v[i] + (1.0 - dampingFactor) / n_pages;
    }
    return v;
}

int check_convergence(double *v1, double *v2, size_t n_pages, double epsilon)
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

void print_p(double *pagerank, double *new_pagerank, size_t n)
{
    for (size_t i = 0; i < n; i++)
    {
        printf("%f %f\n", pagerank[i], new_pagerank[i]);
    }
    printf("\n");
}

double *compute_pagerank(matrix spM, size_t n_pages)
{
    double *pagerank = (double *)calloc(n_pages ,sizeof(double));
    double *new_pagerank = (double *)calloc(n_pages ,sizeof(double));
    double *temp_pagerank;
    double damping_factor = 0.85;
    double epsilon = 0.0001;
    int iterations = 1;
    double average_time = 0.0;

    // Initialize pagerank values
    for (size_t i = 0; i < n_pages; i++)
    {   
        #if DEBUG
        new_pagerank[i] = 0.0;
        pagerank[i] = i + 1;
        #else
        pagerank[i] = 1.0 / n_pages;
        #endif
    }
    // R(t+1)=dMR(t)+(1-d)e/n*1
    // Iterate until convergence


    #if DEBUG
    spMv(spM, pagerank, new_pagerank);
    
    for (size_t i = 0; i <= ITERS; i++)
    {
        long start = read_cycles();
        spMv(spM, pagerank, new_pagerank);
        long stop = read_cycles();
        average_time += (stop-start);
    }
    
    printf("Average time: %f\n", average_time/ITERS);

    /*double start=timestamp();
    spMv(spM, pagerank, new_pagerank);
    double stop=timestamp();
    average_time += (stop-start);*/
    #else 
    for (;;)
    {   
        memset(new_pagerank, 0, n_pages * sizeof(double));
        double start=timestamp();
        new_pagerank = spMv(spM, pagerank, new_pagerank);
        double stop=timestamp();
        average_time += (stop-start);
        new_pagerank = damp_pagerank(new_pagerank, n_pages, damping_factor);
        temp_pagerank = pagerank;
        pagerank = new_pagerank;
        new_pagerank = temp_pagerank;

        if (check_convergence(pagerank, new_pagerank, n_pages, epsilon))
            break;
        iterations++;
        
    }
    #endif
    printf("Iterations: %d Average time: %f\n", iterations, average_time/iterations);
    // Free memory
    free(pagerank);
    return new_pagerank;
}