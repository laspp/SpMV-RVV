# EPAC-benchmark 


Benchmarking sparse matrices on EPAC.


## Code organization 

- ./build - run scripts and executables  
- ./data - test data sests 
- ./src - source files

## Build

To build for x86 architecture
```
$ make x86 
```

To build for riscv vector extension
```
$ make riscv64
```

## Run

To run the bechmark on x86
```
$ ./build/run_x86.sh
```

To run the benchmark on riscv vector extension
```
$ ./build/run_rvv.sh
```


## Litetature

1. [FAUST: Design and implementation of a pipelined RISC-V vector floating-point unit](https://www.sciencedirect.com/science/article/pii/S014193312300008X?casa_token=cxmA0LEfAnoAAAAA:IECVRqHT4WhJUmBLs1at9cXCjITA9JeEyIUPX_IbQ8UevySZzZxop7CwSBtH5VqAKfMkVlrr22k)
2. [Vitruvius+: An Area-Efficient RISC-V Decoupled Vector Coprocessor for High Performance Computing Applications](https://dl.acm.org/doi/full/10.1145/3575861)
3. [Efficiently running SpMV on long vector architectures](https://dl.acm.org/doi/10.1145/3437801.3441592)
4. [HPCG on long-vector architectures: Evaluation and optimization on NEC SX-Aurora and RISC-V](https://www.sciencedirect.com/science/article/abs/pii/S0167739X23000225)
5. [Performance Modeling of Streaming Kernels and Sparse Matrix-Vector Multiplication on A64FX](https://arxiv.org/abs/2009.13903)
6. [Optimizing Sparse Matrix-Vector Multiplications on An ARMv8-based Many-Core Architecture](https://eprints.lancs.ac.uk/id/eprint/128070/1/aspmv.pdf)
7. [Optimizing sparse general matrix–matrix multiplication for DCUs](https://link.springer.com/article/10.1007/s11227-024-06234-2)
8. [A unified sparse matrix data format for efficient general sparse matrix-vector multiply on modern processors with wide SIMD units](https://arxiv.org/pdf/1307.6209)
9. [Efficiently running SpMV on long vector architectures](https://dl.acm.org/doi/pdf/10.1145/3437801.3441592?casa_token=B27frrVsppoAAAAA:yE7hALsWwa3jZVfN8TggJ0sPC5jfDjqnNb_pCfYqmaFm0j8IDPW1qwpcfGhsN9He7JPIJQ3l2OYBkg)
10. [Optimization of SpGEMM with Risc-V vector instructions](https://arxiv.org/pdf/2303.02471)
11. [https://arxiv.org/html/2404.06047v1](A Systematic Literature Survey of Sparse Matrix-Vector Multiplication)


## Compiling riscv code and using spike (Bilberry setup)

1. Load enviormental variables:
   ```
   export PATH=$PATH:/opt/riscv/bin
   export PATH=$PATH:/opt/riscv-isa-sim/build
    ```
2. Compile the code using riscv64 gcc 
   ```
   make riscv64
   ```
3. run spike simulator 
   ```
   spike --varch=vlen:1024,elen:64 --isa=rv64gcv pk main logfile.log
   ```

## Code examples: 

1. [Code examples from Miha F. repo](https://github.com/SleepyPandaBear/mag/tree/main/sparse_matrix_converter/code)

