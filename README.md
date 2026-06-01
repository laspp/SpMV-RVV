# SpMV-RVV

Benchmarking sparse matrix-vector multiplication on EPAC and Orange Pi RV2.


## Code organisation 

- ./build - run scripts and executables  
- ./data - test data sets 
- ./src - source files

## Build

To build for x86 architecture
```
$ make x86 
```

To build for the RISC-V vector extension
```
$ make riscv64
```

## Run

To run the benchmark on x86
```
$ ./build/run_x86.sh
```

To run the benchmark on the RISC-V vector extension
```
$ ./build/run_rvv.sh
```

