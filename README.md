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

